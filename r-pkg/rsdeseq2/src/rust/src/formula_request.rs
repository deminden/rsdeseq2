//! Primitive request adapter. Numerical implementations remain in the core.
use super::{guard_value, inout_slice, input_slice, output_slice, run_backend};
use rsdeseq2::design::expression::{
    self, Argument, Data, EvaluationOptions, Expression, Value, frame, wire,
};
use std::ptr;
mod apeglm;
mod apeglm_analysis;
mod ashr;
mod ashr_optimizer;
mod frozen_local;
mod location_shrinkage;
mod posterior;
mod posterior_rng;
pub struct FormulaOutput {
    bytes: Vec<u8>,
}
fn fields(v: &Value) -> Result<(&[String], &[Value]), String> {
    let Data::List(values) = &v.data else {
        return Err("formula request must be a named list".into());
    };
    let names = v.names.as_deref().ok_or("formula request requires names")?;
    if names.len() != values.len()
        || names
            .iter()
            .enumerate()
            .any(|(i, n)| names[..i].contains(n))
    {
        return Err("duplicate or invalid formula request fields".into());
    }
    Ok((names, values))
}
fn get<'a>(v: &'a Value, name: &str) -> Result<&'a Value, String> {
    let (n, v) = fields(v)?;
    n.iter()
        .position(|n| n == name)
        .map(|i| &v[i])
        .ok_or_else(|| format!("formula request missing {name}"))
}
fn text(v: &Value) -> Result<&str, String> {
    match &v.data {
        Data::Text(v) if v.len() == 1 => v[0]
            .as_deref()
            .ok_or_else(|| "formula text cannot be missing".into()),
        _ => Err("formula request requires scalar text".into()),
    }
}
fn list(v: &Value) -> Result<&[Value], String> {
    match &v.data {
        Data::List(v) => Ok(v),
        _ => Err("formula request requires a list".into()),
    }
}
fn integer(v: &Value) -> Result<usize, String> {
    match &v.data {
        Data::Number { values, .. }
            if values.len() == 1
                && values[0].is_finite()
                && values[0] >= 0.0
                && values[0] <= i32::MAX as f64
                && values[0].fract() == 0.0 =>
        {
            Ok(values[0] as usize)
        }
        _ => Err("formula request requires a nonnegative integer".into()),
    }
}
fn scalar(n: usize) -> Value {
    Value::new(Data::Number {
        values: vec![n as f64],
        integer: true,
    })
}
fn indices(v: Vec<usize>) -> Value {
    Value::new(Data::Number {
        values: v.into_iter().map(|i| i as f64 + 1.0).collect(),
        integer: true,
    })
}
/// Rust warning messages, raised by R as the condition messages.
fn warning_messages(warnings: &[rsdeseq2::shrinkage::ShrinkageWarning]) -> Value {
    Value::new(Data::Text(warnings.iter().map(|w| Some(w.to_string())).collect()))
}

/// Warning kinds, which R adds as the condition class `rsdeseq2_<kind>`.
fn warning_kinds(warnings: &[rsdeseq2::shrinkage::ShrinkageWarning]) -> Value {
    Value::new(Data::Text(warnings.iter().map(|w| Some(w.kind().to_owned())).collect()))
}

fn named(names: &[&str], values: Vec<Value>) -> Value {
    let mut v = Value::new(Data::List(values));
    v.names = Some(names.iter().map(|n| (*n).into()).collect());
    v
}
fn ast(v: &Value, depth: usize) -> Result<Expression, String> {
    if depth > 128 {
        return Err("formula AST nesting exceeds 128".into());
    }
    match text(get(v, "type")?)? {
        "literal" => Ok(Expression::Literal(get(v, "value")?.clone())),
        "symbol" => Ok(Expression::Symbol(text(get(v, "name")?)?.into())),
        "call" => Ok(Expression::Call {
            function: text(get(v, "function_name")?)?.into(),
            arguments: list(get(v, "arguments")?)?
                .iter()
                .map(|a| {
                    let n = get(a, "name")?;
                    Ok(Argument {
                        name: if matches!(n.data, Data::Null) {
                            None
                        } else {
                            Some(text(n)?.into())
                        },
                        expression: ast(get(a, "expression")?, depth + 1)?,
                    })
                })
                .collect::<Result<_, String>>()?,
        }),
        _ => Err("invalid formula AST node type".into()),
    }
}
fn options(v: &Value) -> Result<EvaluationOptions, String> {
    Ok(EvaluationOptions {
        collation: text(get(v, "collation")?)?.into(),
    })
}
fn missing_policy(request: &Value) -> Result<frame::MissingPolicy, String> {
    match text(get(request, "na_action")?)? {
        "pass" => Ok(frame::MissingPolicy::Pass),
        "fail" => Ok(frame::MissingPolicy::Fail),
        "omit" => Ok(frame::MissingPolicy::Omit),
        _ => Err("unsupported formula missing-value policy".into()),
    }
}
fn frame_output(result: frame::Frame) -> Value {
    named(
        &["values", "original_rows", "kept", "omitted"],
        vec![
            Value::new(Data::List(result.values)),
            scalar(result.original_rows),
            indices(result.kept_rows),
            indices(result.omitted_rows),
        ],
    )
}
fn dispatch(request: &Value) -> Result<Value, String> {
    let operation = text(get(request, "operation")?)?;
    match operation {
        "frozen_local_grid" => frozen_local::evaluate(request),
        "posterior_normal_mixture" => posterior::normal_mixture(request),
        "posterior_svalues" => posterior::ordered_svalues(request),
        "posterior_fit_mixture" => posterior::fit_mixture(request),
        "posterior_fit_em" | "posterior_fit_sqp" => ashr_optimizer::fit(request),
        "posterior_builtin_likelihood" => location_shrinkage::builtin_values(request),
        "normal_log_probabilities" => posterior::normal_log(request),
        "ashr_shrinkage" => ashr::evaluate(request),
        "apeglm_shrinkage" => apeglm::evaluate(request),
        "shrink_location_batch" => location_shrinkage::evaluate(request),
        "mixture_grid" => posterior::mixture_grid(request),
        "posterior_uniform_mixture" | "posterior_truncated_normal_mixture" => {
            posterior::uniform_mixture(request)
        }
        "evaluate" | "frame_evaluate" => {
            let expressions = list(get(request, "expressions")?)?
                .iter()
                .map(|v| ast(v, 0))
                .collect::<Result<Vec<_>, _>>()?;
            let (names, values) = fields(get(request, "variables")?)?;
            let bindings = names
                .iter()
                .cloned()
                .zip(values.iter().cloned())
                .collect::<Vec<_>>();
            if operation == "frame_evaluate" {
                return frame::evaluate(
                    &expressions,
                    &bindings,
                    &options(request)?,
                    integer(get(request, "data_rows")?)?,
                    missing_policy(request)?,
                )
                .map(frame_output)
                .map_err(|e| e.to_string());
            }
            expression::evaluate_many(&expressions, &bindings, &options(request)?)
                .map(|v| Value::new(Data::List(v)))
                .map_err(|e| e.to_string())
        }
        "frame" => {
            let values = list(get(request, "values")?)?.to_vec();
            let policy = missing_policy(request)?;
            let result = frame::assemble(values, integer(get(request, "data_rows")?)?, policy)
                .map_err(|e| e.to_string())?;
            Ok(frame_output(result))
        }
        "prepare" => {
            let response = integer(get(request, "response")?)?;
            frame::prepare_model_values(
                list(get(request, "values")?)?,
                response.checked_sub(1),
                &options(request)?,
            )
            .map(|v| Value::new(Data::List(v)))
            .map_err(|e| e.to_string())
        }
        "expanded_factors" => frame::expanded_factors(
            list(get(request, "values")?)?,
            text(get(request, "null_level")?)?,
            &options(request)?,
        )
        .map(|values| Value::new(Data::List(values)))
        .map_err(|e| e.to_string()),
        "offsets" => {
            let values = list(get(request, "values")?)?;
            let Data::Number {
                values: indices, ..
            } = &get(request, "indices")?.data
            else {
                return Err("formula offset indices must be integer values".into());
            };
            let indices = indices
                .iter()
                .map(|v| {
                    if !v.is_finite() || *v < 1.0 || v.fract() != 0.0 || *v > values.len() as f64 {
                        return Err("invalid formula offset index".into());
                    }
                    Ok(*v as usize - 1)
                })
                .collect::<Result<Vec<_>, String>>()?;
            let base = get(request, "base")?;
            frame::offsets(
                values,
                &indices,
                (!matches!(base.data, Data::Null)).then_some(base),
            )
            .map(|v| v.unwrap_or_else(|| Value::new(Data::Null)))
            .map_err(|e| e.to_string())
        }
        _ => Err("unsupported formula request operation".into()),
    }
}
/// # Safety
/// C validates `input` for `size` bytes and a distinct writable owner slot
/// initialized to NULL. No R address is retained. The returned owner must be
/// consumed by formula_drop.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_formula_request(
    input: *const u8,
    size: usize,
    output: *mut *mut FormulaOutput,
) -> i32 {
    run_backend(|| {
        // SAFETY: C passes a distinct, initialized owner slot.
        let slot = unsafe { inout_slice(output, 1, "formula owner")? };
        if !slot[0].is_null() {
            return Err("formula output owner slot must be empty".into());
        }
        // SAFETY: the C caller passes a readable buffer of these dimensions that stays valid for this call (see the export's safety contract).
        let bytes = unsafe { input_slice(input, size, "formula input")? };
        let request = wire::decode(bytes).map_err(|e| e.to_string())?;
        let result = dispatch(&request)?;
        let bytes = wire::encode(&result).map_err(|e| e.to_string())?;
        slot[0] = Box::into_raw(Box::new(FormulaOutput { bytes }));
        Ok(())
    })
}
/// # Safety
/// Owner is live; outputs are distinct writable C slots. The borrowed byte view
/// remains valid only until the unique owner is consumed, and is immutable.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_formula_bytes(
    owner: *const FormulaOutput,
    bytes: *mut *const u8,
    size: *mut usize,
) -> i32 {
    run_backend(|| {
        // SAFETY: C passes null (handled here) or a pointer to a live, aligned value it owns for this call.
        let owner = unsafe { owner.as_ref() }.ok_or("formula owner is null")?;
        // SAFETY: the C caller passes a writable buffer of this length, uniquely borrowed for this call (see the export's safety contract).
        unsafe {
            output_slice(bytes, 1, "formula bytes")?[0].write(owner.bytes.as_ptr());
            output_slice(size, 1, "formula size")?[0].write(owner.bytes.len());
        }
        Ok(())
    })
}
/// # Safety
/// A non-null slot contains NULL or a unique live owner; clears it before drop.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_formula_drop(slot: *mut *mut FormulaOutput) {
    guard_value((), || {
        if slot.is_null() {
            return;
        }
        // SAFETY: the caller passes the owner slot it received from this backend.
        let owner = unsafe { ptr::replace(&mut *slot, ptr::null_mut()) };
        if !owner.is_null() {
            // SAFETY: a non-null owner was produced by Box::into_raw here.
            drop(unsafe { Box::from_raw(owner) });
        }
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn primitive_request_owner_is_published_only_on_success_and_consumed_once() {
        let literal = named(
            &["type", "value"],
            vec![
                Value::new(Data::Text(vec![Some("literal".into())])),
                Value::scalar(1.25),
            ],
        );
        let mut bindings = Value::new(Data::List(vec![]));
        bindings.names = Some(vec![]);
        let request = named(
            &["operation", "expressions", "variables", "collation"],
            vec![
                Value::new(Data::Text(vec![Some("evaluate".into())])),
                Value::new(Data::List(vec![literal])),
                bindings,
                Value::new(Data::Text(vec![Some("root".into())])),
            ],
        );
        let bytes = wire::encode(&request).unwrap();
        let mut owner = ptr::null_mut();
        let (mut data, mut size) = (ptr::null(), 0);
        // SAFETY: test-owned buffers and pointers outlive every call in this block.
        unsafe {
            assert_ne!(rsdeseq2_r_formula_request(ptr::null(), 1, &mut owner), 0);
            assert!(owner.is_null());
            assert_ne!(
                rsdeseq2_r_formula_request(bytes.as_ptr(), bytes.len() - 1, &mut owner),
                0
            );
            assert!(owner.is_null());
            assert_eq!(
                rsdeseq2_r_formula_request(bytes.as_ptr(), bytes.len(), &mut owner),
                0
            );
            let saved = owner;
            assert_ne!(
                rsdeseq2_r_formula_request(bytes.as_ptr(), bytes.len(), &mut owner),
                0
            );
            assert_eq!(owner, saved);
            assert_eq!(rsdeseq2_r_formula_bytes(owner, &mut data, &mut size), 0);
            assert_eq!(
                wire::decode(std::slice::from_raw_parts(data, size)).unwrap(),
                Value::new(Data::List(vec![Value::scalar(1.25)]))
            );
            rsdeseq2_r_formula_drop(&mut owner);
            assert!(owner.is_null());
            rsdeseq2_r_formula_drop(&mut owner);
            rsdeseq2_r_formula_drop(ptr::null_mut());
            assert_ne!(rsdeseq2_r_formula_bytes(owner, &mut data, &mut size), 0);
        }
    }
}

// Only the synchronous originating R thread owns this callback. The C callback
// catches R's nonlocal jump with R_ToplevelExec before returning to Rust.
type InterruptCallback = extern "C" fn() -> i32;
thread_local! {
    static INTERRUPT: std::cell::Cell<Option<InterruptCallback>> = const { std::cell::Cell::new(None) };
    static LAST_POLL: std::cell::Cell<Option<std::time::Instant>> = const { std::cell::Cell::new(None) };
}
fn poll_interrupt() -> bool {
    let due = LAST_POLL.with(|last| {
        if last
            .get()
            .is_some_and(|t| t.elapsed() < std::time::Duration::from_millis(50))
        {
            return false;
        }
        last.set(Some(std::time::Instant::now()));
        true
    });
    due && INTERRUPT.with(|slot| slot.get().is_some_and(|check| check() != 0))
}
/// # Safety
/// Same buffer/owner contract as formula_request. The callback must return
/// normally and remain valid until this synchronous call returns.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn rsdeseq2_r_formula_request_interruptible(
    input: *const u8,
    size: usize,
    output: *mut *mut FormulaOutput,
    callback: Option<InterruptCallback>,
) -> i32 {
    struct Reset(Option<InterruptCallback>);
    impl Drop for Reset {
        fn drop(&mut self) {
            INTERRUPT.with(|s| s.set(self.0));
            LAST_POLL.with(|s| s.set(None));
        }
    }
    guard_value(2, || {
        let _reset = Reset(INTERRUPT.with(|s| s.replace(callback)));
        LAST_POLL.with(|s| s.set(None));
        // SAFETY: arguments are forwarded unchanged from the C caller.
        unsafe { rsdeseq2_r_formula_request(input, size, output) }
    })
}
