use super::*;

#[test]
fn curvature_traces_reuse_full_products_without_changing_their_bits() {
    let values = [5.0e8, -9.4, 0.0, -0.0, 3.42e-5, -1.2345e4];
    for order in [1, 4, 6, 8] {
        let matrices = [1, 2, 3].map(|stride| {
            DenseMatrix::try_from_fn(order, order, "Cox-Reid trace test", |i, j| {
                values[(i + stride * j) % values.len()]
            })
            .unwrap()
        });
        let [inverse, derivative, curvature] = &matrices;
        let (expected, before) = allocations::count(|| {
            let a = matmul(inverse, derivative).unwrap();
            let b = matmul(&a, inverse).unwrap();
            let c = matmul(&b, derivative).unwrap();
            [
                matrix_trace(&c, "Cox-Reid second trace product").unwrap(),
                trace_product(inverse, curvature).unwrap(),
                trace_product(inverse, derivative).unwrap(),
            ]
        });
        let (actual, after) =
            allocations::count(|| curvature_traces(inverse, derivative, curvature).unwrap());
        let (second, curvature, first) = actual;
        assert_eq!(
            expected.map(f64::to_bits),
            [second, curvature, first].map(f64::to_bits)
        );
        assert_eq!((before, after), (5, 2));
    }
}

#[test]
fn cox_reid_objective_reuses_crossproduct_storage_for_lu() {
    let mut crossproduct = DenseMatrix::from_row_major(
        4,
        4,
        &[
            5.0, 0.1, 0.0, 0.7, 0.1, 3.0, 1.2, 0.3, 0.0, 1.2, 3.4, 0.9, 0.7, 0.3, 0.9, 3.7,
        ],
    )
    .unwrap();
    let (baseline, before) =
        allocations::count(|| rcompat_numeric::math::dense::determinant(&crossproduct));
    let (candidate, after) = allocations::count(|| determinant_in_place(&mut crossproduct));
    assert_eq!(baseline.unwrap().to_bits(), candidate.unwrap().to_bits());
    assert_eq!((before, after), (2, 0));
}

#[test]
fn weighted_search_reuses_its_selection_and_preserves_each_matrix() {
    let design = DesignMatrix::from_row_major(
        5,
        3,
        vec![1., 0., 0., 1., 1., 0., 1., 1., 0., 1., 0., 1., 1., 0., 1.],
        None,
    )
    .unwrap();
    let weights = [1., 0.6, 0.4, 0.25, 0.];
    let options = GeneWiseDispersionOptions {
        use_cox_reid: true,
        weight_threshold: 0.25,
        ..Default::default()
    };
    let subset = prepare_weighted_cox_reid_subset(Some(&design), Some(&weights), options).unwrap();
    let prepared = CoxReidPreparation {
        subset: Some(&subset),
        ..Default::default()
    };
    assert_eq!(subset.samples, [0, 1, 2]);
    assert_eq!(subset.columns, [0, 1]);

    let assemble = |alpha, preparation| {
        cox_reid_weighted_design_matrices_prepared(
            &design,
            &[0.5, 1.25, 23., 957., 3.],
            alpha,
            Some(&weights),
            options.weight_threshold,
            CoxReidMatrixOrder::SecondDerivative,
            preparation,
        )
        .unwrap()
    };
    for alpha in [0.125, 3.5] {
        let (baseline, before) =
            allocations::count(|| assemble(alpha, CoxReidPreparation::default()));
        let (candidate, after) = allocations::count(|| assemble(alpha, prepared));
        assert_eq!((before, after), (6, 3));
        for (left, right) in [
            (baseline.xtwx, candidate.xtwx),
            (baseline.d_xtwx.unwrap(), candidate.d_xtwx.unwrap()),
            (baseline.d2_xtwx.unwrap(), candidate.d2_xtwx.unwrap()),
        ] {
            assert!(
                left.as_slice()
                    .iter()
                    .zip(right.as_slice())
                    .all(|(a, b)| a.to_bits() == b.to_bits())
            );
        }
    }
}

#[allow(unsafe_code)]
mod allocations {
    use std::alloc::{GlobalAlloc, Layout, System};
    use std::cell::Cell;

    thread_local! {
        static ACTIVE_COUNT: Cell<Option<usize>> = const { Cell::new(None) };
    }

    struct CountingAllocator;

    // SAFETY: the allocator forwards the input pointer and layout to System.
    unsafe impl GlobalAlloc for CountingAllocator {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            let _ = ACTIVE_COUNT.try_with(|count| {
                if let Some(value) = count.get() {
                    count.set(Some(value + 1));
                }
            });
            // SAFETY: the caller satisfies the layout contract of GlobalAlloc.
            unsafe { System.alloc(layout) }
        }

        unsafe fn dealloc(&self, pointer: *mut u8, layout: Layout) {
            // SAFETY: the caller passes the pointer and layout returned by System.
            unsafe { System.dealloc(pointer, layout) }
        }
    }

    #[global_allocator]
    static ALLOCATOR: CountingAllocator = CountingAllocator;

    pub(super) fn count<T>(operation: impl FnOnce() -> T) -> (T, usize) {
        ACTIVE_COUNT.with(|count| {
            count.set(Some(0));
            let result = operation();
            (result, count.replace(None).unwrap())
        })
    }
}
