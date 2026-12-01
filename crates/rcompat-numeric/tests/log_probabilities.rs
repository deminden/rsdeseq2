//! Arbitrary-precision tail references, including subnormal ordinary probabilities.

use rcompat_numeric::numeric::special::gamma_log_ur;
use rcompat_numeric::probability::{
    normal_log_two_sided_tail, normal_log_upper_tail, student_t_log_two_sided_tail,
    student_t_log_upper_tail,
};

#[test]
fn log_probabilities_match_the_precision_oracle() {
    let rows = include_str!("data/log_probability_oracle.tsv");
    let mut cases = 0;
    let mut failures = Vec::new();
    for row in rows.lines().skip(1) {
        let fields = row.split('\t').collect::<Vec<_>>();
        let x: f64 = fields[1].parse().unwrap();
        let shape: f64 = fields[2].parse().unwrap();
        let expected: f64 = fields[3].parse().unwrap();
        let actual = match fields[0] {
            "normal" => normal_log_upper_tail(x),
            "normal_two_sided" => normal_log_two_sided_tail(x),
            "student" => student_t_log_upper_tail(x, shape).unwrap(),
            "student_two_sided" => student_t_log_two_sided_tail(x, shape).unwrap(),
            "gamma" => gamma_log_ur(shape, x),
            label => panic!("unknown oracle distribution {label}"),
        };
        let error = (actual - expected).abs();
        if !actual.is_finite() || error > 1e-13 * expected.abs() {
            failures.push(format!(
                "{row} yielded {actual:e}, relative error {:e}",
                error / expected.abs()
            ));
        }
        cases += 1;
    }
    assert!(cases >= 300);
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}
