//! Compare every batch block with an independent numeric Wald invocation.
use super::numerical_assertions::read_export;
use super::*;

fn check_batch(
    dir: &Path,
    counts: &Path,
    design: &Path,
    contrasts: &[(&str, &str)],
    options: &[&str],
) -> Vec<Vec<String>> {
    let table = dir.join("contrasts.tsv");
    let batch = dir.join("batch.tsv");
    let single = dir.join("one.tsv");
    let design_text = fs::read_to_string(design).unwrap();
    let header = design_text.lines().next().unwrap();
    let (_, names) = header.split_once('\t').unwrap();
    let mut input = format!("contrast\t{names}\n");
    for (label, values) in contrasts {
        input.push_str(&format!("{label}\t{}\n", values.replace(',', "\t")));
    }
    fs::write(&table, input).unwrap();
    let mut common = vec![
        "--counts",
        counts.to_str().unwrap(),
        "--design",
        design.to_str().unwrap(),
        "--fit-type",
        "mean",
    ];
    common.extend_from_slice(options);
    let mut args = vec![
        "wald-batch",
        "--contrasts",
        table.to_str().unwrap(),
        "--output",
        batch.to_str().unwrap(),
    ];
    args.extend_from_slice(&common);
    run_cli(&args);
    let (header, rows) = read_export(&batch);
    assert_eq!(header[0], "contrast");
    let mut next = rows.iter();
    for (label, values) in contrasts {
        let selector = format!("--contrast={values}");
        let mut args = vec!["wald", &selector, "--output", single.to_str().unwrap()];
        args.extend_from_slice(&common);
        run_cli(&args);
        let (mut columns, mut expected) = read_export(&single);
        // Single-result export omits the filtered column if every p-value
        // is missing. Batched output must reserve it for other comparisons.
        if !options.contains(&"--disable-independent-filtering")
            && expected.iter().all(|row| row[5] == "NA")
        {
            assert_ne!(columns.last().unwrap(), "filtered");
            columns.push("filtered".into());
            for row in &mut expected {
                row.push("NA".into());
            }
        }
        assert_eq!(header[1..], columns);
        for row in expected {
            let actual = next.next().unwrap();
            assert_eq!(&actual[0], label);
            assert_eq!(actual[1..], row, "{label}");
        }
    }
    assert!(next.next().is_none());
    let marker: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.join("batch.tsv.complete.json")).unwrap()).unwrap();
    assert_eq!(marker["files"].as_array().unwrap().len(), 1);
    assert_eq!(
        marker["files"][0]["bytes"],
        fs::metadata(batch).unwrap().len()
    );
    rows
}

#[test]
fn batch_honours_test_filter_and_normalization_options() {
    let dir = temp_dir("batch-options");
    let weights = dir.join("weights.tsv");
    write_observation_weight_fixture(&weights);
    let contrasts = [
        ("B vs A", "0,1"),
        ("reverse", "0,-1"),
        ("B vs A again", "0,1"),
    ];
    for options in [
        &[
            "--disable-cooks-cutoff",
            "--disable-independent-filtering",
            "--precision",
            "converged",
        ][..],
        &[
            "--observation-weights",
            weights.to_str().unwrap(),
            "--lfc-threshold",
            "0.5",
            "--use-t",
            "--alternative",
            "greater",
            "--independent-filtering-alpha",
            "0.05",
            "--independent-filtering-theta",
            "0,0.5,1",
        ],
    ] {
        check_batch(
            &dir,
            &reference_data_path("counts.tsv"),
            &reference_data_path("design_full.tsv"),
            &contrasts,
            options,
        );
    }
}

#[test]
fn batch_preserves_replacement_and_contrast_specific_zeros() {
    let dir = temp_dir("batch-refit");
    let counts = dir.join("counts.tsv");
    let design = dir.join("design.tsv");
    // A and B allow replacement. Vary C so the same row can retain an
    // outlier in C or have all its outliers replaced.
    for n in [18, 21] {
        let mut matrix = String::from("sample\tIntercept\tB\tC\n");
        let mut table = String::from("gene");
        for i in 0..n {
            let b = usize::from((7..14).contains(&i));
            let c = usize::from(i >= 14);
            matrix.push_str(&format!("s{i}\t1\t{b}\t{c}\n"));
            table.push_str(&format!("\ts{i}"));
        }
        for j in 0..6 {
            table.push_str(&format!("\ng{j}"));
            for i in 0..n {
                table.push_str(&format!("\t{}", 10 + (i + j) % 5));
            }
        }
        table.push_str(&format!("\nnew\t50000{}", "\t0".repeat(n - 1)));
        table.push_str(&format!("\nrefit\t30000{}", "\t10".repeat(n - 1)));
        table.push_str(&format!("\nboth\t30000{}\t30000", "\t10".repeat(n - 2)));
        table.push_str(&format!(
            "\nsubset{}{}",
            "\t11".repeat(7),
            "\t0".repeat(n - 7)
        ));
        table.push_str(&format!("\nzero{}\n", "\t0".repeat(n)));
        fs::write(&counts, table).unwrap();
        fs::write(&design, matrix).unwrap();
        let contrasts = [("B_A", "0,1,0"), ("C_B", "0,-1,1"), ("again", "0,1,0")];
        if n == 18 {
            // Zero t df make all p-values missing except for the all-zero
            // B and C subgroup, which has p = 1 only in the middle block.
            let options = [
                "--disable-cooks-cutoff",
                "--min-replicates-for-replace",
                "inf",
                "--t-degrees-of-freedom",
                "0",
            ];
            let rows = check_batch(&dir, &counts, &design, &contrasts, &options);
            assert!(rows.iter().filter(|r| r[0] != "C_B").all(|r| r[6] == "NA"));
            assert!(rows.iter().any(|r| r[0] == "C_B" && r[6] == "1"));
        }
        let rows = check_batch(&dir, &counts, &design, &contrasts, &[]);
        // contrast, gene, baseMean, LFC, SE, statistic, pvalue
        let row = |name| rows.iter().find(|r| r[0] == "C_B" && r[1] == name).unwrap();
        assert_eq!(row("new")[2], "0");
        assert_eq!(row("new")[6], "1");
        assert_eq!(row("subset")[3], "0");
        assert_eq!(row("both")[6] == "NA", n == 18);
        // Replacement changes the counts in B and C for the subset row.
        check_batch(&dir, &counts, &design, &contrasts, &["--cooks-cutoff", "0"]);
        for minimum in ["inf", "3", "8"] {
            let options = ["--min-replicates-for-replace", minimum];
            check_batch(&dir, &counts, &design, &contrasts, &options);
        }
    }
}

#[test]
fn batch_validates_all_rows_and_stages_the_complete_output() {
    let dir = temp_dir("batch-errors");
    let input = dir.join("contrasts.tsv");
    let output = dir.join("result.tsv");
    let marker = dir.join("result.tsv.complete.json");
    let counts = reference_data_path("counts.tsv");
    let design = reference_data_path("design_full.tsv");
    let mut args = [
        "wald-batch",
        "--counts",
        counts.to_str().unwrap(),
        "--design",
        design.to_str().unwrap(),
        "--fit-type",
        "mean",
        "--contrasts",
        input.to_str().unwrap(),
        "--output",
        output.to_str().unwrap(),
    ];
    let header = "contrast\t(Intercept)\tconditionB\n";
    let valid = format!("{header}one\t0\t1\n");
    fs::write(&input, &valid).unwrap();
    run_cli(&args);
    let before = fs::read(&output).unwrap();
    let completion = fs::read(&marker).unwrap();
    for (text, error) in [
        (header.to_owned(), "at least one contrast"),
        (
            valid.replace("contrast", "label"),
            "expected a contrast column",
        ),
        (
            valid.replace("(Intercept)\tconditionB", "conditionB\t(Intercept)"),
            "design coefficient names",
        ),
        (format!("{valid}one\t1\t0\n"), "duplicate contrast label"),
        (format!("{valid} \t1\t0\n"), "invalid contrast label"),
        (format!("{valid}other\t0\t0\n"), "cannot be all zero"),
        (format!("{valid}other\tNaN\t1\n"), "contrast coefficient"),
        (format!("{valid}other\t1\n"), "fields, expected"),
    ] {
        fs::write(&input, text).unwrap();
        run_cli_failure_contains(&args, error);
        assert_eq!(fs::read(&output).unwrap(), before);
        assert_eq!(fs::read(&marker).unwrap(), completion);
    }
    fs::write(&input, &valid).unwrap();
    for unsupported in [
        &[
            "--disable-independent-filtering",
            "--independent-filtering-alpha",
            "0.05",
        ][..],
        &["--size-factors", "supplied.tsv", "--method", "ratio"],
    ] {
        run_cli_failure_contains(
            &[args.as_slice(), unsupported].concat(),
            "cannot be used with",
        );
    }
    *args.last_mut().unwrap() = input.to_str().unwrap();
    run_cli_failure_contains(&args, "input/output path collision");
    assert_eq!(fs::read_to_string(input).unwrap(), valid);
}

#[test]
fn batch_prints_the_diagnostics_of_a_single_run() {
    let dir = temp_dir("batch-diagnostics");
    let (counts, design) = (dir.join("counts.tsv"), dir.join("design.tsv"));
    let mut table = String::from("gene");
    let mut matrix = String::from("sample\tIntercept\tB\n");
    for i in 0..14 {
        table.push_str(&format!("\ts{i}"));
        matrix.push_str(&format!("s{i}\t1\t{}\n", usize::from(i >= 7)));
    }
    for j in 0..12 {
        table.push_str(&format!("\ng{j}"));
        for i in 0..14 {
            let outlier = i == 1 && j == 4;
            let count = if outlier {
                9000
            } else {
                10 + (i * 5 + j * 3) % 7
            };
            table.push_str(&format!("\t{count}"));
        }
    }
    fs::write(&counts, table + "\n").unwrap();
    fs::write(&design, matrix).unwrap();
    let contrasts = dir.join("contrasts.tsv");
    fs::write(
        &contrasts,
        "contrast\tIntercept\tB\nB_A\t0\t1\nA_B\t0\t-1\n",
    )
    .unwrap();
    let run = |command: &str, fraction: &str| {
        let mut process = Command::new(env!("CARGO_BIN_EXE_rsdeseq2"));
        process
            .args([command, "--fit-type", "mean"])
            .args(["--warn-outliers-fraction", fraction])
            .arg("--counts")
            .arg(&counts)
            .arg("--design")
            .arg(&design)
            .arg("--output")
            .arg(dir.join(format!("{command}.tsv")));
        if command == "wald-batch" {
            process.arg("--contrasts").arg(&contrasts);
        }
        let output = process.output().unwrap();
        assert!(output.status.success());
        String::from_utf8(output.stderr).unwrap()
    };
    let warning = run("wald-batch", "0");
    assert_eq!(warning.matches("large Cook's distance").count(), 1);
    assert_eq!(warning, run("wald", "0"));
    assert_eq!(run("wald-batch", "1"), "");
}
