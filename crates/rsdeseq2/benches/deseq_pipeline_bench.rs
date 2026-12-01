//! Criterion benchmarks of whole pipelines on small and large synthetic fixtures.

use criterion::{BenchmarkId, Criterion, SamplingMode, criterion_group, criterion_main};
use rsdeseq2::options::{FitType, Precision};
use rsdeseq2::prelude::{Analysis, DeseqBuilder};
use std::hint::black_box;
mod support;

fn pipelines(c: &mut Criterion) {
    let data = support::fixture(2048, 16);
    let builder = DeseqBuilder::new()
        .threads(1)
        .fit_type(FitType::Mean)
        .disable_cooks_cutoff()
        .disable_independent_filtering();
    c.bench_function("normalization_2048_genes_16_samples", |b| {
        b.iter(|| {
            builder
                .run(&Analysis::without_design(black_box(&data.counts)))
                .unwrap()
        })
    });
    c.bench_function("native_wald_mean_2048_genes_16_samples", |b| {
        b.iter(|| {
            builder
                .run(&Analysis::new(black_box(&data.counts), &data.design))
                .unwrap()
        })
    });
    let transform = support::fixture(256, 24);
    c.bench_function("rlog_mean_256_genes_24_samples", |b| {
        b.iter(|| {
            builder
                .rlog_glm_mu(black_box(&transform.counts), &transform.design)
                .unwrap()
        })
    });
}
fn large_wald(c: &mut Criterion) {
    let mut group = c.benchmark_group("large_wald_mean");
    group.sample_size(10).sampling_mode(SamplingMode::Flat);
    for (genes, samples) in [(20_000, 100), (60_000, 800)] {
        for (name, precision) in [
            ("compatible", Precision::Compatible),
            ("converged", Precision::Converged),
        ] {
            for workers in [1, 4] {
                let id = BenchmarkId::new(name, format!("{genes}x{samples}-{workers}-workers"));
                group.bench_function(id, |b| {
                    let data = support::fixture(genes, samples);
                    let analysis = Analysis::new(&data.counts, &data.design).precision(precision);
                    let builder = DeseqBuilder::new()
                        .threads(workers)
                        .fit_type(FitType::Mean)
                        .disable_cooks_cutoff()
                        .disable_independent_filtering();
                    b.iter(|| builder.run(black_box(&analysis)).unwrap());
                });
            }
        }
    }
    group.finish();
}

criterion_group!(benches, pipelines, large_wald);
criterion_main!(benches);
