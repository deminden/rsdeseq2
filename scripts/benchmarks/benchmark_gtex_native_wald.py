#!/usr/bin/env python3
"""Sequential process time and peak-RSS measurements for eleven GTEx Wald contrasts.

Includes process startup, count/design loading, fitting and result-table output
for both tools. Frozen inputs and DESeq2 references are read-only. Runs alternate
tool order across repetitions; no fits run concurrently.
"""
from __future__ import annotations
import argparse
import csv
import json
import os
import platform
import shutil
import statistics
import subprocess
import time
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from scripts.validation.gtex_tables import compare, RESULT_COLUMNS, write_rows, sha256, verify_reference_hashes, read_rows

ROOT = Path(__file__).resolve().parents[2]
VALIDATED_FLAGS = ['--disable-cooks-cutoff', '--min-replicates-for-replace', 'inf', '--disable-independent-filtering']
# Manifest file names for the reviewed native outputs of each setting.
SETTING_FILES = dict(validated=('results.tsv', 'diagnostics.tsv'), defaults=('defaults_results.tsv',))

def peak_rss_bytes(path):
    """Normalize native macOS bytes and GNU time KiB to bytes."""
    for line in path.read_text().splitlines():
        line = line.strip()
        if line.endswith('maximum resident set size'):
            value = int(line.split()[0])
            if value <= 0: raise ValueError("nonpositive peak RSS")
            return value
        if line.startswith('Maximum resident set size (kbytes):'):
            value = int(line.rsplit(':',1)[1].strip()) * 1024
            if value <= 0: raise ValueError('nonpositive peak RSS')
            return value
    raise ValueError('Peak resident memory was not reported in '+str(path))

def require_hash(path, expected, label):
    if sha256(path) != expected:
        raise ValueError(f'{label} hash differs: {path}')

def frozen_native_hashes(root, manifest, contrasts, names=SETTING_FILES['validated']):
    rows = read_rows(manifest)
    hashes = {(row['contrast'], row['file']): row['release_sha256'] for row in rows}
    if len(hashes) != len(rows):
        raise ValueError('Duplicate native baseline manifest entries')
    selected = {}
    for contrast in contrasts:
        selected[contrast.name] = {}
        for name in names:
            if (contrast.name, name) not in hashes:
                raise ValueError(f'Missing reviewed native {name} hash for {contrast.name}')
            expected = hashes[(contrast.name, name)]
            require_hash(root/contrast.name/name, expected, 'frozen native baseline')
            selected[contrast.name][name] = expected
    return selected


def rust_flags(settings):
    return list(VALIDATED_FLAGS) if settings == 'validated' else []


def verify_native_outputs(binary, contrast, output_dir, expected, env, settings='validated'):
    """Verify reviewed outputs outside the measured result-only process scope."""
    output_dir.mkdir(parents=True, exist_ok=False)
    command = [str(binary.resolve()), 'wald', '--counts', str(contrast/'counts.tsv'),
               '--design', str(contrast/'design_matrix.tsv')]
    if settings == 'validated':
        command += ['--output', str(output_dir/'results.tsv'),
                    '--fit-diagnostics-output', str(output_dir/'diagnostics.tsv')]
    else:
        command += ['--output', str(output_dir/'defaults_results.tsv')]
    with (output_dir/'command.log').open('w') as log:
        subprocess.run(command + rust_flags(settings), env=env, check=True, stdout=log, stderr=subprocess.STDOUT)
    for name in SETTING_FILES[settings]:
        require_hash(output_dir/name, expected[name], 'validated native '+name)


def validate_parity_metrics(metrics):
    for metric in metrics:
        if metric['finite_na_mismatches'] or metric['n_finite'] <= 0:
            raise ValueError('Numerical comparison has missingness drift or no finite coverage')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fixture-root',type=Path,default=ROOT/'results/benchmarks/gtex_mode_contrasts')
    parser.add_argument('--output-dir',type=Path,default=ROOT/'results/benchmarks/gtex_native_wald_speed')
    parser.add_argument('--binary',type=Path,default=ROOT/'target/release/rsdeseq2')
    parser.add_argument('--rscript',default=shutil.which('Rscript'))
    parser.add_argument('--baseline-binary',type=Path,help='Optional previous Rust release for a direct release comparison')
    parser.add_argument('--baseline-label',default='previous release')
    parser.add_argument('--validated-results-root',type=Path,help='Frozen native results directory; require exact hashes for the current Rust binary')
    parser.add_argument('--validated-output-hashes', type=Path, help='Reviewed native output manifest with release_sha256 entries')
    parser.add_argument('--exploration', action='store_true', help='Report-only measurements, never accepted optimization/release evidence')
    parser.add_argument('--reference-hashes', type=Path, default=ROOT/'docs/data/gtex_deseq2_1.54.2_reference_sha256.tsv')
    parser.add_argument('--repeats',type=int,default=1)
    parser.add_argument('--rust-threads',type=int,default=1)
    parser.add_argument('--blas-threads',type=int,default=1)
    parser.add_argument('--time-bin',default='/usr/bin/time',
                        help='Native macOS time or GNU time executable for per-process peak RSS')
    parser.add_argument('--contrasts',nargs='+',help='Optional named contrast subset')
    parser.add_argument('--settings', choices=sorted(SETTING_FILES), default='validated',
                        help='validated: Cook\'s masking, replacement and independent filtering off in both '
                             'tools, compared with the frozen references; defaults: both tools at their '
                             'defaults, rsdeseq2 compared with DESeq2\'s output from the same repetition')
    parser.add_argument('--rust-only', action='store_true',
                        help='Time rsdeseq2 alone, for a worker count DESeq2 is not run with')
    args = parser.parse_args()
    if not args.rscript or min(args.repeats,args.rust_threads,args.blas_threads) < 1:
        parser.error('Rscript and positive repeat/thread counts are required')
    if bool(args.validated_results_root) != bool(args.validated_output_hashes):
        parser.error('Supply --validated-results-root and --validated-output-hashes together')
    if not args.exploration and not args.validated_results_root:
        parser.error('Accepted runs require reviewed native outputs and hashes; use --exploration for report-only measurements')
    contrasts = [args.fixture_root/n for n in ('condition_blocked','sex_female_vs_male','male_age4_vs_age3')]
    contrasts += sorted((args.fixture_root/'random_splits').glob('*_random_rep*'))
    if len(contrasts) != 11:
        parser.error('Generate all eleven contrasts with generate_gtex_mode_contrasts.py first')
    all_contrasts = list(contrasts)
    frozen = [dict(contrast=d.name, file=name, sha256=sha256(d/name))
              for d in all_contrasts for name in ('counts.tsv','design_matrix.tsv','reference_results.tsv','reference_fit_diagnostics.tsv')]
    if not args.exploration:
        verify_reference_hashes(args.reference_hashes, frozen)
    if args.contrasts:
        selected = set(args.contrasts)
        if not selected <= {d.name for d in contrasts}:
            parser.error('Unknown contrast name')
        contrasts = [d for d in contrasts if d.name in selected]
    args.output_dir.mkdir(parents=True,exist_ok=True)
    time_args = ['-l'] if platform.system()=='Darwin' and Path(args.time_bin).name=='time' else ['-v']
    env = os.environ.copy()
    env.update(RAYON_NUM_THREADS=str(args.rust_threads),OPENBLAS_NUM_THREADS=str(args.blas_threads),
               OMP_NUM_THREADS=str(args.blas_threads),MKL_NUM_THREADS=str(args.blas_threads))
    validated = (frozen_native_hashes(args.validated_results_root, args.validated_output_hashes, contrasts,
                                      SETTING_FILES[args.settings])
                 if args.validated_results_root else {})
    acceptance = dict(accepted=False, status='in_progress', mode='exploration' if args.exploration else 'accepted',
                      settings=args.settings, rust_only=args.rust_only,
                      validated_result_sha256=validated,
                      validated_output_manifest_sha256=sha256(args.validated_output_hashes) if validated else None,
                      reference_manifest_sha256=sha256(args.reference_hashes) if not args.exploration else None)
    (args.output_dir/'acceptance.json').write_text(json.dumps(acceptance, indent=2)+'\n')
    write_rows(args.output_dir/'input_reference_sha256.tsv',frozen)
    binary_hash = sha256(args.binary)
    baseline_hash = sha256(args.baseline_binary) if args.baseline_binary else None
    subprocess.run([args.rscript,'--vanilla',str(ROOT/'scripts/benchmarks/benchmark_gtex_native_wald.R'),
                    '--provenance'],check=True,env=env,
                   stdout=(args.output_dir/'R-session.txt').open('w'))
    (args.output_dir/'provenance.json').write_text(json.dumps(dict(
        platform=platform.platform(),machine=platform.machine(),python=platform.python_version(),
        rust_threads=args.rust_threads,blas_threads=args.blas_threads,repeats=args.repeats,
        settings=args.settings,rust_only=args.rust_only,
        rust_flags=rust_flags(args.settings),
        deseq2_settings=None if args.rust_only else args.settings,
        binary_sha256=binary_hash,rscript=args.rscript,
        baseline_binary_sha256=baseline_hash,baseline_label=args.baseline_label if args.baseline_binary else None,
        tool_order='alternates by contrast/repetition; rotates all three tools when a baseline is supplied',
        timing_scope='process startup, input parsing, full native Wald fit and result TSV output',
        diagnostic_validation_scope='separate untimed native fits; exact result and diagnostic hashes required',
        memory_metric='per-process maximum resident set size, normalized to MiB (2^20 bytes)',
        memory_scope='entire fitting process, including interpreter/libraries, input data and native allocations',
        time_command=[args.time_bin,*time_args],
        cpu_model=subprocess.check_output(['sysctl','-n','machdep.cpu.brand_string'],text=True).strip()
                  if platform.system()=='Darwin' else platform.processor()),indent=2)+'\n')
    timings=[]; summary=[]; parity=[]
    for contrast_index,d in enumerate(contrasts):
        out=args.output_dir/d.name;out.mkdir(exist_ok=True)
        if validated:
            verify_native_outputs(args.binary, d, out/'accuracy-preflight', validated[d.name], env, args.settings)
            if args.baseline_binary:
                verify_native_outputs(args.baseline_binary, d, out/'baseline-accuracy-preflight', validated[d.name], env,
                                      args.settings)
        for repeat in range(1,args.repeats+1):
            if args.rust_only:
                tools=('rsdeseq2','rsdeseq2_baseline') if args.baseline_binary else ('rsdeseq2',)
            else:
                tools=('rsdeseq2','DESeq2','rsdeseq2_baseline') if args.baseline_binary else ('rsdeseq2','DESeq2')
            offset=(contrast_index+repeat-1)%len(tools)
            order=tools[offset:]+tools[:offset]
            for tool in order:
                output=out/f'{tool}_rep{repeat:02d}.tsv'
                if tool in ('rsdeseq2','rsdeseq2_baseline'):
                    binary=args.binary if tool=='rsdeseq2' else args.baseline_binary
                    cmd=[str(binary.resolve()),'wald','--counts',str(d/'counts.tsv'),
                         '--design',str(d/'design_matrix.tsv'),'--output',str(output),*rust_flags(args.settings)]
                else:
                    cmd=[args.rscript,'--vanilla',str(ROOT/'scripts/benchmarks/benchmark_gtex_native_wald.R'),
                         str(d/'counts.tsv'),str(d/'design_matrix.tsv'),str(output),args.settings]
                with (out/f'{tool}_rep{repeat:02d}.log').open('w') as log:
                    resources=out/f'{tool}_rep{repeat:02d}.resources.txt'
                    start=time.perf_counter()
                    subprocess.run([args.time_bin,*time_args,'-o',str(resources),*cmd],
                                   env=env,check=True,stdout=log,stderr=subprocess.STDOUT)
                    elapsed=time.perf_counter()-start
                if tool in ('rsdeseq2', 'rsdeseq2_baseline') and validated:
                    require_hash(output,validated[d.name][SETTING_FILES[args.settings][0]],'validated numerical output')
                rss=peak_rss_bytes(resources)
                timings.append(dict(contrast=d.name,tool=tool,repetition=repeat,elapsed_s=elapsed,
                                    peak_rss_bytes=rss,peak_rss_mib=rss/(1024**2),
                                    result_sha256=sha256(output)))
                write_rows(args.output_dir/'timings.tsv',timings)
                if args.settings == 'validated':
                    reference_table = d/'reference_results.tsv'
                else:
                    # DESeq2's own default output from this repetition; each tool runs once per repetition.
                    reference_table = out/f'DESeq2_rep{repeat:02d}.tsv'
                if reference_table.exists() and reference_table != output:
                    metrics = compare(output,reference_table,RESULT_COLUMNS)
                    validate_parity_metrics(metrics)
                    for metric in metrics:
                        parity.append(dict(contrast=d.name,tool=tool,repetition=repeat,**metric))
                print(f'{d.name}: {tool} repeat {repeat}/{args.repeats}: '
                      f'{elapsed:.2f}s, peak RSS {rss/(1024**2):.2f} MiB',flush=True)
        if args.settings == 'defaults' and not args.rust_only:
            # Rust runs that preceded DESeq2 in a repetition are compared once DESeq2 has written its table.
            for repeat in range(1,args.repeats+1):
                reference_table = out/f'DESeq2_rep{repeat:02d}.tsv'
                for tool in ('rsdeseq2','rsdeseq2_baseline'):
                    output = out/f'{tool}_rep{repeat:02d}.tsv'
                    if output.exists() and not any(r['contrast']==d.name and r['tool']==tool and r['repetition']==repeat
                                                   for r in parity):
                        metrics = compare(output,reference_table,RESULT_COLUMNS)
                        validate_parity_metrics(metrics)
                        for metric in metrics:
                            parity.append(dict(contrast=d.name,tool=tool,repetition=repeat,**metric))
        rust_hashes={r['result_sha256'] for r in timings if r['contrast']==d.name and r['tool']=='rsdeseq2'}
        if len(rust_hashes) != 1:
            raise ValueError(f'rsdeseq2 results differ between repetitions for {d.name}')
        rust=[r['elapsed_s'] for r in timings if r['contrast']==d.name and r['tool']=='rsdeseq2']
        reference=[r['elapsed_s'] for r in timings if r['contrast']==d.name and r['tool']=='DESeq2']
        rust_memory=[r['peak_rss_mib'] for r in timings if r['contrast']==d.name and r['tool']=='rsdeseq2']
        reference_memory=[r['peak_rss_mib'] for r in timings if r['contrast']==d.name and r['tool']=='DESeq2']
        with (d/'counts.tsv').open() as h:
            samples=len(next(csv.reader(h,delimiter='\t')))-1
        with (d/'counts.tsv').open() as h:
            genes=sum(1 for _ in h)-1
        row=dict(contrast=d.name,settings=args.settings,n_samples=samples,n_genes=genes,repeats=args.repeats,
            rust_threads=args.rust_threads,blas_threads=args.blas_threads,
            rust_median_s=statistics.median(rust),rust_peak_rss_mib=statistics.median(rust_memory),
            rust_min_peak_rss_mib=min(rust_memory),rust_max_peak_rss_mib=max(rust_memory),
            rust_min_s=min(rust),rust_max_s=max(rust),rust_result_sha256=next(iter(rust_hashes)))
        if reference:
            row.update(deseq2_median_s=statistics.median(reference),
                speedup=statistics.median(reference)/statistics.median(rust),
                deseq2_peak_rss_mib=statistics.median(reference_memory),
                memory_ratio=statistics.median(reference_memory)/statistics.median(rust_memory),
                deseq2_min_peak_rss_mib=min(reference_memory),deseq2_max_peak_rss_mib=max(reference_memory),
                deseq2_min_s=min(reference),deseq2_max_s=max(reference))
        summary.append(row)
        if args.baseline_binary:
            baseline=[r for r in timings if r['contrast']==d.name and r['tool']=='rsdeseq2_baseline']
            baseline_s=statistics.median(r['elapsed_s'] for r in baseline)
            baseline_rss=statistics.median(r['peak_rss_mib'] for r in baseline)
            summary[-1].update(rust_baseline_median_s=baseline_s,
                rust_release_speedup=baseline_s/statistics.median(rust),
                rust_baseline_peak_rss_mib=baseline_rss,
                rust_release_memory_ratio=baseline_rss/statistics.median(rust_memory))
        write_rows(args.output_dir/'summary.tsv',summary)
        if parity:
            write_rows(args.output_dir/'parity.tsv',parity)
    for row in frozen:
        d=next(d for d in all_contrasts if d.name==row['contrast'])
        if sha256(d/row['file'])!=row['sha256']:
            raise ValueError('Frozen input/reference was modified')
    require_hash(args.binary,binary_hash,'binary')
    if args.baseline_binary:
        require_hash(args.baseline_binary,baseline_hash,'baseline binary')
    for contrast_name, outputs in validated.items():
        for name, expected in outputs.items():
            require_hash(args.validated_results_root/contrast_name/name, expected, 'frozen native baseline')
    if validated:
        require_hash(args.validated_output_hashes, acceptance['validated_output_manifest_sha256'], 'native output manifest')
    if not args.exploration:
        require_hash(args.reference_hashes, acceptance['reference_manifest_sha256'], 'reference manifest')
    acceptance.update(accepted=not args.exploration, status='complete')
    (args.output_dir/'acceptance.json').write_text(json.dumps(acceptance, indent=2)+'\n')
    print('All frozen inputs and references unchanged.',flush=True)

if __name__=='__main__':
    main()
