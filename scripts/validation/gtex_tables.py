"""Read and compare the frozen GTEx and Pasilla validation tables."""

import csv
import hashlib
import math

RESULT_COLUMNS = ('baseMean', 'dispersion', 'log2FoldChange', 'lfcSE', 'stat', 'pvalue', 'padj')

def read_rows(path):
    with path.open(newline='') as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f'missing or duplicate columns: {path}')
        rows = list(reader)
        if not rows or any(None in row or None in row.values() for row in rows):
            raise ValueError(f'empty or malformed table: {path}')
        return rows

def write_rows(path, rows):
    with path.open('w', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)

def numeric(value):
    if value in ('NA', 'NaN', ''):
        return math.nan
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f'invalid non-finite numeric value: {value}')
    return number

def gene_rows(path, columns):
    rows = read_rows(path)
    if any(not row.get('gene') or not set(columns) <= row.keys() for row in rows):
        raise ValueError(f'missing gene or numerical column: {path}')
    genes = {row['gene']: row for row in rows}
    if len(genes) != len(rows):
        raise ValueError(f'duplicate genes: {path}')
    return genes

def verify_reference_hashes(path, actual):
    published_rows = read_rows(path)  # Missing manifest is a hard failure.
    published = {(r['contrast'],r['file']):r['sha256'] for r in published_rows}
    expected = {(r['contrast'],r['file']):r['sha256'] for r in actual}
    if len(published) != len(published_rows) or len(expected) != len(actual) or published != expected:
        raise ValueError('input/reference hashes differ from the frozen comparison')

def compare(actual, reference, columns):
    got = gene_rows(actual, columns)
    expected = gene_rows(reference, columns)
    if got.keys() != expected.keys():
        raise ValueError(f'gene coverage mismatch: {actual}')
    rows = []
    for column in columns:
        errors = []
        mismatches = 0
        worst_gene = ''
        maximum = 0.0
        for gene, row in expected.items():
            a, b = numeric(got[gene][column]), numeric(row[column])
            if math.isfinite(a) != math.isfinite(b):
                mismatches += 1
            elif math.isfinite(a):
                error = abs(a-b)
                errors.append(error)
                if error > maximum:
                    maximum, worst_gene = error, gene
        errors.sort()
        n = len(errors)
        rows.append(dict(column=column, n_genes=len(expected), n_finite=n,
            finite_na_mismatches=mismatches,
            median_abs=errors[n//2] if n else math.nan,
            p99_abs=errors[min(n-1, int(.99*n))] if n else math.nan,
            max_abs=maximum, worst_gene=worst_gene))
    return rows

def sha256(path):
    digest = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(1024*1024), b''):
            digest.update(block)
    return digest.hexdigest()
