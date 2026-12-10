#!/usr/bin/env python3
"""Rename one cohort's ExWAS summary statistics to the column names the meta-analysis uses.

Writes <outDir>/<cohort>.<pheno>.munged_meta_{regions,singles}.txt.gz (tab-separated).

--colnames is a file of `internal=source` lines, one per column (written by the pipeline from
the *_cols params). Internal names: region, annot_group, max_maf (regions) or chr, pos,
effect_allele, other_allele (singles); n, n_case, n_control; beta, se, p_value (burden or
single-variant effects); p_skat, p_skato (regions). A source of `null` or an empty source
skips that column. Source columns that are not mapped are kept as they are (for example
SAIGE's mac, mac_case, mac_control, variant_id), unless their name is an internal test
column (p_/beta_/se_ burden or single, p_skat, p_skato), a mapped internal name, or a raw test
statistic (p_value*, beta*, se_*, standard_error*, such as SAIGE's p_value_burden when
burden_cols is null): only mapped columns supply those.
"""
import argparse as ap
import sys

import numpy as np
import pandas as pd


def make_arg_parser():
    parser = ap.ArgumentParser(description=__doc__, formatter_class=ap.RawDescriptionHelpFormatter)
    parser.add_argument('-p', '--pheno', required=True, help='Phenotype')
    parser.add_argument('-c', '--cohort', required=True, help='Cohort')
    parser.add_argument('-s', '--sumstats', required=True, help='Path to sumstats file')
    parser.add_argument('--colnames', required=True, help='File with internal=source column name lines')
    parser.add_argument('-o', '--outDir', default='./', help='Output directory. Default: current working directory')
    parser.add_argument('--singles', action='store_true', help='Use flag if munging single-variant tests')
    return parser


def read_colnames(path):
    """Parse `internal=source` lines into {internal: source}, dropping null/empty sources."""
    mapping = {}
    for row in open(path).read().splitlines():
        if not row.strip():
            continue
        internal, _, source = row.partition('=')
        internal, source = internal.strip(), source.strip()
        if source in ('', 'null', 'None'):
            continue
        mapping[internal] = source
    return mapping


def internal_name(key, is_singles):
    """Effect keys (beta, se, p_value) get a _single / _burden suffix; others are kept."""
    suffix = 'single' if is_singles else 'burden'
    return {'p_value': f'p_{suffix}', 'beta': f'beta_{suffix}', 'se': f'se_{suffix}'}.get(key, key)


def munge(df, mapping, is_singles):
    rename = {}
    for key, source in mapping.items():
        if source in df.columns:
            rename[source] = internal_name(key, is_singles)
    targets = set(rename.values())
    # Drop unmapped source columns named like a mapped target (they would duplicate it, e.g.
    # SAIGE's SKAT-O `p_value` next to a burden p-value mapped to p_value) or like a test column
    # (SAIGE's own beta_burden / se_burden must not count as burden effects when burden_cols is null)
    reserved = targets | {internal_name(c, is_singles) for c in ['p_value', 'beta', 'se']} | {'p_skat', 'p_skato'}
    raw_stat = ('p_value', 'beta', 'se_', 'standard_error')
    collide = [c for c in df.columns if c not in rename and (c in reserved or c.startswith(raw_stat))]
    df = df.drop(columns=collide).rename(columns=rename)

    info_cols = ['chr', 'pos', 'effect_allele', 'other_allele'] if is_singles else ['region', 'annot_group', 'max_maf']
    missing = [c for c in info_cols if c not in df.columns]
    if missing:
        sys.exit(f'Cannot munge: missing info columns {missing} (check the *_info_cols params)')

    if is_singles:
        # SAIGE marks ultra-rare collapsed rows with chr/pos "UR"
        df = df[(df['chr'].astype(str) != 'UR') & (df['pos'].astype(str) != 'UR')]

    effect_cols = [internal_name(c, is_singles) for c in ['p_value', 'beta', 'se']]
    present = [c for c in effect_cols if c in df.columns]
    if present and len(present) != len(effect_cols):
        kind = 'singles' if is_singles else 'burden'
        sys.exit(f'Cannot munge: missing {kind} effect columns {[c for c in effect_cols if c not in df.columns]}')

    for c in ['n', 'n_case', 'n_control']:
        if c not in df.columns:
            df[c] = np.nan
    return df


def main():
    args = make_arg_parser().parse_args()
    kind = 'singles' if args.singles else 'regions'
    out_dir = args.outDir.rstrip('/') or '.'
    output_name = f'{out_dir}/{args.cohort}.{args.pheno}.munged_meta_{kind}.txt.gz'

    mapping = read_colnames(args.colnames)
    print(f'{args.cohort} {args.pheno} {kind}: column map {mapping}')
    df = munge(pd.read_table(args.sumstats), mapping, args.singles)
    print(f'{len(df)} rows, columns {list(df.columns)}')
    df.to_csv(output_name, index=False, sep='\t', na_rep='NA', compression={'method': 'gzip', 'mtime': 0})


if __name__ == '__main__':
    main()
