#!/usr/bin/env python3
"""Combine per-(analysis, phenotype) meta-analysis outputs into the Summary/ tables.

  suggestive --type regions|singles   *.meta_{regions,singles}.filtered.txt -> top-hits CSV
  sizes                               *.Ns.txt -> analysis x phenotype x test type sample sizes CSV
  test_counts                         *.test_counts.txt -> number of tests CSV
"""
import argparse as ap

import pandas as pd


def suggestive(inputs, kind):
    dfs = [pd.read_table(f) for f in inputs]
    df = pd.concat(dfs) if dfs else pd.DataFrame()
    sort_cols = ['region', 'annot_group', 'max_maf'] if kind == 'regions' else ['chr', 'pos']
    sort_cols = ['analysis', 'phenotype'] + sort_cols
    present = [c for c in sort_cols if c in df.columns]
    if present and not df.empty:
        df = df.sort_values(by=present, kind='mergesort')
    return df


def sizes(inputs):
    dfs = []
    for f in inputs:
        d = pd.read_table(f, index_col='col_name', dtype=str)['value']
        # <analysis>.<pheno>.meta_{regions,singles}.Ns.txt
        d['TEST_TYPE'] = 'singles' if '.meta_singles.' in str(f) else 'regions'
        dfs.append(d)
    df = pd.concat(dfs, axis=1).transpose()
    cols = ['ANALYSIS', 'PHENO', 'TEST_TYPE', 'N_Samples', 'N_Cases', 'N_Controls']
    df = df[[c for c in cols if c in df.columns]]
    # whole numbers (N_Samples is an effective N for binary traits, so round it); 0 and -9 mean missing
    for col in ['N_Samples', 'N_Cases', 'N_Controls']:
        if col in df.columns:
            num = pd.to_numeric(df[col], errors='coerce').round()
            df[col] = num.mask(num.isin([0, -9])).astype('Int64')
    return df.sort_values(by=['ANALYSIS', 'PHENO', 'TEST_TYPE'])


def test_counts(inputs):
    df = pd.concat([pd.read_table(f) for f in inputs], ignore_index=True)
    sort_cols = [c for c in ['analysis', 'phenotype', 'annot_group', 'max_maf'] if c in df.columns]
    return df.astype({c: str for c in sort_cols}).sort_values(by=sort_cols, kind='mergesort')


def main():
    parser = ap.ArgumentParser(description=__doc__, formatter_class=ap.RawDescriptionHelpFormatter)
    parser.add_argument('mode', choices=['suggestive', 'sizes', 'test_counts'])
    parser.add_argument('--type', choices=['regions', 'singles'], help='suggestive only')
    parser.add_argument('--inputs', nargs='+', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()

    if args.mode == 'suggestive':
        if not args.type:
            parser.error('suggestive needs --type')
        df = suggestive(args.inputs, args.type)
    elif args.mode == 'sizes':
        df = sizes(args.inputs)
    else:
        df = test_counts(args.inputs)
    df.to_csv(args.output, index=False, na_rep='NA')
    print(f'{args.output}: {len(df)} rows')


if __name__ == '__main__':
    main()
