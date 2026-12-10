#!/usr/bin/env python3
"""Merge several SAIGE group files (e.g. one per cohort or biobank) into one joint group file.

Each gene keeps the union of its variants; a variant takes the annotation from the last file
that lists it, or `other` if a `var` line has no matching `anno` line. Fields may be
separated by tabs or spaces (SAIGE accepts both). Output is tab-separated, genes and
variants sorted.
"""
import argparse as ap


def make_arg_parser():
    parser = ap.ArgumentParser(description=__doc__)
    parser.add_argument('--input_group_files', nargs='+', required=True, help='SAIGE group files to merge.')
    parser.add_argument('--output_file', required=True, help='Path to the output joint group file.')
    return parser


def merge(group_files):
    """Return {gene_id: {variant_id: annotation}} over all files."""
    joint_groups = {}
    for g_file in group_files:
        print(f"Processing group file: {g_file}")
        pending_vars = {}  # gene_id -> variants from a 'var' line still waiting for 'anno'
        with open(g_file) as f:
            for line in f:
                parts = line.split()
                if len(parts) < 3:
                    continue  # skip malformed lines
                gene_id, line_type, values = parts[0], parts[1], parts[2:]
                joint_groups.setdefault(gene_id, {})
                if line_type == 'var':
                    for v in pending_vars.get(gene_id, []):
                        joint_groups[gene_id].setdefault(v, 'other')
                    pending_vars[gene_id] = values
                elif line_type == 'anno' and gene_id in pending_vars:
                    for v, anno in zip(pending_vars.pop(gene_id), values):
                        joint_groups[gene_id][v] = anno
        for gene_id, values in pending_vars.items():
            for v in values:
                joint_groups[gene_id].setdefault(v, 'other')
    return joint_groups


def write(joint_groups, path):
    with open(path, 'w') as out:
        for gene in sorted(joint_groups):
            variant_map = joint_groups[gene]
            if not variant_map:
                continue
            sorted_vars = sorted(variant_map)
            out.write(f"{gene}\tvar\t{chr(9).join(sorted_vars)}\n")
            out.write(f"{gene}\tanno\t{chr(9).join(variant_map[v] for v in sorted_vars)}\n")


def main():
    args = make_arg_parser().parse_args()
    joint = merge(args.input_group_files)
    print(f"Writing joint group file to: {args.output_file}")
    write(joint, args.output_file)


if __name__ == '__main__':
    main()
