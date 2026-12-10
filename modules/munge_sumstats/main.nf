// Rename one cohort x phenotype sumstats file to the meta-analysis column names.
// type is 'regions' (gene-based tests) or 'singles' (single-variant tests).
process MUNGE_SUMSTATS {
    label 'process_single'
    tag "${type} ${cohort} ${pheno}"
    publishDir "${params.outdir}/ExWAS_Meta/Input_Munged/", mode: params.publish_dir_mode

    input:
        // colnames: [internal_name: source_column], from the *_cols params
        tuple val(type), val(cohort), val(pheno), path(sumstats_file), val(colnames)

    output:
        tuple val(type), val(cohort), val(pheno), path("${cohort}.${pheno}.munged_meta_${type}.txt.gz"), emit: munged

    script:
        def col_lines = colnames.collect { k, v -> "${k}=${v}" }.join('\n')
        """
        cat > colnames.txt <<'COLS_EOF'
${col_lines}
COLS_EOF
        munge_sumstats_for_exwas_meta.py \\
            ${type == 'singles' ? '--singles' : ''} \\
            -c '${cohort}' \\
            -p '${pheno}' \\
            -s ${sumstats_file} \\
            --colnames colnames.txt
        """

    stub:
        """
        touch ${cohort}.${pheno}.munged_meta_${type}.txt.gz
        """
}
