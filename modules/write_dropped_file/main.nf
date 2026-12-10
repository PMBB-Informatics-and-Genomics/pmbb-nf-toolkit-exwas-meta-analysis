// List the expected cohort x phenotype x test-type sumstats that were missing (or empty)
// and so left out of the meta-analysis. One "cohort, phenotype, type" line each; empty if none.
process WRITE_DROPPED_FILE {
    label 'process_single'
    publishDir "${params.outdir}/ExWAS_Meta/", mode: params.publish_dir_mode

    input:
        val dropped_lines

    output:
        path 'sumstats_dropped.txt', emit: dropped

    script:
        def text = dropped_lines ? dropped_lines.join('\n') + '\n' : ''
        """
        cat > sumstats_dropped.txt <<'DROPPED_EOF'
${text}DROPPED_EOF
        """

    stub:
        """
        touch sumstats_dropped.txt
        """
}
