// Meta-analyze the rare single-variant tests of one analysis x phenotype across its cohorts.
// group_files: joint group files (MERGE_GROUP_FILES), or an empty list for no annotation.
process SINGLES_META_TESTS {
    label 'process_single'
    tag "${analysis} ${pheno}"
    publishDir "${params.outdir}/ExWAS_Meta/Sumstats/", mode: params.publish_dir_mode

    // Inputs are gzipped: allow ~10x their size once read, plus the group files
    memory {
        def ss_gb = sumstats_file_list.sum { it.size() } / (1024.0 ** 3) * 10
        def grp_gb = (group_files instanceof List ? group_files : [group_files]).sum(0) { it.size() } / (1024.0 ** 3)
        def need = Math.max(4, (Math.ceil((ss_gb + grp_gb) * 40) + 4).toLong())
        Math.min(need, 128).GB * task.attempt
    }
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
        tuple val(analysis), val(pheno), val(cohort_list), path(sumstats_file_list, stageAs: 'munged/*')
        path group_files, stageAs: 'groups/*'

    output:
        tuple val(analysis), val(pheno), path("${analysis}.${pheno}.meta_singles.txt.gz"), emit: sumstats
        tuple val(analysis), val(pheno), path("${analysis}.${pheno}.meta_singles.filtered.txt"), emit: filtered
        tuple val(analysis), val(pheno), path("${analysis}.${pheno}.meta_singles.Ns.txt"), emit: sample_sizes
        tuple val(analysis), val(pheno), path("${analysis}.${pheno}.meta_singles.effects.txt.gz"), emit: effects
        path "${analysis}.${pheno}.meta_singles.test_counts.txt", emit: test_counts

    script:
        def groups = group_files instanceof List ? group_files : [group_files]
        def group_args = groups ? "--group_files ${groups.join(' ')}" : ''
        """
        do_meta_statistical_tests.py \\
            --singles \\
            --analysis '${analysis}' \\
            --pheno '${pheno}' \\
            --sumstats ${sumstats_file_list} \\
            --pthresh ${params.p_cutoff_summarize} \\
            --output_test_counts ${analysis}.${pheno}.meta_singles.test_counts.txt \\
            --min_mac ${params.min_mac} \\
            --min_cc_mac ${params.min_cc_mac} \\
            ${group_args}
        """

    stub:
        """
        touch ${analysis}.${pheno}.meta_singles.txt.gz
        touch ${analysis}.${pheno}.meta_singles.filtered.txt
        touch ${analysis}.${pheno}.meta_singles.Ns.txt
        touch ${analysis}.${pheno}.meta_singles.effects.txt.gz
        touch ${analysis}.${pheno}.meta_singles.test_counts.txt
        """
}
