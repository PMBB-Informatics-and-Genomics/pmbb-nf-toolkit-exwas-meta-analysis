// Meta-analyze the gene-based (region) tests of one analysis x phenotype across its cohorts.
process REGIONS_META_TESTS {
    label 'process_single'
    tag "${analysis} ${pheno}"
    publishDir "${params.outdir}/ExWAS_Meta/Sumstats/", mode: params.publish_dir_mode

    memory {
        def gb = sumstats_file_list.sum { it.size() } / (1024.0 ** 3)
        def need = Math.max(4, (Math.ceil(gb * 40) + 4).toLong())
        Math.min(need, 128).GB * task.attempt
    }
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
        tuple val(analysis), val(pheno), val(cohort_list), path(sumstats_file_list, stageAs: 'munged/*')
        path gene_location_file

    output:
        tuple val(analysis), val(pheno), path("${analysis}.${pheno}.meta_regions.txt.gz"), emit: sumstats
        tuple val(analysis), val(pheno), path("${analysis}.${pheno}.meta_regions.filtered.txt"), emit: filtered
        tuple val(analysis), val(pheno), path("${analysis}.${pheno}.meta_regions.Ns.txt"), emit: sample_sizes
        tuple val(analysis), val(pheno), path("${analysis}.${pheno}.meta_regions.effects.txt.gz"), emit: effects
        path "${analysis}.${pheno}.meta_regions.test_counts.txt", emit: test_counts

    script:
        """
        do_meta_statistical_tests.py \\
            --analysis '${analysis}' \\
            --pheno '${pheno}' \\
            --sumstats ${sumstats_file_list} \\
            --pthresh ${params.p_cutoff_summarize} \\
            --geneFile ${gene_location_file} \\
            --output_test_counts ${analysis}.${pheno}.meta_regions.test_counts.txt \\
            --min_mac ${params.min_mac} \\
            --min_cc_mac ${params.min_cc_mac}
        """

    stub:
        """
        touch ${analysis}.${pheno}.meta_regions.txt.gz
        touch ${analysis}.${pheno}.meta_regions.filtered.txt
        touch ${analysis}.${pheno}.meta_regions.Ns.txt
        touch ${analysis}.${pheno}.meta_regions.effects.txt.gz
        touch ${analysis}.${pheno}.meta_regions.test_counts.txt
        """
}
