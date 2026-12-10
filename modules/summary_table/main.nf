// Combine per-analysis outputs into one Summary/ table. mode: suggestive (with type regions or
// singles), sizes or test_counts; see bin/make_summary_tables.py.
process SUMMARY_TABLE {
    label 'process_single'
    tag "${output_name}"
    publishDir "${params.outdir}/Summary/", mode: params.publish_dir_mode

    input:
        tuple val(mode), val(type), val(output_name), path(inputs, stageAs: 'in/*')

    output:
        path output_name, emit: table

    script:
        """
        make_summary_tables.py ${mode} \\
            ${type ? "--type ${type}" : ''} \\
            --inputs ${inputs} \\
            --output ${output_name}
        """

    stub:
        """
        touch ${output_name}
        """
}
