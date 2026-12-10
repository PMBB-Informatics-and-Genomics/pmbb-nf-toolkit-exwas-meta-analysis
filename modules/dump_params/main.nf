// Write the params of this run to Summary/exwas_meta_params.json (manifest.json also lists them).
process DUMP_PARAMS {
    label 'process_single'
    publishDir "${params.outdir}/Summary/", mode: params.publish_dir_mode

    input:
        val params_json

    output:
        path 'exwas_meta_params.json', emit: json

    script:
        """
        cat > exwas_meta_params.json <<'PARAMS_EOF'
${params_json}
PARAMS_EOF
        """

    stub:
        """
        touch exwas_meta_params.json
        """
}
