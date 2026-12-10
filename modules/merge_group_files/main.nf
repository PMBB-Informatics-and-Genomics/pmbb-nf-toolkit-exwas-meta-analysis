// Merge the SAIGE group files of several cohorts/biobanks into one joint group file per chromosome.
// The singles meta-analysis uses it to annotate each variant with its genes and masks.
process MERGE_GROUP_FILES {
    label 'process_single'
    publishDir "${params.outdir}/ExWAS_Meta/Joint_Group_Files/", mode: params.publish_dir_mode

    // The merge holds every gene -> variant -> annotation in memory
    memory {
        def gb = input_group_files.sum { it.size() } / (1024.0 ** 3)
        def need = Math.max(4, (Math.ceil(gb * 25) + 4).toLong())
        Math.min(need, 128).GB * task.attempt
    }
    errorStrategy { task.exitStatus in 137..140 ? 'retry' : 'terminate' }
    maxRetries 2

    input:
        tuple val(chr), path(input_group_files, stageAs: '?/*')

    output:
        path "joint_group_files.chr${chr}.txt", emit: joint_group_file

    script:
        """
        merge_group_files.py \\
            --input_group_files ${input_group_files} \\
            --output_file joint_group_files.chr${chr}.txt
        """

    stub:
        """
        touch joint_group_files.chr${chr}.txt
        """
}
