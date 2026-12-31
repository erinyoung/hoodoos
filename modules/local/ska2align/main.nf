process SKA2ALIGN {
    tag "${cluster_id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ska2:0.5.1' :
        'quay.io/biocontainers/ska2:0.5.1' }"

    input:
    tuple val(cluster_id), path(skf)

    output:
    tuple val(cluster_id), path("${cluster_id}.aln"),           emit: aln
    tuple val(cluster_id), path("${cluster_id}.distances.tsv"), emit: distances
    tuple val("${task.process}"), val('ska'), eval("ska --version | sed 's/ska //'"), topic: versions, emit: versions_ska

    when:
    task.ext.when == null || task.ext.when

    script:
    def align_args = task.ext.args ?: '--filter no-const'
    """
    ska align ${align_args} --threads ${task.cpus} "${skf}" > "${cluster_id}.aln"
    ska distance -o "${cluster_id}.distances.tsv" "${skf}"
    """

    stub:
    """
    touch "${cluster_id}.aln"
    cp "${moduleDir}/tests/data/PDS000127273.60.distances.tsv" "${cluster_id}.distances.tsv"
    """
}