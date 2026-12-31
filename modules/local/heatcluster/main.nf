process HEATCLUSTER {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/heatcluster:1.3.0' :
        'quay.io/biocontainers/heatcluster:1.3.0' }"

    input:
    tuple val(meta), path(distances_tsv)

    output:
    tuple val(meta), path("*.png"),           emit: plots, optional: true
    tuple val(meta), path("*_clusters.tsv"),  emit: clusters_tsv, optional: true
    tuple val("${task.process}"), val('heatcluster'), eval("heatcluster --version"), topic: versions, emit: versions_heatcluster

    when:
    task.ext.when == null || task.ext.when

    script:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: meta.id
    """
    heatcluster \\
        $args \\
        --input "${distances_tsv}" \\
        --output-prefix "${prefix}"
    """

    stub:
    def args   = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: meta.id
    """
    echo "stub args: ${args}"
    touch "${prefix}.png"
    touch "${prefix}_clusters.tsv"
    """
}