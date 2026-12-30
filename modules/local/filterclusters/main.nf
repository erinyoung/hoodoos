process FILTERCLUSTERS {
    tag "${cluster_id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    tuple val(cluster_id), path(cluster_dir)
    val   min_size
    val   max_size

    output:
    path "filtered/${cluster_id}",                 type: 'dir', optional: true, emit: filtered_dirs
    path "${cluster_id}.cluster_size_summary.tsv",                 emit: summary_tsv
    path "${cluster_id}.kept_samples.tsv",                         emit: kept_tsv
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args    = task.ext.args ?: ''
    def max_arg = max_size && (max_size as int) > 0 ? "--max-size ${max_size}" : ''
    """
    mkdir -p filtered

    filter_clusters.py \\
        --cluster-id "${cluster_id}" \\
        --cluster-dir "${cluster_dir}" \\
        --output-dir "filtered/${cluster_id}" \\
        --summary-tsv "${cluster_id}.cluster_size_summary.tsv" \\
        --kept-tsv "${cluster_id}.kept_samples.tsv" \\
        --min-size ${min_size} \\
        ${max_arg} \\
        ${args}
    """

    stub:
    """
    mkdir -p "filtered/${cluster_id}"
    touch "filtered/${cluster_id}/STUB.fasta.gz"
    printf "cluster_id\\ttotal_fastas\\tkept_count\\tsubsampled_dropped\\tstatus\\treason\\n" > "${cluster_id}.cluster_size_summary.tsv"
    printf "cluster_id\\tsample_id\\tstatus\\n" > "${cluster_id}.kept_samples.tsv"
    """
}