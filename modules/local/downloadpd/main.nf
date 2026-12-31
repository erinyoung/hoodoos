process DOWNLOADPD {
    tag "${pd_params.bioproject}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    val pd_params

    output:
    path "pathogen_isolates.csv", emit: csv
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args         = task.ext.args ?: ''
    def min_date_arg = pd_params.min_date ? "--min-date ${pd_params.min_date}" : ''
    def max_date_arg = pd_params.max_date ? "--max-date ${pd_params.max_date}" : '--max-date $(date +%Y-%m-%d)'
    def organism_arg = pd_params.filter_organisms ? "--organism \"${pd_params.filter_organisms}\"" : ''
    """
    download_pd.py \\
        $args \\
        --bioproject "${pd_params.bioproject}" \\
        $min_date_arg \\
        $max_date_arg \\
        $organism_arg
    """

    stub:
    def args = task.ext.args ?: ''
    """
    echo "stub args: ${args}"
    cp "${moduleDir}/tests/data/pathogen_isolates.csv" pathogen_isolates.csv
    """
}