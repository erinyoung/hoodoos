process PDMERGEIN {
    tag 'Merging Input with PD'
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    path pd_file
    path input_file
    val pd_params

    output:
    path "merged_input.csv", emit: csv
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args         = task.ext.args ?: ''
    def bio_col      = pd_params.biosample_column ?: params.biosample_column
    def bio_col_arg  = bio_col ? "--biosample-col \"${bio_col}\"" : ''
    def recent_arg   = pd_params.recent_months ? "--recent-months ${pd_params.recent_months}" : ''
    def max_date_arg = pd_params.max_date ? "--max-date ${pd_params.max_date}" : ''
    """
    pd_merge_in.py \\
        $args \\
        --input_tsv "$input_file" \\
        --pd_csv "$pd_file" \\
        $bio_col_arg \\
        $recent_arg \\
        $max_date_arg \\
        --output merged_input.csv
    """

    stub:
    def args = task.ext.args ?: ''
    """
    echo "stub args: ${args}"
    cp "${moduleDir}/tests/data/merged_input.csv" merged_input.csv
    """
}