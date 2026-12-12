process RESISTOGRID {
    tag "Splitting PD AMR column"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/resistogrid:latest':
        'quay.io/biocontainers/resistogrid:latest' }"

    input:
    path input_file
    val pd_params

    output:
    path "resistogrid_matrix.tsv", emit: tsv
    tuple val("${task.process}"), val('resistogrid'), eval('resistogrid -v 2>&1 | awk \'{print NF}\''), topic: versions, emit: versions_resistogrid

    when:
    task.ext.when == null || task.ext.when

    script:
    def args            = task.ext.args ?: ''
    def gene_filter_arg = pd_params.filter_amr ? "-g \"${pd_params.filter_amr}\"" : ''
    """
    resistogrid \\
        -f ${input_file} \\
        -o resistogrid_matrix.tsv \\
        --group-by hierarchical \\
        ${gene_filter_arg} \\
        ${args}
    """

    stub:
    def args            = task.ext.args ?: ''
    def prefix          = task.ext.prefix ?: (pd_params.id ?: pd_params.bioproject ?: 'resistogrid')
    def gene_filter_arg = pd_params.filter_amr ? "-g \"${pd_params.filter_amr}\"" : ''

    """
    echo "resistogrid \\
        -f ${input_file} \\
        -o resistogrid_matrix.tsv \\
        --group-by hierarchical \\
        ${gene_filter_arg} \\
        ${args}"
    touch resistogrid_matrix.tsv
    """
}