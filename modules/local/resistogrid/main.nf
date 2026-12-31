process RESISTOGRID {
    tag "Splitting PD AMR column"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/resistogrid:0.4.7.20261028.1--pyhdfd78af_0' :
        'quay.io/biocontainers/resistogrid:0.4.7.20261028.1--pyhdfd78af_0' }"

    input:
    path input_file
    val pd_params

    output:
    path "resistogrid_matrix.tsv", emit: tsv
    tuple val("${task.process}"), val('resistogrid'), eval('python3 -c "import importlib.metadata as m; print(m.version(\'resistogrid\'))"'), topic: versions, emit: versions_resistogrid

    when:
    task.ext.when == null || task.ext.when

    script:
    def args            = task.ext.args ?: ''
    def bio_col         = pd_params.biosample_column ?: params.biosample_column ?: 'BioSample Accession'
    def gene_filter_arg = pd_params.filter_amr ? "--gene-filter ${pd_params.filter_amr}" : ''
    """
    build_amr_matrix.py \\
        --input "${input_file}" \\
        --output resistogrid_matrix.tsv \\
        --id-col "${bio_col}" \\
        ${gene_filter_arg} \\
        ${args}
    """

    stub:
    def args            = task.ext.args ?: ''
    def bio_col         = pd_params.biosample_column ?: params.biosample_column ?: 'BioSample Accession'
    def gene_filter_arg = pd_params.filter_amr ? "--gene-filter ${pd_params.filter_amr}" : ''
    """
    echo "build_amr_matrix.py --input ${input_file} --output resistogrid_matrix.tsv --id-col '${bio_col}' ${gene_filter_arg} ${args}"
    cp "${moduleDir}/tests/data/resistogrid_matrix.tsv" resistogrid_matrix.tsv
    """
}