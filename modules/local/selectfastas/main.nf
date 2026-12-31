process SELECTFASTAS {
    tag "Selecting input FASTAs from ${fasta_dir}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'quay.io/biocontainers/python:3.12' }"

    input:
    path input_file
    path fasta_dir
    val  cluster_params

    output:
    path "matched/*", type: 'dir', emit: matched_dirs, optional: true
    path "unmatched",  type: 'dir', emit: unmatched_dir, optional: true
    path "selected_isolates.tsv",   emit: selection
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_selectfastas

    when:
    task.ext.when == null || task.ext.when

    script:
    def args        = task.ext.args ?: ''
    def name_col    = cluster_params.name_column ?: params.name_column ?: 'Lab Accession'
    def bio_col     = cluster_params.biosample_column ?: params.biosample_column ?: 'BioSample Accession'
    def max_size    = cluster_params.max_size ?: 0
    """
    mkdir -p matched unmatched

    select_cluster_fastas.py \\
        --merged-tsv "${input_file}" \\
        --fasta-dir "${fasta_dir}" \\
        --matched-dir matched \\
        --unmatched-dir unmatched \\
        --manifest selected_isolates.tsv \\
        --name-col "${name_col}" \\
        ${args}
    """

    stub:
    """
    mkdir -p matched/PDS000127273.60 unmatched
    touch matched/PDS000127273.60/GCA_028635255.3.fasta.gz
    touch unmatched/STUB_UNMATCHED.fasta.gz
    cp "${moduleDir}/tests/data/selected_isolates.tsv" selected_isolates.tsv
    """
}