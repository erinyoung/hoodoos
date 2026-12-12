process PATHOFETCH {
    tag 'Downloading recent clusters from Pathogen Detection'
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/YOUR-TOOL-HERE':
        'quay.io/biocontainers/pathofetch' }"


    input:
    path merged_csv

    output:
    path "pathofetch_recent/matrices/*.snp_distance_matrix.csv", optional: true, emit: snp_matrices
    path "pathofetch_recent/trees/*.newick_tree.newick",         optional: true, emit: newick_trees
    path "pathofetch_recent/tarballs/*.tar.gz",                   optional: true, emit: tarballs
    path "pathofetch_recent/qc/*.qc.csv",                         optional: true, emit: qc_files
    path "pathofetch_recent/recent_clusters_manifest.tsv",                      emit: manifest
    tuple val("${task.process}"), val('pathofetch'), eval("pathofetch --version"), topic: versions, emit: versions_pathofetch

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    fetch_recent_clusters.py \\
        --input ${merged_csv} \\
        --outdir pathofetch_recent \\
        --qc \\
        --require-newick \\
        ${args}

    """

    stub:
    def args = task.ext.args ?: ''
    """
    echo "stub args: ${args}"
    mkdir -p pathofetch_recent/matrices pathofetch_recent/trees pathofetch_recent/tarballs pathofetch_recent/qc
    printf "organism\\tpdg_id\\tcluster_id\\tstatus\\tmatrix_csv\\tnewick_file\\ttar_gz\\tqc_csv\\n" > pathofetch_recent/recent_clusters_manifest.tsv
    touch pathofetch_recent/matrices/STUB.snp_distance_matrix.csv
    touch pathofetch_recent/trees/STUB.newick_tree.newick
    touch pathofetch_recent/tarballs/STUB.tar.gz
    touch pathofetch_recent/qc/STUB.qc.csv
    """
}