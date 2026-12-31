process PATHOFETCH {
    tag 'Downloading recent clusters from Pathogen Detection'
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/pathofetch:0.7.2--pyh106432d_0' :
        'quay.io/biocontainers/pathofetch:0.7.2--pyh106432d_0' }"

    input:
    path merged_csv

    output:
    path "pathofetch_recent/matrices/*.snp_distance_matrix.csv", optional: true, emit: snp_matrices
    path "pathofetch_recent/trees/*.newick_tree.newick",         optional: true, emit: newick_trees
    path "pathofetch_recent/tarballs/*.tar.gz",                   optional: true, emit: tarballs
    path "pathofetch_recent/qc/*.qc.csv",                         optional: true, emit: qc_files
    path "pathofetch_recent/recent_clusters_manifest.tsv",                      emit: manifest
    tuple val("${task.process}"), val('pathofetch'), eval("pathofetch --version 2>&1 | sed -E 's/^[^0-9]*//'"), topic: versions, emit: versions_pathofetch
    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    """
    fetch_recent_clusters.py \\
        --input ${merged_csv} \\
        --outdir pathofetch_recent \\
        --qc \\
        ${args}
    """

    stub:
    def args = task.ext.args ?: ''
    """
    echo "stub args: ${args}"
    mkdir -p pathofetch_recent/matrices pathofetch_recent/trees pathofetch_recent/tarballs pathofetch_recent/qc
    cp "${moduleDir}/tests/data/recent_clusters_manifest.tsv" pathofetch_recent/recent_clusters_manifest.tsv
    touch pathofetch_recent/matrices/PDS000127273.60.snp_distance_matrix.csv
    touch pathofetch_recent/trees/PDS000127273.60.newick_tree.newick
    touch pathofetch_recent/tarballs/PDS000127273.60.tar.gz
    touch pathofetch_recent/qc/PDS000127273.60.qc.csv
    """
}