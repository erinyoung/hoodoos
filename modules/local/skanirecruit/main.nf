process SKANIRECRUIT {
    tag "${cluster_id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/skani:0.4.0' :
        'quay.io/biocontainers/skani:0.4.0' }"

    input:
    tuple val(cluster_id), path(matched_cluster_dir), path(unmatched_dir)

    output:
    path "combined/${cluster_id}",              emit: cluster_fastas_dir
    path "recruited/${cluster_id}/*.fasta.gz",  optional: true, emit: recruited_fastas
    path "${cluster_id}.skani_recruitment.tsv", emit: recruitment_tsv
    path "${cluster_id}.cluster_ani_bounds.tsv",emit: bounds_tsv
    tuple val("${task.process}"), val('skani'), eval("skani --version | sed 's/skani //'"), topic: versions, emit: versions_skani

    script:
    def args = task.ext.args ?: ''
    """
    mkdir -p "matched_in/${cluster_id}" unmatched_in recruited "combined/${cluster_id}"

    cp -f "${matched_cluster_dir}"/*.fasta.gz "matched_in/${cluster_id}/" 2>/dev/null || true
    cp -f "${matched_cluster_dir}"/*.fasta.gz "combined/${cluster_id}/" 2>/dev/null || true
    cp -f "${unmatched_dir}"/*.fasta.gz unmatched_in/ 2>/dev/null || true

    recruit_with_skani.py \\
        --matched-root matched_in \\
        --unmatched-dir unmatched_in \\
        --recruited-dir recruited \\
        --recruitment-tsv "${cluster_id}.skani_recruitment.tsv" \\
        --bounds-tsv "${cluster_id}.cluster_ani_bounds.tsv" \\
        --threads ${task.cpus} \\
        --sample-size 10 \\
        --sd-mult 2.0 \\
        --min-ani 99.75 \\
        --fallback-min-ani 99.75 \\
        --link-mode copy \\
        ${args}

    if [ -d "recruited/${cluster_id}" ]; then
        cp -f "recruited/${cluster_id}"/*.fasta.gz "combined/${cluster_id}/" 2>/dev/null || true
    fi
    """

    stub:
    def args = task.ext.args ?: ''
    """
    echo "stub args: ${args}"
    mkdir -p "combined/${cluster_id}" "recruited/${cluster_id}"
    touch "combined/${cluster_id}/STUB.fasta.gz"
    touch "recruited/${cluster_id}/STUB.fasta.gz"
    cp "${moduleDir}/tests/data/PDS000127273.60.skani_recruitment.tsv" "${cluster_id}.skani_recruitment.tsv"
    cp "${moduleDir}/tests/data/PDS000127273.60.cluster_ani_bounds.tsv" "${cluster_id}.cluster_ani_bounds.tsv"
    """
}