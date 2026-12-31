process SKA2BUILD {
    tag "${cluster_id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/ska2:0.5.1' :
        'quay.io/biocontainers/ska2:0.5.1' }"

    input:
    tuple val(cluster_id), path(cluster_dir)

    output:
    tuple val(cluster_id), path("${cluster_id}.skf"), emit: skf
    tuple val("${task.process}"), val('ska'), eval("ska --version | sed 's/ska //'"), topic: versions, emit: versions_ska

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: '-k 31'
    """
    python3 - <<'EOF'
    from pathlib import Path

    cluster_dir = Path("${cluster_dir}")
    fastas = []
    for ext in ("*.fasta.gz", "*.fa.gz", "*.fna.gz"):
        fastas.extend(cluster_dir.glob(ext))
    fastas = sorted(p for p in fastas if p.is_file() and "@eaDir" not in p.parts)

    manifest = Path("ska_input.tsv")
    with manifest.open("w", encoding="utf-8") as fh:
        for f in fastas:
            name = f.name
            for suf in (".fasta.gz", ".fa.gz", ".fna.gz"):
                if name.endswith(suf):
                    name = name[: -len(suf)]
                    break
            fh.write(f"{name}\\t{f.resolve()}\\n")
    EOF

    ska build \\
        -f ska_input.tsv \\
        -o "${cluster_id}" \\
        --threads ${task.cpus} \\
        ${args}
    """

    stub:
    """
    touch "${cluster_id}.skf"
    """
}