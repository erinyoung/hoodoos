include { SELECTFASTAS   } from '../../../modules/local/selectfastas'
include { SKANIRECRUIT   } from '../../../modules/local/skanirecruit'
include { FILTERCLUSTERS } from '../../../modules/local/filterclusters'
include { SKA2BUILD      } from '../../../modules/local/ska2build'
include { SKA2ALIGN      } from '../../../modules/local/ska2align'
include { IQTREE         } from '../../../modules/nf-core/iqtree/main'
include { SNPDISTS       } from '../../../modules/nf-core/snpdists/main'

workflow CLUSTER_ISOLATES {

    take:
    ch_resistogrid_tsv // path: resistogrid_matrix.tsv
    ch_fasta_dir       // path: directory of *.fasta.gz
    cluster_params     // map: cluster_params

    main:
    SELECTFASTAS (
        ch_resistogrid_tsv,
        ch_fasta_dir,
        cluster_params
    )

    ch_pd_by_cluster = SELECTFASTAS.out.matched_dirs
        .flatten()
        .map { dir -> tuple(dir.name, dir) }

    ch_recruit_input = ch_pd_by_cluster
        .combine(SELECTFASTAS.out.unmatched_dir)

    SKANIRECRUIT (
        ch_recruit_input
    )

    ch_cluster_dirs = SKANIRECRUIT.out.cluster_fastas_dir
        .flatten()
        .filter { dir -> dir.isDirectory() && dir.name != '@eaDir' }

    ch_recruit_clusters = ch_cluster_dirs
        .map { dir -> tuple(dir.name, dir) }

    FILTERCLUSTERS (
        ch_recruit_clusters,
        cluster_params.min_size ?: 4,
        cluster_params.max_size ?: 0
    )

    ch_filtered_clusters = FILTERCLUSTERS.out.filtered_dirs
        .flatten()
        .filter { dir -> dir.isDirectory() && dir.name != '@eaDir' }
        .map { dir -> tuple(dir.name, dir) }

    SKA2BUILD ( ch_filtered_clusters )
    SKA2ALIGN ( SKA2BUILD.out.skf )

    ch_ska2_aln_meta = SKA2ALIGN.out.aln
        .map { cluster_id, aln -> tuple([id: cluster_id], aln) }

    SNPDISTS (
        ch_ska2_aln_meta
    )

    ch_iqtree_in = SKA2ALIGN.out.aln
        .map { cluster_id, aln -> tuple([id: cluster_id], aln, []) }

    IQTREE (
        ch_iqtree_in,
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        [],
        []
    )

    emit:
    cluster_dirs    = ch_cluster_dirs
    matched_dirs    = SELECTFASTAS.out.matched_dirs
    unmatched_dir   = SELECTFASTAS.out.unmatched_dir
    selection_tsv   = SELECTFASTAS.out.selection
    recruitment_tsv = SKANIRECRUIT.out.recruitment_tsv
    bounds_tsv      = SKANIRECRUIT.out.bounds_tsv
    aln             = SKA2ALIGN.out.aln
    distances       = SKA2ALIGN.out.distances
    snp_dists       = SNPDISTS.out.tsv
    phylogeny       = IQTREE.out.phylogeny
    versions        = SELECTFASTAS.out.versions_selectfastas
        .mix(SKANIRECRUIT.out.versions_skani)
        .mix(FILTERCLUSTERS.out.versions_python)
        .mix(SKA2BUILD.out.versions_ska)
        .mix(SKA2ALIGN.out.versions_ska)
        .mix(SNPDISTS.out.versions_snpdists)
        .mix(IQTREE.out.versions_iqtree)
}