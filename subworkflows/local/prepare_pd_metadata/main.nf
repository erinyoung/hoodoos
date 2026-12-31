include { DOWNLOADPD  } from '../../../modules/local/downloadpd'
include { PDMERGEIN   } from '../../../modules/local/pdmergein'
include { RESISTOGRID } from '../../../modules/local/resistogrid'
include { PATHOFETCH  } from '../../../modules/local/pathofetch'

workflow PREPARE_PD_METADATA {

    take:
    ch_samples // channel: samplesheet read in from --input
    pd_params  // map: params for prepare_pd_metadata

    main:

    // NCBI Pathogen Detection queries are not run concurrently and may break if upstream changes.
    DOWNLOADPD (
        pd_params
    )

    PDMERGEIN (
        DOWNLOADPD.out.csv,
        ch_samples,
        pd_params
    )

    RESISTOGRID (
        PDMERGEIN.out.csv,
        pd_params
    )

    PATHOFETCH (
        RESISTOGRID.out.tsv
    )

    emit:
    pd_csv             = DOWNLOADPD.out.csv               // path: pathogen_isolates.csv
    input_merged_csv   = PDMERGEIN.out.csv                // path: merged_input.csv
    resistogrid_matrix = RESISTOGRID.out.tsv              // path: resistogrid_matrix.tsv
    pathofetch_manifest = PATHOFETCH.out.manifest         // path: pathofetch_recent/recent_clusters_manifest.tsv
    snp_matrices       = PATHOFETCH.out.snp_matrices      // path: pathofetch_recent/matrices/*.snp_distance_matrix.csv
    newick_trees       = PATHOFETCH.out.newick_trees      // path: pathofetch_recent/trees/*.newick_tree.newick
    versions           = DOWNLOADPD.out.versions_python
        .mix(PDMERGEIN.out.versions_python)
        .mix(RESISTOGRID.out.versions_resistogrid)
        .mix(PATHOFETCH.out.versions_pathofetch)
}