include { PATHOFETCH      } from '../../../modules/local/pathofetch'
include { DOWNLOADPD } from '../../../modules/local/downloadpd'
include { PDMERGEIN } from '../../../modules/local/pdmergein'
include { RESISTOGRID } from '../../../modules/local/resistogrid'


// TODO : heatcluster
// TODO : identify a node that isolates share (cluster X node X) for tabular format

workflow PREPARE_PD_METADATA {

    take:
    ch_samples // channel: samplesheet read in from --input
    pd_params  // map: params for prepare_pd_metadata

    main:

    // This uses python requests to download the bioproject metadata
    // This is not a supported effort from Pathogen Detection, so it is 
    // not run concurrently and will break if they change anything.
    DOWNLOADPD(
        pd_params
    )

    // This combines the downloaded bioproject metadata with the 
    // input samplesheet to create a single csv file
    PDMERGEIN(
        DOWNLOADPD.out.csv,
        ch_samples,
        pd_params
    )

    // This splits the AMR column into a resistogrid matrix
    RESISTOGRID(
        PDMERGEIN.out.csv,
        pd_params
    )

    PATHOFETCH(
        RESISTOGRID.out.tsv,
    )

    emit:
    pd_csv           = DOWNLOADPD.out.csv      // path: pathogen_isolates.csv
    input_merged_csv = PDMERGEIN.out.csv       // path: merged_input.csv
    resistogrid_matrix = RESISTOGRID.out.tsv   // path: resistogrid_matrix.tsv
    //pathofetch_dir   = PATHOFETCH.out.dir      // or PATHOFETCH.out.recent_dir (matches results/pathofetch/pathofetch_recent)

}
