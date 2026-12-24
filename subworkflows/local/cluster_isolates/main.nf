include { SAMTOOLS_SORT      } from '../../../modules/nf-core/samtools/sort/main'
include { SAMTOOLS_INDEX     } from '../../../modules/nf-core/samtools/index/main'

// TODO : this workflow uses the local fasta.gz files and creates trees that are more concentrated
// TODO : there is a caveat that some local fasta.gz files haven't been assigned a cluster in pd
// TODO : so we must look at the fasta.gz files and compare these to recent clusters to see if they
// TODO : should be included

// TODO : phase 1: takes "recent" clusters
// TODO : phase 1: takes isolates not in pd and compares them to the "recent" clusters with .. ska? skani?
// TODO : phase 2: runs ska2
// TODO : phase 2: runs iqtree
// TODO : phase 2: runs snp dists
// TODO : phase 3: runs seqkit stats on in put fasta files
// TODO : phase 5 (phase 4 is in prior subworkflow): runs heatcluster
// TODO : phase 6: runs amrfinder on isolates not in pd

workflow CLUSTER_ISOLATES {

    take:
    // TODO nf-core: edit input (take) channels
    ch_bam // channel: [ val(meta), [ bam ] ]

    main:
    // TODO nf-core: substitute modules here for the modules of your subworkflow

    SAMTOOLS_SORT ( ch_bam )

    SAMTOOLS_INDEX ( SAMTOOLS_SORT.out.bam )

    emit:
    // TODO nf-core: edit emitted channels
    bam      = SAMTOOLS_SORT.out.bam           // channel: [ val(meta), [ bam ] ]
    bai      = SAMTOOLS_INDEX.out.bai          // channel: [ val(meta), [ bai ] ]
    csi      = SAMTOOLS_INDEX.out.csi          // channel: [ val(meta), [ csi ] ]
}
