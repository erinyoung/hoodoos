#!/usr/bin/env nextflow

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    erinyoung/hoodoos
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/erinyoung/hoodoos
----------------------------------------------------------------------------------------
*/

include { HOODOOS } from './workflows/hoodoos'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_hoodoos_pipeline'
include { PIPELINE_COMPLETION } from './subworkflows/local/utils_nfcore_hoodoos_pipeline'

workflow {

    main:

    def config = [
        pd_params: [
            bioproject: params.bioproject,
            min_date: params.min_date,
            max_date: params.max_date,
            recent_months: params.recent_months,
            filter_organisms: params.filter_organisms,
            filter_amr: params.filter_amr,
            outdir: params.outdir
        ],
        cluster_params: [
            max_size: params.max_size,
            min_size: params.min_size,
            biosample_column: params.biosample_column,
            name_column: params.name_column,
            date_column: params.date_column,
            outdir: params.outdir
        ]
    ]

    //
    // SUBWORKFLOW: Run initialization tasks
    //
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.fasta_dir,
        params.help,
        params.help_full,
        params.show_hidden
    )

    //
    // WORKFLOW: Run main analysis pipeline
    //
    HOODOOS(
        PIPELINE_INITIALISATION.out.input_samplesheet,
        PIPELINE_INITIALISATION.out.fasta_directory,
        params.outdir,
        config.pd_params,
        config.cluster_params
    )

    //
    // SUBWORKFLOW: Run completion tasks
    //
    PIPELINE_COMPLETION(
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs
    )
}
