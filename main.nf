#!/usr/bin/env nextflow

/*
========================================================================================
                        gongyh/nf-core-scgs
========================================================================================
    gongyh/nf-core-scgs Analysis Pipeline.
    #### Homepage / Documentation
    https://github.com/gongyh/nf-core-scgs
----------------------------------------------------------------------------------------
*/

nextflow.enable.dsl=2


/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    NAMED WORKFLOW FOR PIPELINE
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { SCGS              } from './workflows/scgs'
include { MINIMETA          } from './workflows/minimeta'
include { PREPARE_DATABASES } from './workflows/prepare_databases'

include { completionEmail   } from './subworkflows/nf-core/utils_nfcore_pipeline/main'
include { completionSummary } from './subworkflows/nf-core/utils_nfcore_pipeline/main'

include { helpMessage as helpMessageSCGS           } from './workflows/scgs'
include { helpMessage as helpMessageMinimeta       } from './workflows/minimeta'
include { helpMessage as helpMessagePrepareDB      } from './workflows/prepare_databases'

//
// WORKFLOW: Run SCGS analysis pipeline
//

workflow NFCORE_SCGS {
    main:
    SCGS ()

    emit:
    summary_params = SCGS.out.summary_params
    multiqc_report = SCGS.out.multiqc_report
    published = SCGS.out.published
}

//
// WORKFLOW: Run MINIMETA analysis pipeline
//

workflow NFCORE_MINIMETA {
    main:
    MINIMETA ()

    emit:
    summary_params = MINIMETA.out.summary_params
    multiqc_report = MINIMETA.out.multiqc_report
    published = MINIMETA.out.published
}

//
// WORKFLOW: Run database preparation pipeline
//

workflow NFCORE_PREPARE_DATABASES {
    main:
    PREPARE_DATABASES ()

    emit:
    published = PREPARE_DATABASES.out.published
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN WORKFLOW BASED ON PARAMETERS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {
    main:
    if (params.containsKey('bulk')) exit 1, '--bulk was removed. Use --mode bulk.'
    if (params.containsKey('split')) exit 1, '--split was removed. Use --mode mc.'
    if (params.containsKey('sc')) exit 1, 'Use --mode sc to select single-cell mode.'
    if (params.containsKey('mc')) exit 1, 'Use --mode mc to select multi-cell mode.'
    if (params.containsKey('mg')) exit 1, '--mg was removed. Use --mode bulk --bulk_ass_mode meta for bulk metaSPAdes assembly.'
    BooleanParams.validate(params)
    if (params.assemblies &&
        (params.mode != 'bulk' || BooleanParams.value(params, 'minimeta') || BooleanParams.value(params, 'prepare_databases'))) {
        exit 1, '--assemblies requires SCGS --mode bulk'
    }
    if (params.mode != null &&
        (BooleanParams.value(params, 'minimeta') || BooleanParams.value(params, 'prepare_databases'))) {
        exit 1, '--mode is available in the SCGS workflow'
    }
    if ((BooleanParams.value(params, 'sag_auto_decontam') || BooleanParams.value(params, 'fcs_gx')) &&
        (BooleanParams.value(params, 'minimeta') || BooleanParams.value(params, 'prepare_databases'))) {
        exit 1, '--sag_auto_decontam and --fcs_gx are available in SCGS assembly mode'
    }
    if (BooleanParams.value(params, 'mdmcleaner') &&
        (BooleanParams.value(params, 'minimeta') || BooleanParams.value(params, 'prepare_databases'))) {
        exit 1, '--mdmcleaner is available in SCGS prokaryotic SAG assembly mode'
    }
    ch_published = channel.empty()
    if (!BooleanParams.value(params, 'help')) {
        Provenance.start(workflow, params, log)
        workflow.onComplete = {
            Provenance.finish(workflow, params, log)
        }
    }

    if (BooleanParams.value(params, 'prepare_databases')) {
        // Show help message
        if (BooleanParams.value(params, 'help')){
            helpMessagePrepareDB()
            exit 0
        }
        NFCORE_PREPARE_DATABASES ()
        ch_published = NFCORE_PREPARE_DATABASES.out.published
        workflow.onComplete = {
            completionSummary()
        }
    } else if (BooleanParams.value(params, 'minimeta')) {
        // Show help message
        if (BooleanParams.value(params, 'help')){
            helpMessageMinimeta()
            exit 0
        }
        NFCORE_MINIMETA ()
        ch_published = NFCORE_MINIMETA.out.published
        workflow.onComplete = {
            if (params.email) {
                completionEmail(
                    NFCORE_MINIMETA.out.summary_params.getVal(),
                    params.email,
                    null,
                    false,
                    params.outdir,
                    log,
                    NFCORE_MINIMETA.out.multiqc_report.getVal()
                )
            }
            completionSummary()
        }
    } else {
        // Show help message
        if (BooleanParams.value(params, 'help')){
            helpMessageSCGS()
            exit 0
        }
        NFCORE_SCGS ()
        ch_published = NFCORE_SCGS.out.published
        workflow.onComplete = {
            if (params.email) {
                completionEmail(
                    NFCORE_SCGS.out.summary_params.getVal(),
                    params.email,
                    null,
                    false,
                    params.outdir,
                    log,
                    NFCORE_SCGS.out.multiqc_report.getVal()
                )
            }
            completionSummary()
        }
    }

    publish:
    pipeline_results = ch_published
}

output {
    pipeline_results {
        path { result -> "${result.destination}/" }
        index {
            path 'pipeline_info/published.json'
        }
    }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
