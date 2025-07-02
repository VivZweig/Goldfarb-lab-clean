#!/usr/bin/env nextflow 

nextflow.enable.dsl = 2

// Import processes from separate module files
include { RAW_TO_MZML } from './modules/msfragger/raw_to_mzml.nf'
include { RUN_MSFRAGGER } from './modules/msfragger/msfragger.nf'
include { PARSE_MSFRAGGER } from './modules/msfragger/parse_msfragger.nf'
include { PROCESS_MSFRAGGER } from './modules/msfragger/process_msfragger.nf'
include { CHRONOLOGER } from './modules/backpack/chronologer.nf'
include { FILTER } from './modules/backpack/filter.nf'
include { ANNOTATE } from './modules/backpack/annotate.nf'

// Define default parameters
params.input = "/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/PXD000138_phosphorylation_raw/*.raw"
params.outdir = "phospho"

workflow {
    // Create input channel from raw files
    raw_files = Channel.fromPath(params.input)

    // Step 1: Convert RAW to mzML
    mzml_files = RAW_TO_MZML(raw_files)
    
    // Step 2: Run MSFragger on mzML files
    msfragger_results = RUN_MSFRAGGER(mzml_files)
    
    // Step 3: Parse MSFragger results
    parsed_results = PARSE_MSFRAGGER(msfragger_results)
    
    // Step 4: Process the parsed results
    processed_results = PROCESS_MSFRAGGER(parsed_results)

    // Step 5: Run chronologer on processed results 
    chronologer_results = CHRONOLOGER(processed_results)

    // Step 6: Filter results 
    filtered_results = FILTER(chronologer_results)

    annotate_results = ANNOTATE(filtered_results)
}

workflow.onComplete {
    log.info """
    =======================================================
    Pipeline completed!
    =======================================================
    Status    : ${workflow.success ? 'SUCCESS' : 'FAILED'}
    Duration  : ${workflow.duration}
    Output dir: ${params.outdir ?: 'results'}
    
    ${!workflow.success ? 
        "⚠ Some processes failed - check work directories for details:\n    ${workflow.workDir}" : 
        "✓ All processes completed successfully"}
    =======================================================
    """
}