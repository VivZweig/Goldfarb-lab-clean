#!/usr/bin/env nextflow 

nextflow.enable.dsl = 2

// Import processes from separate module files
include { RAW_TO_MZML } from './modules/msfragger/raw_to_mzml.nf'
include { RUN_MSFRAGGER } from './modules/msfragger/msfragger.nf'
include { PARSE_MSFRAGGER } from './modules/msfragger/parse_msfragger.nf'
include { PROCESS_MSFRAGGER } from './modules/msfragger/process_msfragger.nf'

// Define default parameters

// Path to raw files
params.input = "/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/PXD000138_phosphorylation_raw/*.raw"
// Output directory
params.outdir = "phospho"

workflow {
    // Create input channel and convert to tuples with sample IDs
    input_files = Channel.fromPath(params.input)
        .map { file -> [file.baseName, file] }
    
    // Debug: View the initial tuples
    input_files.view { sample_id, raw_file -> "Starting with: ID=${sample_id}, Raw=${raw_file}" }

    // Process chain with tuples:
    // Step 1: [sample_id, raw_file] -> [sample_id, mzml_file, raw_file]
    converted_files = RAW_TO_MZML(input_files)
    converted_files.view { sample_id, mzml, raw -> "After conversion: ID=${sample_id}, mzML=${mzml}, Raw=${raw}" }
    
    // Step 2: [sample_id, mzml_file, raw_file] -> [sample_id, msfragger_results, raw_file]
    msfragger_results = RUN_MSFRAGGER(converted_files)
    msfragger_results.view { sample_id, results, raw -> "After MSFragger: ID=${sample_id}, Results=${results}, Raw=${raw}" }
    
    // Step 3: [sample_id, msfragger_results, raw_file] -> [sample_id, parsed_file, raw_file]
    parsed_results = PARSE_MSFRAGGER(msfragger_results)
    parsed_results.view { sample_id, parsed, raw -> "After parsing: ID=${sample_id}, Parsed=${parsed}, Raw=${raw}" }
    
    // Step 4: [sample_id, parsed_file, raw_file] -> [sample_id, filtered_file, raw_file]
    filtered_results = PROCESS_MSFRAGGER(parsed_results)
    filtered_results.view { sample_id, filtered, raw -> "Final result: ID=${sample_id}, Filtered=${filtered}, Raw=${raw}" }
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
        
    Raw files have been passed through all processes and are 
    available in the final output tuples for future use.
    =======================================================
    """
}