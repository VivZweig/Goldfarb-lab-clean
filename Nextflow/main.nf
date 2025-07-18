#!/usr/bin/env nextflow 

nextflow.enable.dsl = 2

// Import processes from separate module files
include { RAW_TO_MZML } from './modules/msfragger/raw_to_mzml.nf'
include { RUN_MSFRAGGER } from './modules/msfragger/msfragger.nf'
include { PARSE_MSFRAGGER } from './modules/msfragger/parse_msfragger.nf'
include { PROCESS_MSFRAGGER } from './modules/msfragger/process_msfragger.nf'
include { CHRONOLOGER } from './modules/backpack/chronologer.nf'
include { FILTER_MSFRAGGER_CHRONOLOGER } from './modules/backpack/filter_msfragger_chronologer.nf'
include { ANNOTATE } from './modules/backpack/annotate.nf'
include { FILTER_BY_DICT } from './modules/backpack/filter_by_dict.nf'
include { QUAD_FIT } from './modules/backpack/quad_fit.nf'
include { DEISOTOPE } from './modules/backpack/deisotope.nf'

include { RUN_TRITON } from './modules/backpack/call_model.nf'
include { PARSE_TRITON } from './modules/backpack/parse_triton.nf'
include { TRITON_ALIGN } from './modules/backpack/triton_align.nf'
include { CHECK_TRITON } from './modules/backpack/check_triton.nf'


include { NCE_ALIGN } from './modules/backpack/NCE_align.nf'
include { REISOTOPE } from './modules/backpack/reisotope.nf'
include { MERGE_QUAD } from './modules/backpack/merge_quad.nf'
include { CONSOLIDATE_NCES } from './modules/backpack/consolidate_nce.nf'
include { UPDATE_NCE } from  './modules/backpack/update_nce.nf'
include { TRAIN_TEST_VAL_LIST } from './modules/backpack/train_test_val_list.nf'
include { SPLIT_INDIV } from './modules/backpack/split_indiv.nf'
include { MERGE_XV } from './modules/backpack/merge_xv.nf'
include { CREATE_AIDATA } from './modules/backpack/create_aidata.nf'
include { SUBMIT_TRAINING } from './modules/backpack/submit_training.nf'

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
    
    /*
    // Step 3: Parse MSFragger results
    parsed_results = PARSE_MSFRAGGER(msfragger_results)
    
    // Step 4: Process the parsed results
    processed_results = PROCESS_MSFRAGGER(parsed_results)

    
    // Step 5: Run chronologer on processed results 
    chronologer_results = CHRONOLOGER(processed_results)

    // Step 6: Filter results 
    filtered_results = FILTER_MSFRAGGER_CHRONOLOGER(chronologer_results)

    
    annotate_results = ANNOTATE(filtered_results)

    
    filter_by_dict = FILTER_BY_DICT(annotate_results)

    // Both processes work on the same filtered MSP input but produce different outputs
    quad_fit = QUAD_FIT(filter_by_dict)           // Produces instrument QC data (.quad files)

    deisotoped_msp = DEISOTOPE(filter_by_dict)     // Produces cleaned spectra (.deisotoped files)
    
    // Process each sample with its own Triton server
    triton_results = RUN_TRITON(deisotoped_msp)

    parsed_triton = PARSE_TRITON(triton_results)

    triton_aligned = TRITON_ALIGN(parsed_triton)

    checked_triton = CHECK_TRITON(triton_aligned)
     
    // also in parallel? 
    // nce_align = NCE_ALIGN(deisotope_msp) // produces .msp.deisotoped.NCE
    reisotoped = REISOTOPE(deisotoped_msp)

    // Collect and merge quad files 
    // Filter to only get .quad files
    quad_only_files = quad_fit
        .flatten()  // In case multiple files per sample
        .filter { file -> file.name.endsWith('.quad') }  // Only keep .quad files
        .collect()
    merged_quad = MERGE_QUAD(quad_only_files)

    // finish the NCE align stuff here 

    nce_files_only = triton_aligned 
        .flatten()
        .filter { file -> file.name.endsWith('.NCE') }
        .collect()

    deisotoped_files = triton_aligned
        .flatten()
        .filter { file -> file.name.endsWith('.deisotoped') }


    // Consolidate only the NCE files
    consolidated_nce = CONSOLIDATE_NCES(nce_files_only)

    // Combine consolidated NCE result with each individual deisotoped file
    nce_with_deisotoped = consolidated_nce.combine(deisotoped_files)

    // Process each deisotoped file with the consolidated NCE alignment
    updated_nce = UPDATE_NCE(nce_with_deisotoped)

    split_msp_list = TRAIN_TEST_VAL_LIST(updated_nce)

    final_train_test_val = SPLIT_INDIV(split_msp_list)

    collect_lists = final_train_test_val 
        .flatten()
        .filter { file -> file.name.endsWith('.msp') }
        .collect()

    merged_xv = MERGE_XV(collect_lists)

    create_aidata = CREATE_AIDATA(merged_xv)

    trained = SUBMIT_TRAINING(create_aidata) 
    */ 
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