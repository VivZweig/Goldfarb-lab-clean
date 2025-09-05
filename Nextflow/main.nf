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
include { QUAD } from './modules/backpack/quad.nf'
include { RE_ANNOTATE } from './modules/backpack/re_annotate.nf'

include { DEISOTOPE } from './modules/backpack/deisotope.nf'

include { RUN_TRITON } from './modules/backpack/call_model.nf'
include { PARSE_TRITON } from './modules/backpack/parse_triton.nf'
include { TRITON_ALIGN } from './modules/backpack/triton_align.nf'
include { CHECK_TRITON } from './modules/backpack/check_triton.nf'

include { REISOTOPE } from './modules/backpack/reisotope.nf'

include { UPDATE_NCE } from  './modules/backpack/update_nce.nf'

include { TRAIN_TEST_VAL_LIST } from './modules/backpack/train_test_val_list.nf'
include { SPLIT_INDIV } from './modules/backpack/split_indiv.nf'
include { MERGE_XV } from './modules/backpack/merge_xv.nf'
include { CREATE_AIDATA } from './modules/backpack/create_aidata.nf'
include { SUBMIT_TRAINING } from './modules/backpack/submit_training.nf'

// Define default parameters
//params.input = "/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/PXD000138_phosphorylation_raw/*.raw"
//input = "/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/MSFraggerFTPData/02330a_BA4_4087_1_PTM_TrainKit_Ymod_Phospho*HCD_R1.raw"
params.input = "/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/21_ptms_raw_subset/*"
params.outdir = "mixed_mods"

workflow {
    // Probably just add the abbreviated modification to the name of the raw file (for files named 1.raw, etc)
    // run rename_for_msfragger.sh before this pipeline 

    // Create input channel from raw files
    raw_files = Channel.fromPath(params.input)

    
    // Step 1: Convert RAW to mzML
    mzml_files = RAW_TO_MZML(raw_files)

    
    // Step 2: Run MSFragger on mzML files
    msfragger_results = RUN_MSFRAGGER(mzml_files)

    
    // Step 3: Parse MSFragger results
    parsed_results = PARSE_MSFRAGGER(msfragger_results)

    // check for decoys 

     
    // Step 4: Process the parsed results
    processed_results = PROCESS_MSFRAGGER(parsed_results)
    
    // Step 5: Run chronologer on processed results 
    chronologer_results = CHRONOLOGER(processed_results)

    // Step 6: Filter results 
    filtered_results = FILTER_MSFRAGGER_CHRONOLOGER(chronologer_results)

    annotated = ANNOTATE(filtered_results)

    annotated_quad = QUAD(annotated)

    re_annotated = RE_ANNOTATE(annotated_quad)

    /* 
    deisotoped_msp = DEISOTOPE(re_annotated)  

    // Process each sample with its own Triton server
    triton_results = RUN_TRITON(deisotoped_msp)

    parsed_triton = PARSE_TRITON(triton_results)

    triton_aligned = TRITON_ALIGN(parsed_triton) 

    checked_triton = CHECK_TRITON(triton_aligned) // checked print statements for logging up to here

    reisotoped = REISOTOPE(deisotoped_msp) // check where the hell these are supposed to get used (was this step even supposed to be incorporated)

    updated_NCE = UPDATE_NCE(triton_aligned) 

    split_msp_list = TRAIN_TEST_VAL_LIST(updated_NCE)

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