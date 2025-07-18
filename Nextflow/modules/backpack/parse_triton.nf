process PARSE_TRITON {
    tag 'parse_triton'

    publishDir "${params.outdir}/parsed_triton", mode: 'copy'

    input: 
    tuple path(triton_call), path(triton_response), path(triton_log), path(deisotoped_msp)

    output: 
    tuple path("*.csv"), path("*.json"), path(deisotoped_msp), optional: true

    script: 
    """
    # Parse all response JSON files in the current directory
    python3 ${projectDir}/modules/backpack/parse_triton.py \
        --input_dir . \
        --output_dir .
    """
} 