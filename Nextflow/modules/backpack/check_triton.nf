process CHECK_TRITON {
    tag "check_triton"
    publishDir "${params.outdir}/check_triton"
    
    input:
    tuple path(triton_nce), path(triton_csv), path(deisotoped_msp)
    
    output:
    path "*.png"
    path "*.csv"
    path "*.txt"
    
    script:
    """
    python3 ${projectDir}/modules/backpack/check_triton.py \\
        --triton_nce ${triton_nce} \\
        --triton_csv ${triton_csv} \\
        --deisotoped_msp ${deisotoped_msp} \\
        --output_prefix triton_check
    """
}