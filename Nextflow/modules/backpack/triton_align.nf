process TRITON_ALIGN {
    tag 'triton_align'
    publishDir "${params.outdir}/triton_align", mode: 'copy'
    
    input:
    tuple path(triton_parsed), path(knots), path(deisotoped_msp)
    
    output:
    tuple path("${task.index}*.NCE"), path("${task.index}*debug.csv"), path(deisotoped_msp), emit: alignment_results
    
    script:
    def base_name = triton_parsed.baseName.replaceAll('_parsed', '')
    """
    echo "=== Running triton_align.py ==="
    # Run NCE alignment
    python3 ${projectDir}/modules/backpack/triton_align.py \\
        ${deisotoped_msp} \\
        ${triton_parsed} \\
        --knots_file ${knots} \\
        --output_prefix ${base_name}
    echo "=== triton_align.py finished ==="
    
    # Rename output files to include task index
    mv ${base_name}.NCE ${task.index}_${base_name}.NCE
    mv ${base_name}_debug.csv ${task.index}_${base_name}_debug.csv
    
    echo "NCE alignment completed successfully"
    """
}