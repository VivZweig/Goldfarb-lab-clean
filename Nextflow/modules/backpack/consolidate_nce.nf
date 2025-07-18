process CONSOLIDATE_NCES {
    tag "consolidate_nce"
    publishDir "${params.outdir}/consolidated", mode: 'copy'

    input:
    path(nce_files)

    output:
    path("NCE_align.tsv"), emit: consolidated_nce

    script:
    """
    # Create a simple directory structure
    mkdir -p nce_input
    
    # Copy all NCE files to input directory
    cp *.NCE nce_input/ 2>/dev/null || true
    
    # Run the consolidation script directly on the collected files
    python3 ${projectDir}/modules/backpack/consolidate_nce.py nce_input/ NCE_align.tsv
    """
}