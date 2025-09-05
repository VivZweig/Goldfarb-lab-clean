process PROCESS_NCE {
    tag "consolidate_nce"
    publishDir "${params.outdir}/consolidated", mode: 'copy'

    input:
    tuple path(NCE_path), path(debugging_csv), path(deisotoped_msp)

    output:
    tuple path(deisotoped_msp), path("NCE_align.tsv")

    script:
    """
    # Run the consolidation script directly on the collected files
    python3 ${projectDir}/modules/backpack/consolidate_nce.py . NCE_align.tsv
    """
}