process ANNOTATE {
    tag "annotate"
    label "annotate"

    publishDir "${params.outdir}/annotate/", mode: 'copy'

    input: 
    tuple path(raw_file), path(filtered_results)

    output: 
    tuple path(raw_file), path(filtered_results), path("*.msp")

    script: 
    """
    python3 ${projectDir}/modules/backpack/annotate.py \\
        ${filtered_results} \\
        ${raw_file} \\
        \$PWD \\
        --ppm_tol ${params.ppm_tol ?: 20} \\
        --analyzer ${params.analyzer ?: "FTMS"} \\
        --reaction ${params.reaction ?: "hcd"} \\
        --polarity ${params.polarity ?: "+"} \\
        --min_z ${params.min_z ?: 1} \\
        --max_z ${params.max_z ?: 8} \\
        --min_purity ${params.min_purity ?: 0.95} \\
        --min_iso_cs ${params.min_iso_cs ?: 0.99} \\
        --min_iso_target_int ${params.min_iso_target_int ?: 0.8}
    """
}