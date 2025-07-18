process FILTER_MSFRAGGER_CHRONOLOGER {
    tag 'filter'
    label 'filter'

    publishDir "${params.outdir}/filter/", mode: 'symlink'

    input: 
    tuple path(raw_file), path(chronologer_results)

    output: 
    tuple path(raw_file), path("*.csv")

    script: 
    """
    python3 ${projectDir}/modules/backpack/filter_msfragger_chronologer.py \\
        ${chronologer_results} \\
        ${raw_file} \\
        ${chronologer_results.baseName}_filtered.csv \\
        --hyperscore ${params.hyperscore ?: 30} \\
        --min_purity ${params.min_purity ?: 0.95} \\
        --probability_threshold ${params.probability_threshold ?: 0.8} \\
        --filterRT ${params.filterRT ?: 1}
    """   
}