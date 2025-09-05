process RE_ANNOTATE {
    tag "re_annotate"
    label "re_annotate"
    publishDir "${params.outdir}/re_annotate/", mode: 'copy'

    input: 
    tuple path(raw_file), path(csv_file), path(converted_msp), path(quad_models)

    output: 
    tuple path(raw_file), path(converted_msp), path("*.msp"), emit: all, optional: true

    script: 
    def base_name = raw_file.baseName
    """
    # Check if quad models contain actual calibration data
    quad_lines=\$(wc -l < "${quad_models}")
    if [ "\$quad_lines" -gt 1 ]; then
        echo "Re-annotating ${base_name} with quad calibration..."
        
        # Re-annotate with quad calibration
        python3 ${projectDir}/modules/backpack/annotate.py "${csv_file}" "${raw_file}" \$PWD \\
            --ppm_tol ${params.ppm_tol ?: 20} --analyzer ${params.analyzer ?: "FTMS"} \\
            --reaction ${params.reaction ?: "hcd"} --polarity ${params.polarity ?: "+"} \\
            --min_z ${params.min_z ?: 1} --max_z ${params.max_z ?: 8} \\
            --min_purity ${params.min_purity ?: 0.95} --min_iso_cs ${params.min_iso_cs ?: 0.99} \\
            --min_iso_target_int ${params.min_iso_target_int ?: 0.8} --quad "${quad_models}"
        
        echo "Quad-calibrated re-annotation complete for ${base_name}"
    else
        echo "No valid quad calibration data found, no re-annotation needed for ${base_name}"
        echo "Initial annotation will be used from previous step"
        # Don't create any new MSP file - only the initial_msp will be in the output
    fi
    
    echo "Re-annotation complete for ${base_name}"
    """
}