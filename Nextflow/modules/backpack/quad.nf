process QUAD {
    tag "quad"
    publishDir "${params.outdir}/quad/", mode: 'symlink'
    
    input:
    tuple path(raw_file), path(filtered_csv), path(msp_file)
    
    output:
    tuple path(raw_file), path(filtered_csv), path(msp_file), path("quad_models.tsv"), optional: true
    
    script:
    def base_name = raw_file.baseName
    """
    if [ -f "${base_name}.msp" ]; then
        echo "=== QUAD PROCESSING: ${base_name} ==="
        
        # Step 1: Convert MSP file modifications to OpenMS-compatible format
        echo "Converting MSP file modifications..."
        python3 ${projectDir}/modules/backpack/convert_msp_modifications.py \\
            "${base_name}.msp" \\
            "${base_name}_converted.msp"
        
        if [ ! -f "${base_name}_converted.msp" ]; then
            echo "ERROR: MSP conversion failed for ${base_name}"
            exit 1
        fi
        
        # Step 2: Run quad fitting with early termination detection
        echo "Running quad fitting with early termination detection..."
        python3 ${projectDir}/modules/backpack/quad_fit.py \\
            "${base_name}_converted.msp" \\
            "${raw_file}" \\
            "\$PWD" \\
            --max-zero-intensity-ratio 0.7 \\
            --min-scans-check 100
        
        QUAD_EXIT_CODE=\$?
        
        # Step 3: Handle different exit scenarios
        case \$QUAD_EXIT_CODE in
            0)
                echo "SUCCESS: Quad fitting completed for ${base_name}"
                
                # Check for quad output and generate models
                if [ -f "${base_name}_converted.msp.quad" ]; then
                    QUAD_LINES=\$(wc -l < "${base_name}_converted.msp.quad")
                    echo "Generated \$QUAD_LINES quad data points"
                    
                    if [ \$QUAD_LINES -gt 10 ]; then
                        echo "Generating calibration models..."
                        python3 ${projectDir}/modules/backpack/merge_quad.py \\
                            "${base_name}_converted.msp.quad" \\
                            ./
                        
                        if [ -f "quad_models.tsv" ]; then
                            echo "SUCCESS: Quad models generated successfully"
                            echo "File ${base_name} will continue in pipeline"
                        else
                            echo "EXCLUDED: Failed to generate quad_models.tsv for ${base_name}"
                            echo "File ${base_name} will be excluded from pipeline"
                            # Don't create quad_models.tsv - this will exclude it from output
                        fi
                    else
                        echo "EXCLUDED: Insufficient data points (\$QUAD_LINES) for ${base_name}"
                        echo "File ${base_name} will be excluded from pipeline"
                        # Don't create quad_models.tsv - this will exclude it from output
                    fi
                    
                    # Clean up intermediate files
                    rm -f "${base_name}_converted.msp.quad"
                else
                    echo "EXCLUDED: No quad output file generated for ${base_name}"
                    
                    if [ -f "${base_name}_converted.msp.insufficient_data" ]; then
                        echo "Reason: Insufficient successful scans"
                    else
                        echo "Reason: Unknown processing issue"
                    fi
                    echo "File ${base_name} will be excluded from pipeline"
                    # Don't create quad_models.tsv - this will exclude it from output
                fi
                ;;
                
            2)
                echo "EXCLUDED: ${base_name} terminated due to excessive zero center isotope intensity"
                
                if [ -f "${base_name}_converted.msp.terminated" ]; then
                    echo "Termination details:"
                    cat "${base_name}_converted.msp.terminated"
                fi
                
                echo "File ${base_name} will be excluded from pipeline"
                # Don't create quad_models.tsv - this will exclude it from output
                ;;
                
            1)
                echo "FAILED: General error processing ${base_name}"
                exit 1
                ;;
                
            *)
                echo "ERROR: Unexpected exit code \$QUAD_EXIT_CODE for ${base_name}"
                exit 1
                ;;
        esac
        
        echo "=== QUAD PROCESSING COMPLETE: ${base_name} ==="
        
    else
        echo "ERROR: MSP file ${base_name}.msp not found"
        exit 1
    fi
    """
}