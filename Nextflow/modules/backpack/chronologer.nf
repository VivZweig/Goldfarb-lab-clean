process CHRONOLOGER {    
    tag "chronologer"
    label 'chronologer'

    container 'dennisgoldfarb/chronologer:latest'
    publishDir "${params.outdir}/chronologer/", mode: 'symlink'

    input: 
    tuple path(raw_file), path(processed_file)

    output: 
    tuple path(raw_file), path("*.chronologer_combined.*")

    script: 
    """
    # Convert the processed file to TSV if it's not already
    if [[ "${processed_file}" == *.csv ]]; then
        python3 -c "import pandas as pd; df = pd.read_csv('${processed_file}'); df.to_csv('processed_input.tsv', sep='\\t', index=False)"
        PROCESSED_INPUT="processed_input.tsv"
    else
        PROCESSED_INPUT="${processed_file}"
    fi
    
    # Check if input file exists and has content
    if [ ! -f "\$PROCESSED_INPUT" ]; then
        echo "ERROR: Input file \$PROCESSED_INPUT not found"
        exit 1
    fi
    
    if [ ! -s "\$PROCESSED_INPUT" ]; then
        echo "WARNING: Input file \$PROCESSED_INPUT is empty"
        touch "${processed_file}.chronologer_results.tsv"
        exit 0
    fi
    
    # Extract PeptideModSeq column and create new TSV file for chronologer
    HEADER=\$(head -n1 "\$PROCESSED_INPUT")
    COL_NUM=\$(echo "\$HEADER" | tr '\\t' '\\n' | grep -n "PeptideModSeq" | cut -d: -f1)
    
    if [ -z "\$COL_NUM" ]; then
        echo "ERROR: PeptideModSeq column not found in input file"
        exit 1
    fi
    
    # Create new TSV file with PeptideModSeq column
    CHRONOLOGER_INPUT="chronologer_input.tsv"
    cut -f\$COL_NUM "\$PROCESSED_INPUT" > "\$CHRONOLOGER_INPUT"
    
    # Set paths
    SRC_PATH="/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Backpack"
    MODEL_PATH="\${SRC_PATH}/docker/chronologer/Chronologer_20220601193755.pt"
    OUTPUT_FILE="${processed_file}.chronologer_results.tsv"
    
    # Check if model file exists
    if [ ! -f "\$MODEL_PATH" ]; then
        echo "ERROR: Chronologer model not found at \$MODEL_PATH"
        exit 1
    fi
    
    # Run chronologer prediction using the extracted PeptideModSeq column
    chronologer_predict --chronologer_model "\$MODEL_PATH" "\$CHRONOLOGER_INPUT" "\$OUTPUT_FILE"
    
    # Check if output was created
    if [ -f "\$OUTPUT_FILE" ] && [ -s "\$OUTPUT_FILE" ]; then
        # Combine chronologer output with original processed input
        COMBINED_OUTPUT="${processed_file}.chronologer_combined.tsv"
        
        # Create temporary files for joining
        TEMP_ORIGINAL="temp_original.tsv"
        TEMP_CHRONOLOGER="temp_chronologer.tsv"
        
        # Add line numbers to both files to maintain order and handle duplicates
        awk 'BEGIN{FS=OFS="\\t"} NR==1{print "LineNum", \$0} NR>1{print NR-1, \$0}' "\$PROCESSED_INPUT" > "\$TEMP_ORIGINAL"
        awk 'BEGIN{FS=OFS="\\t"} NR==1{print "LineNum", \$0} NR>1{print NR-1, \$0}' "\$OUTPUT_FILE" > "\$TEMP_CHRONOLOGER"
        
        # Sort both files by line number to ensure proper joining
        sort -k1,1n "\$TEMP_ORIGINAL" > "\$TEMP_ORIGINAL.sorted"
        sort -k1,1n "\$TEMP_CHRONOLOGER" > "\$TEMP_CHRONOLOGER.sorted"
        
        # Join the files on line number and remove duplicate PeptideModSeq column
        join -t\$'\\t' -1 1 -2 1 "\$TEMP_ORIGINAL.sorted" "\$TEMP_CHRONOLOGER.sorted" | \\
        cut -f2- | \\
        awk 'BEGIN{FS=OFS="\\t"} 
        NR==1{
            for(i=1; i<=NF; i++) {
                if(\$i == "PeptideModSeq" && i > 1) {
                    dup_col = i
                    break
                }
            }
            for(i=1; i<=NF; i++) {
                if(i != dup_col) {
                    if(printed_cols > 0) printf "\\t"
                    printf \$i
                    printed_cols++
                }
            }
            printf "\\n"
        }
        NR>1{
            printed_cols = 0
            for(i=1; i<=NF; i++) {
                if(i != dup_col) {
                    if(printed_cols > 0) printf "\\t"
                    printf \$i
                    printed_cols++
                }
            }
            printf "\\n"
        }' > "\$COMBINED_OUTPUT"
        
        # Clean up temporary files
        rm -f "\$TEMP_ORIGINAL" "\$TEMP_CHRONOLOGER" "\$TEMP_ORIGINAL.sorted" "\$TEMP_CHRONOLOGER.sorted"
        
        if [ ! -f "\$COMBINED_OUTPUT" ] || [ ! -s "\$COMBINED_OUTPUT" ]; then
            echo "WARNING: Failed to create combined output"
        fi
        
    else
        echo "WARNING: Chronologer did not produce expected output"
        exit 1
    fi

    """
}
