process CHRONOLOGER {    
    tag "chronologer"
    label 'chronologer'

    container 'dennisgoldfarb/chronologer:latest'
    publishDir "${params.outdir}/chronologer/", mode: 'symlink'

    input: 
    tuple path(raw_file), path(processed_file)

    output: 
    tuple path(raw_file), path("*.chronologer_results.*")

    script: 
    """
    echo "Processing file: ${processed_file}"
    
    # Convert the processed file to TSV if it's not already
    if [[ "${processed_file}" == *.csv ]]; then
        echo "Converting CSV to TSV..."
        python3 -c "import pandas as pd; df = pd.read_csv('${processed_file}'); df.to_csv('processed_input.tsv', sep='\\t', index=False)"
        PROCESSED_INPUT="processed_input.tsv"
    else
        PROCESSED_INPUT="${processed_file}"
    fi
    
    echo "Using input file: \$PROCESSED_INPUT"
    
    # Check if input file exists and has content
    if [ ! -f "\$PROCESSED_INPUT" ]; then
        echo "ERROR: Input file \$PROCESSED_INPUT not found"
        exit 1
    fi
    
    if [ ! -s "\$PROCESSED_INPUT" ]; then
        echo "WARNING: Input file \$PROCESSED_INPUT is empty"
        touch "${processed_file.simpleName}.chronologer_results.tsv"
        exit 0
    fi
    
    # Set paths
    SRC_PATH="/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Backpack"
    MODEL_PATH="\${SRC_PATH}/docker/chronologer/Chronologer_20220601193755.pt"
    OUTPUT_FILE="${processed_file.simpleName}.chronologer_results.tsv"
    
    echo "Model path: \$MODEL_PATH"
    echo "Output file: \$OUTPUT_FILE"
    
    # Check if model file exists
    if [ ! -f "\$MODEL_PATH" ]; then
        echo "ERROR: Chronologer model not found at \$MODEL_PATH"
        exit 1
    fi
    
    # Run chronologer prediction
    echo "Running Chronologer prediction..."
    chronologer_predict --chronologer_model "\$MODEL_PATH" "\$PROCESSED_INPUT" "\$OUTPUT_FILE"
    
    # Check if output was created
    if [ -f "\$OUTPUT_FILE" ] && [ -s "\$OUTPUT_FILE" ]; then
        echo "Chronologer completed successfully"
        echo "Output file: \$OUTPUT_FILE"
        echo "Output size: \$(wc -l < "\$OUTPUT_FILE") lines"
    else
        echo "WARNING: Chronologer did not produce expected output"
        exit 1
    fi
    """
}