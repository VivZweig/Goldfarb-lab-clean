process PARSE_MSFRAGGER {
    tag "parse_msfragger"
    label "parse_msfragger"

    container 'fcyucn/fragpipe:22.0'
    publishDir "${params.outdir}/parsed_data/", mode: 'symlink'

    input:
    tuple path(raw_file), path(msfragger_dir)

    output: 
    tuple path(raw_file), path("*.parsed.tsv"), optional: true

    script:
    """
    echo "Processing MSFragger directory: ${msfragger_dir}"
    
    # Look for psm.tsv file
    PSM_FILE="psm.tsv"

    if [ ! -f "\$PSM_FILE" ]; then
        echo "WARNING: psm.tsv not found in current directory"
        echo "This likely means MSFragger failed for this sample"
        echo "Current directory contents:"
        ls -la
        
        # Check if there are any error logs
        if [ -f "fragpipe.log" ]; then
            echo "Checking FragPipe log for errors:"
            tail -20 fragpipe.log
        fi
        
        echo "Skipping this sample and continuing with others..."
        exit 0  # Exit gracefully rather than failing
    fi

    # Check if psm.tsv is empty
    if [ ! -s "\$PSM_FILE" ]; then
        echo "WARNING: psm.tsv exists but is empty"
        echo "Skipping this sample..."
        exit 0
    fi

    echo "Found valid PSM file: \$PSM_FILE"

    # Get the actual directory name using basename of the parent directory
    # Since we're inside the directory, get the basename of current working directory
    SAMPLE_NAME=\$(basename "\$(pwd)")
    OUTPUT_FILE="\$SAMPLE_NAME.parsed.tsv"

    echo "Processing \$PSM_FILE -> \$OUTPUT_FILE"

    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/parse_msfragger.py --input-file "\$PSM_FILE" --output-file "\$OUTPUT_FILE"

    # Check if parsing was successful and produced output
    if [ -f "\$OUTPUT_FILE" ] && [ -s "\$OUTPUT_FILE" ]; then
        echo "Parsing completed successfully"
    else
        echo "WARNING: Parsing completed but no valid output was produced"
        echo "This sample will be skipped in downstream processing"
        # Don't exit with error - let the workflow continue with other samples
    fi

    """
} 