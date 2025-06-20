process RUN_MSFRAGGER {
    tag "run_msfragger"
    label 'msfragger'

    container 'fcyucn/fragpipe:22.0'
    publishDir "${params.outdir}/msfragger/${mzml_file.simpleName}", mode: 'symlink'

    errorStrategy 'finish'  // This will skip failed processes and continue

    input: 
    tuple val(sample_id), path(mzml_file), path(raw_file)

    output: 
    tuple val(sample_id), path("**"), path(raw_file), emit: msfragger_results

    script: 
    // Get search type from params, default to filename-based detection if not specified
    def workflow_file = params.workflow_file ?: "auto"
    def search_type = params.msfragger_search_type ?: "auto"
    def database_path = params.database_path ?: "auto" 
    
    """ 
    export LC_ALL=C.utf8
    export LANG=C.utf8

    echo "Processing sample: ${sample_id}"
    echo "mzML file: ${mzml_file}"
    echo "Original raw file: ${raw_file}"

    # Find FragPipe
    FRAGPIPE_CMD="/fragpipe_bin/fragPipe-22.0/fragpipe/bin/fragpipe"

    echo "Testing DIA-NN binary..."
    /fragpipe_bin/fragPipe-22.0/fragpipe/tools/diann/1.8.2_beta_8/linux/diann-1.8.1.8 

    # Set required paths with CORRECT DIA-NN path
    diann_file="/fragpipe_bin/fragPipe-22.0/fragpipe/tools/diann/1.8.2_beta_8/linux/diann-1.8.1.8"
    tools_path="/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/dependencies"
    temp_manifest="manifest.txt"

    # Get the full path of the mzML file by resolving the symlink
    FULL_PATH=\$(readlink -f ${mzml_file})
    echo "Full path resolved: \$FULL_PATH"

    # Create manifest with the resolved full path
    echo "\$FULL_PATH" > "\$temp_manifest"

    # Debug: Show manifest content
    echo "Manifest contents:"
    cat "\$temp_manifest"

    # Verify file exists at the path in manifest
    echo "Verifying file exists:"
    ls -la "\$FULL_PATH"

    # Copy workflow
    cp  ${workflow_file} temp_workflow.workflow

    # Edit workflow with Python script - pass search_type parameter
    echo "Running Python filter script with search_type: ${search_type} and database_path: ${database_path}..."
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/MSFragger/filter_by_PTM.py temp_workflow.workflow ${mzml_file} ${search_type} ${database_path}
    
    # Run FragPipe
    echo "Starting FragPipe..."
    \$FRAGPIPE_CMD --headless \\
                --workflow temp_workflow.workflow \\
                --manifest "\$temp_manifest" \\
                --workdir . \\
                --config-tools-folder "\$tools_path" \\
                --config-diann "\$diann_file" \\
                2>&1 | tee fragpipe.log
                
    echo "FragPipe exit code: \$?"
    """
}