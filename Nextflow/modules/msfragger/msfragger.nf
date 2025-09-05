process RUN_MSFRAGGER {
    tag "run_msfragger"
    label 'msfragger'

    container 'fcyucn/fragpipe:22.0'
    publishDir "${params.outdir}/msfragger/${mzml_file.simpleName}", mode: 'symlink'

    input: 
    tuple path(raw_file), path(mzml_file)

    output: 
    tuple path(raw_file), path("**")

    script: 
    def workflow_file = params.workflow_file ?: "auto"
    def search_type = params.msfragger_search_type ?: "auto"
    def database_path = params.database_path ?: "auto" 
    def num_mods = params.num_mods ?: "auto"
    
    """ 
    export LC_ALL=C.utf8
    export LANG=C.utf8

    echo "Processing mzML file: ${mzml_file}"

    # Find FragPipe
    FRAGPIPE_CMD="/fragpipe_bin/fragPipe-22.0/fragpipe/bin/fragpipe"

    # Set required paths
    diann_file="/fragpipe_bin/fragPipe-22.0/fragpipe/tools/diann/1.8.2_beta_8/linux/diann-1.8.1.8"
    tools_path="/storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/dependencies"
    temp_manifest="manifest.txt"

    # Use the local staged file path (in current working directory)
    MZML_PATH="\$(pwd)/${mzml_file}"
    echo "Using mzML file: \$MZML_PATH"
    # Create manifest
    echo "\$MZML_PATH" > "\$temp_manifest"

    # Copy workflow
    cp ${workflow_file} temp_workflow.workflow

    # Edit workflow with Python script
    python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/MSFragger/filter_by_PTM.py temp_workflow.workflow ${mzml_file} ${num_mods} ${database_path} ${search_type}

    # Run FragPipe
    \$FRAGPIPE_CMD --headless \\
                --workflow temp_workflow.workflow \\
                --manifest "\$temp_manifest" \\
                --workdir . \\
                --config-tools-folder "\$tools_path" \\
                --config-diann "\$diann_file" \\
                2>&1 | tee fragpipe.log
    """
}
