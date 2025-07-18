process CREATE_AIDATA {
    tag "create_aidata"
    label "create_aidata"

    publishDir "${params.outdir}/aidata", mode: 'symlink'

    input: 
    path merged_xv

    output: 
    path '*.txt'

    script: 
    """
    python3 ${projectDir}/modules/backpack/create_aidata.py 1
    python3 ${projectDir}/modules/backpack/create_aidata.py 2
    python3 ${projectDir}/modules/backpack/create_aidata.py 3

    # Copy all .txt files from the models subdirectories to current directory
    echo "Copying .txt files from ${params.outdir}/models/ subdirectories to current directory..."
    cp ${params.outdir}/models/**/*.txt . 2>/dev/null || echo "No .txt files found in datasets directory"
    """
}