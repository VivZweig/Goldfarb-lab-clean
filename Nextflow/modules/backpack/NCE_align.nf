process NCE_ALIGN {
    tag  'NCE_align'
    label 'NCE_align'

    publishDir "${params.outdir}/NCE_align", mode: 'symlink'

    input: 
    tuple path(raw_file), path(deisotoped_msp)  

    output: 
    tuple path("*.NCE"), path(deisotoped_msp)

    script: 
    def lumos_model = params.lumos_path ?: "auto"
    def spine_model = params.spline_path ?: "auto"
    """
    # if the ProCal peptides are present in QE_to_lumos_poly.tsv and spline_fits.tsv 
    # python3 /storage1/fs1/d.goldfarb/Active/RIS_Goldfarb_Lab/Users/Vivian/Nextflow/modules/backpack/NCE_align.py ${deisotoped_msp} ${raw_file} . --lumos_model ${lumos_model} --spline_model ${spine_model}
    # else ? 
    # use Koina to call the model from pioneer 

    #cd /storage1/fs1/d.goldfarb/Active/Projects/AltimeterTriton
    #bhosts -gpu -w general-interactive
    #bhosts -gpu -w general
    #LSF_DOCKER_PORTS='8000-8002' LSF_DOCKER_SHM_SIZE=8g bsub < start.bsub
    """
}