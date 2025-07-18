import os
import sys
import pandas as pd
import msp

NCE_align_data_path = sys.argv[1]
msp_path = sys.argv[2]
out_path = sys.argv[3]

NCE_align_data = pd.read_csv(NCE_align_data_path, sep="\t")

# Extract filename: "1.filtered.deisotoped" -> 1
filename = int(os.path.basename(msp_path).split('.')[0])

if os.path.exists(msp_path):
    output_file = os.path.join(out_path, str(filename) + ".updated.msp")
    
    with open(output_file, "w") as outfile:
        sub_table = NCE_align_data[NCE_align_data.filename == filename]
        
        for scan in msp.read_msp_file(msp_path):
            matching_nce = sub_table[sub_table.NCE == scan.metaData.NCE]
            
            if len(matching_nce) == 0:
                correction_factor = 0.0
            else:
                correction_factor = matching_nce.offset_aligned.iloc[0]
            
            scan.metaData.key2val["NCE_aligned"] = scan.metaData.NCE + correction_factor
            scan.updateMSPName()
            scan.writeScan(outfile, int_prec=5)