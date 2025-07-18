#!/usr/bin/env python3

import sys
import yaml
import os
os.environ['KMP_DUPLICATE_LIB_OK']='True'
import numpy as np
import msp
import csv
from collections import defaultdict
from scipy.optimize import nnls
import annotation

def main():
    # Check for correct number of arguments
    if len(sys.argv) != 4:
        print("Usage: python filter_by_dict.py <dict_path> <msp_path> <out_path>")
        sys.exit(1)
    
    # Get arguments from command line
    dict_path = sys.argv[1]
    msp_path = sys.argv[2]
    out_path = sys.argv[3]
    
    # Read ion dictionary
    valid_ions = set()
    with open(dict_path, 'r') as infile:
        for line in infile:
            line = line.strip()
            # Skip comment lines and empty lines
            if line and not line.startswith('#'):
                valid_ions.add(line)
    
    print(f'Loaded {len(valid_ions)} valid ions from dictionary')
    
    with open(out_path, 'w') as outfile:
        for i, scan in enumerate(msp.read_msp_file(msp_path)):
            scan.filterAnnotations(valid_ions, False, False)
            scan.writeScan(outfile, False, int_prec=5)
            if i % 100 == 0:
                print(f'Processed {i} scans')
    
    print(f'Filtering complete. Output written to {out_path}')

if __name__ == "__main__":
    main()