"""Parse Triton inference results for spline coefficient models."""

import pandas as pd
import numpy as np
import json
import argparse
import glob
import os
from pathlib import Path
import re

# For Python 2/3 compatibility
try:
    from typing import Dict, List, Tuple, Optional
except ImportError:
    # Fallback for older Python versions
    Dict = dict
    List = list
    Tuple = tuple
    Optional = object

class KoinaBatchResult:
    """Result container for Koina batch processing."""
    def __init__(self, df, n_frags, knot_vector, input_metadata=None):
        self.df = df
        self.n_frags = n_frags
        self.knot_vector = knot_vector
        self.input_metadata = input_metadata



def find_batch_input_files(input_dir):
    """
    Find pairs of input files (batch_xxx_input.json) and their corresponding response files.
    
    Args:
        input_dir: Directory to search for files
        
    Returns:
        List of tuples: (input_file_path, response_file_path)
    """
    input_files = []
    
    # Find all batch_*_input.json files (where xxx are integers)
    pattern = os.path.join(input_dir, 'batch_*_input.json')
    all_batch_files = glob.glob(pattern)
    
    for file_path in all_batch_files:
        filename = Path(file_path).name
        # Check if it matches batch_xxx_input.json pattern (xxx = integers only)
        match = re.match(r'^batch_(\d+)_input\.json$', filename)
        if match:
            batch_number = match.group(1)
            
            # Look for corresponding response file
            response_patterns = [
                os.path.join(input_dir, 'batch_{}_input_response.json'.format(batch_number)),
                os.path.join(input_dir, 'batch_{}_response.json'.format(batch_number)),
                os.path.join(input_dir, 'batch_{}_output.json'.format(batch_number)),
                os.path.join(input_dir, 'batch_{}_result.json'.format(batch_number))
            ]
            
            response_file = None
            for response_pattern in response_patterns:
                if os.path.exists(response_pattern):
                    response_file = response_pattern
                    break
            
            if response_file:
                input_files.append((file_path, response_file))
            else:
                print("Warning: No response file found for {}".format(file_path))
    
    return input_files

def load_input_file(input_file_path):
    """
    Load the input file.
    
    Args:
        input_file_path: Path to the input JSON file
        
    Returns:
        Input data dictionary or None if loading fails
    """
    try:
        with open(input_file_path, 'r') as f:
            return json.load(f)
    except Exception as e:
        print("Error loading input file {}: {}".format(input_file_path, e))
        return None

def parse_koina_batch(response, input_data=None):
    """
    Parse results for spline coefficient models.
    
    Args:
        response: Dictionary containing the response data with outputs
        input_data: Original input data containing sequences and metadata
        
    Returns:
        KoinaBatchResult containing parsed data
    """
    df = pd.DataFrame()
    
    # Find the coefficients output to get dimensions
    coefficients_output = None
    for output in response["outputs"]:
        if output["name"] == "coefficients":
            coefficients_output = output
            break
    
    if coefficients_output is None:
        raise ValueError("No coefficients output found in response")
    
    # Extract dimensions from the coefficients shape
    n_precs, n_coef_per_frag, n_frags = coefficients_output["shape"]
    knot_vector = np.array([], dtype=np.float32)
    
    # Initialize lists to store data
    coefficients_list = []
    mz_list = []
    annotations_list = []
    precursor_indices = []
    
    # Process each column in the response outputs
    for col in response["outputs"]:
        col_name = col["name"]
        
        if col_name == "coefficients":
            # Convert to float32 array
            flat_coeffs = np.array(col["data"], dtype=np.float32)
            
            # Reshape coefficients into tuples and track precursor indices
            for i in range(n_precs):
                for j in range(n_frags):
                    # Create tuple of coefficients for this fragment
                    coef_tuple = tuple(
                        flat_coeffs[i * n_coef_per_frag * n_frags + j + k * n_frags]
                        for k in range(n_coef_per_frag)
                    )
                    coefficients_list.append(coef_tuple)
                    precursor_indices.append(i)
            
        elif col_name == "knots":
            knot_vector = np.array(col["data"], dtype=np.float32)
            
        elif col_name == "mz":
            mz_data = np.array(col["data"], dtype=np.float32)
            mz_list.extend(mz_data)
            
        elif col_name == "annotations":
            annotations_list.extend(col["data"])
    
    # Create DataFrame with required columns only
    df["coefficients"] = coefficients_list
    df["mz"] = mz_list
    df["annotation"] = annotations_list
    
    # Add original_names from input data if available
    if input_data is not None and 'metadata' in input_data and 'original_names' in input_data['metadata']:
        original_names = input_data['metadata']['original_names']
        df["original_names"] = [original_names[x] for x in precursor_indices]
    else:
        # Add empty column if no input data or original_names not found
        df["original_names"] = ""
    
    # Filter out entries where mz is -1 (invalid entries)
    print("Before filtering: {} entries".format(len(df)))
    df = df[df["mz"] != -1.0].reset_index(drop=True)
    print("After filtering out -1 entries: {} entries".format(len(df)))
    
    return KoinaBatchResult(df, int(n_frags), knot_vector, input_data)

def main():
    """Main function to parse command line arguments and process files."""
    parser = argparse.ArgumentParser(description='Parse Triton inference response files')
    parser.add_argument('--input_dir', default='.', help='Directory containing batch JSON files')
    parser.add_argument('--output_dir', default='.', help='Directory to save output files')
    
    args = parser.parse_args()
    
    # Find all batch_xxx_input.json files and their corresponding response files
    file_pairs = find_batch_input_files(args.input_dir)
    
    if not file_pairs:
        print("No valid batch_xxx_input.json files with corresponding response files found in: {}".format(args.input_dir))
        print("Looking for files matching pattern: batch_xxx_input.json (where xxx are integers)")
        print("And corresponding response files: batch_xxx_input_response.json")
        return
    
    print("Found {} batch file pairs to process".format(len(file_pairs)))
    
    # Process each file pair
    for input_file, response_file in file_pairs:
        try:
            print("\nProcessing files:")
            print("  Input: {}".format(input_file))
            print("  Response: {}".format(response_file))
            
            # Load input data
            input_data = load_input_file(input_file)
            if not input_data:
                print("Failed to load input file: {}".format(input_file))
                continue
            
            # Load response data
            with open(response_file, 'r') as f:
                response_data = json.load(f)
            
            # Parse the response
            result = parse_koina_batch(response_data, input_data)
            
            # Generate output filenames based on input filename
            base_name = Path(input_file).stem.replace('_input', '')  # e.g., "batch_001_input" -> "batch_001"
            
            # Save as CSV
            csv_path = os.path.join(args.output_dir, "{}_parsed.csv".format(base_name))
            result.df.to_csv(csv_path, index=False)
            print("Saved CSV: {}".format(csv_path))
            
            # Save knots data separately as a JSON file
            knots_path = os.path.join(args.output_dir, "{}_knots.json".format(base_name))
            knots_data = {
                "knots": result.knot_vector.tolist(),
                "n_frags": result.n_frags
            }
            with open(knots_path, 'w') as f:
                json.dump(knots_data, f, indent=2)
            print("Saved knots: {}".format(knots_path))
            
        except Exception as e:
            print("Error processing {}: {}".format(input_file, str(e)))
            import traceback
            traceback.print_exc()

if __name__ == "__main__":
    main()