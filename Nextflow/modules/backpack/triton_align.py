#!/usr/bin/env python3
"""
NCE Alignment Script - Modified to match NCE_align.py logic
Aligns theoretical NCE values with optimal NCE based on spectral angle comparison
between predicted (from Triton spline coefficients) and observed spectra.
"""
import argparse
import re
import pandas as pd
import numpy as np
from scipy.interpolate import BSpline
import matplotlib
matplotlib.use('Agg')  # Use non-interactive backend
import matplotlib.pyplot as plt
import json
import os
import random
from collections import defaultdict
from datetime import datetime

# Constants
NCE_TARGETS = [20, 23, 25, 28, 30, 33, 35, 40]
DEFAULT_CHARGE = 2
TARGET_CHARGE = 2
MIN_IONS = 2
NCE_RANGE_DELTA = 15
NCE_STEP_SIZE = 0.1
MIN_NCE_BOUND = 10
MAX_NCE_BOUND = 50

def parse_msp_file(msp_file):
    """Parse MSP file and extract precursor information with observed spectra."""
    precursors = []
    
    with open(msp_file, 'r') as f:
        content = f.read()
    
    # Split by entries - look for lines starting with "Name:"
    lines = content.split('\n')
    current_entry = []
    entries = []
    
    for line in lines:
        if line.startswith('Name:') and current_entry:
            # Start of new entry, save previous
            entries.append('\n'.join(current_entry))
            current_entry = [line]
        else:
            current_entry.append(line)
    
    # Add the last entry
    if current_entry:
        entries.append('\n'.join(current_entry))
    
    for entry in entries:
        if not entry.strip():
            continue
            
        lines = entry.strip().split('\n')
        precursor_info = {}
        observed_spectrum = {}
        
        for line in lines:
            # Extract Name
            if line.startswith('Name:'):
                name_match = re.search(r'Name:\s*(.+)', line)
                if name_match:
                    precursor_info['original_name'] = name_match.group(1).strip()
                    
                    # Parse NCE from name
                    nce_match = re.search(r'NCE(\d+\.?\d*)', precursor_info['original_name'])
                    if nce_match:
                        precursor_info['original_nce'] = float(nce_match.group(1))
                    
                    # Parse scan range
                    range_match = re.search(r'(\d+\.?\d*)-(\d+\.?\d*)', precursor_info['original_name'])
                    if range_match:
                        precursor_info['scan_low'] = float(range_match.group(1))
                        precursor_info['scan_high'] = float(range_match.group(2))
            
            # Extract other metadata
            elif line.startswith('Scan Filter:'):
                precursor_info['scan_filter'] = line.split(':', 1)[1].strip()
            elif line.startswith('Instrument Model:'):
                precursor_info['instrument_model'] = line.split(':', 1)[1].strip()
            elif line.startswith('Instrument ID:'):
                precursor_info['instrument_id'] = line.split(':', 1)[1].strip()
            elif line.startswith('Created:'):
                # Extract creation date and time
                created_str = line.split(':', 1)[1].strip()
                try:
                    # Parse format like "06/03/2011 08:57:09"
                    created_dt = datetime.strptime(created_str, '%m/%d/%Y %H:%M:%S')
                    # Store just the date for created_date
                    precursor_info['created_date'] = created_dt.date()
                except ValueError:
                    print("Warning: Could not parse created date: {}".format(created_str))
                    precursor_info['created_date'] = None
            elif line.startswith('Cal Date:') or line.startswith('Calibration Date:'):
                # Extract calibration date if present
                cal_str = line.split(':', 1)[1].strip()
                try:
                    # Try different date formats
                    for fmt in ['%m/%d/%Y', '%Y-%m-%d', '%d/%m/%Y']:
                        try:
                            cal_dt = datetime.strptime(cal_str, fmt)
                            precursor_info['cal_date'] = cal_dt.date()
                            break
                        except ValueError:
                            continue
                except:
                    print("Warning: Could not parse calibration date: {}".format(cal_str))
                    precursor_info['cal_date'] = None
            elif line.startswith('Comment:'):
                # Extract run name from comment
                comment = line.split(':', 1)[1].strip()
                rawfile_match = re.search(r'RawFile=([^\s]+)', comment)
                if rawfile_match:
                    precursor_info['run_name'] = rawfile_match.group(1)
            
            # Parse spectrum data (m/z, intensity, annotation)
            elif '\t' in line and not line.startswith(('Name:', 'Scan', 'Instrument', 'Comment', 'Created', 'Num peaks')):
                parts = line.split('\t')
                if len(parts) >= 3:
                    try:
                        mz = float(parts[0])
                        intensity = float(parts[1])
                        annotation = parts[2] if len(parts) > 2 else ""
                        
                        # Only include if within scan range and has valid annotation
                        if (precursor_info.get('scan_low', 0) <= mz <= precursor_info.get('scan_high', float('inf')) 
                            and intensity > 0 and annotation and '/' in annotation):
                            
                            # Extract clean annotation (before the slash and ppm error)
                            clean_annotation = annotation.split('/')[0]
                            observed_spectrum[clean_annotation] = {'mz': mz, 'intensity': intensity}
                    except (ValueError, IndexError):
                        continue
        
        if precursor_info and observed_spectrum:
            precursor_info['observed_spectrum'] = observed_spectrum
            precursors.append(precursor_info)
    
    return precursors


def normalize_name_for_matching(name):
    """Normalize name by removing scan range and other info after NCE for matching purposes."""
    # Look for pattern like NCE40.00_100.0-1100.0_0.0041395
    # We want to keep everything up to and including the NCE number
    nce_match = re.search(r'(.*NCE\d+\.?\d*)', name)
    if nce_match:
        return nce_match.group(1)
    return name


def parse_peptide_info(original_name):
    """Extract peptide sequence and charge from original name."""
    if '/' in original_name:
        peptide = original_name.split('/')[0]
        charge_part = original_name.split('/')[1]
        charge_match = re.search(r'^(\d+)', charge_part)
        charge = int(charge_match.group(1)) if charge_match else DEFAULT_CHARGE
        return peptide, charge
    return original_name, DEFAULT_CHARGE


def get_nce_range(NCE_target):
    """Calculate NCE range for a given target NCE."""
    min_NCE = max(MIN_NCE_BOUND, NCE_target - NCE_RANGE_DELTA)
    max_NCE = min(MAX_NCE_BOUND, NCE_target + NCE_RANGE_DELTA)
    steps = int(np.ceil((max_NCE - min_NCE) / NCE_STEP_SIZE)) + 1
    return np.linspace(min_NCE, max_NCE, steps)


def filter_precursors(all_precursors, pep=None, pep_z=None, NCE_target=None):
    """Filter precursors based on peptide, charge, and NCE criteria."""
    filtered = []
    for precursor in all_precursors:
        original_name = precursor['original_name']
        seq, z = parse_peptide_info(original_name)
        
        if pep is not None and seq != pep:
            continue
        if pep_z is not None and z != pep_z:
            continue
        if NCE_target is not None and precursor.get('original_nce', 0) != NCE_target:
            continue
            
        filtered.append(precursor)
    return filtered


def validate_precursor_for_prediction(precursor, predictions_by_name, min_ions=MIN_IONS):
    """Validate if precursor can be used for prediction."""
    normalized_name = normalize_name_for_matching(precursor['original_name'])
    
    if normalized_name not in predictions_by_name:
        return False
    if len(precursor['observed_spectrum']) < min_ions:
        return False
    return True


def get_relevant_ions(observed_spectrum, ion_predictions):
    """Get ions that are present in both observed and predicted spectra."""
    relevant_ions = {}
    for annotation in observed_spectrum.keys():
        if annotation in ion_predictions:
            relevant_ions[annotation] = ion_predictions[annotation]
    return relevant_ions


def load_triton_predictions(csv_file, knots_file):
    """Load Triton predictions and knots data."""
    # Load predictions
    df = pd.read_csv(csv_file)
    
    # Load knots
    with open(knots_file, 'r') as f:
        knots_data = json.load(f)
    
    knots = np.array(knots_data['knots'])
    
    # Create a mapping from normalized original_names to annotations and their coefficients
    predictions_by_name = {}
    name_mapping = {}  # Track original -> normalized name mapping
    
    for _, row in df.iterrows():
        original_name = row['original_names']
        normalized_name = normalize_name_for_matching(original_name)
        annotation = row['annotation']
        
        # Track the mapping for debugging
        if normalized_name not in name_mapping:
            name_mapping[normalized_name] = []
        name_mapping[normalized_name].append(original_name)
        
        if normalized_name not in predictions_by_name:
            predictions_by_name[normalized_name] = {}
        
        # Parse coefficients tuple
        coef_str = row['coefficients'].strip('()')
        coefficients = [float(x.strip()) for x in coef_str.split(',')]
        
        predictions_by_name[normalized_name][annotation] = {
            'annotation': annotation,
            'mz': row['mz'],
            'coefficients': np.array(coefficients),
            'original_full_name': original_name
        }
    
    # Print some mapping examples for verification
    print("Name normalization examples:")
    for norm_name, orig_names in list(name_mapping.items())[:3]:
        print("  Normalized: {}".format(norm_name))
        for orig in orig_names[:2]:  # Show first 2 original names
            print("    Original: {}".format(orig))
    
    return predictions_by_name, knots, name_mapping


def predict_spectrum(nce, ion_predictions, knots):
    """Predict ion abundances at given NCE using spline coefficients."""
    predicted_spectrum = {}
    
    for annotation, ion_data in ion_predictions.items():
        coefficients = ion_data['coefficients']
        
        try:
            # B-spline degree
            degree = len(coefficients) - 1
            
            # Ensure we have enough knots
            if len(knots) >= len(coefficients) + degree + 1:
                spline = BSpline(knots, coefficients, degree)
                
                # Evaluate at NCE
                if knots[0] <= nce <= knots[-1]:
                    abundance = spline(nce)
                    predicted_spectrum[annotation] = max(0.0, abundance)
                else:
                    predicted_spectrum[annotation] = 0.0
            else:
                predicted_spectrum[annotation] = 0.0
                
        except Exception as e:
            print("Warning: Could not evaluate spline for {}: {}".format(annotation, e))
            predicted_spectrum[annotation] = 0.0
    
    return predicted_spectrum


def spectral_angle(pred_spectrum, obs_spectrum):
    """Calculate spectral angle between predicted and observed spectra."""
    # Find common annotations
    common_annotations = set(pred_spectrum.keys()) & set(obs_spectrum.keys())
    
    if len(common_annotations) <= 2:
        return 0.0
    
    if sum(pred_spectrum.values()) <= 0:
        return 0.0
    
    # Extract intensities for common fragments
    pred_intensities = np.array([pred_spectrum[ann] for ann in common_annotations])
    obs_intensities = np.array([obs_spectrum[ann]['intensity'] for ann in common_annotations])
    
    # Normalize intensities
    pred_norm = pred_intensities / (np.linalg.norm(pred_intensities) + 1e-10)
    obs_norm = obs_intensities / (np.linalg.norm(obs_intensities) + 1e-10)
    
    # Calculate cosine similarity
    dot_product = np.dot(pred_norm, obs_norm)
    dot_product = np.clip(dot_product, -1.0, 1.0)
    
    # Convert to spectral angle (0 to 1 scale)
    angle = np.arccos(np.abs(dot_product)) / (np.pi / 2)
    return 1.0 - angle


def get_SAs_for_precursor(precursor, predictions_by_name, knots, NCE_target, NCEs, debug_data=None):
    """Get spectral angles for a single precursor across NCE range."""
    original_name = precursor['original_name']
    normalized_name = normalize_name_for_matching(original_name)
    observed_spectrum = precursor['observed_spectrum']
    
    # Find matching predictions
    if normalized_name not in predictions_by_name:
        return None
    
    ion_predictions = predictions_by_name[normalized_name]
    
    # Filter to relevant ions (present in observed spectrum)
    relevant_ions = get_relevant_ions(observed_spectrum, ion_predictions)
    
    if not relevant_ions:
        return None
    
    # Calculate spectral angles across NCE range
    SAs = np.zeros_like(NCEs)
    for i, NCE in enumerate(NCEs):
        pred_spectrum = predict_spectrum(NCE, relevant_ions, knots)                                                                                       
        SAs[i] = spectral_angle(pred_spectrum, observed_spectrum)
    
    # If debug_data is provided, collect debugging information
    if debug_data is not None:
        peptide, charge = parse_peptide_info(original_name)
        best_nce_idx = np.argmax(SAs)
        best_nce = NCEs[best_nce_idx]
        best_sa = SAs[best_nce_idx]
        
        # Get the predicted spectrum at best NCE for individual ion analysis
        best_pred_spectrum = predict_spectrum(best_nce, relevant_ions, knots)
        
        # Record data for each ion
        for ion_annotation in relevant_ions.keys():
            if ion_annotation in observed_spectrum:
                debug_data.append({
                    'original_name': original_name,
                    'precursor': peptide,
                    'ion': ion_annotation,
                    'original_nce': precursor.get('original_nce', 'unknown'),
                    'best_nce': best_nce,
                    'spectral_angle': best_sa,
                    'predicted_intensity': best_pred_spectrum.get(ion_annotation, 0.0),
                    'observed_intensity': observed_spectrum[ion_annotation]['intensity']
                })
    
    return SAs


def compute_SA_offsets(all_precursors, pep, pep_z, NCE_target, NCEs, predictions_by_name, knots, debug_data=None):
    """Compute SA offsets for a specific peptide/charge/NCE combination."""
    scan2SAs = []
    weights = []
    bestIndices = []
    
    # Filter precursors by peptide, charge, and NCE
    filtered_precursors = filter_precursors(all_precursors, pep, pep_z, NCE_target)
    
    for precursor in filtered_precursors:
        # Validate precursor for prediction
        if not validate_precursor_for_prediction(precursor, predictions_by_name):
            continue
        
        SAs = get_SAs_for_precursor(precursor, predictions_by_name, knots, NCE_target, NCEs, debug_data)
        if SAs is None:
            continue
        
        scan2SAs.append(SAs)
        # Use equal weights since we don't have scan quality metadata
        weights.append(1.0)
        bestIndices.append(np.argmax(SAs))
    
    if len(scan2SAs) == 0:
        return None, None, None, None
    
    # Use median instead of weighted average 
    weighted_SAs = [np.median(np.array([s[i] for s in scan2SAs])) for i in range(len(scan2SAs[0]))]
    bestNCE = NCEs[int(np.ceil(np.median(bestIndices)))]
    
    return weighted_SAs, sum(weights), len(weights), bestNCE


def get_unique_peptides_and_charges(all_precursors):
    """Extract unique peptides and charges from precursors."""
    all_peptides = set()
    all_charges = set()
    
    for precursor in all_precursors:
        original_name = precursor['original_name']
        peptide, charge = parse_peptide_info(original_name)
        all_peptides.add(peptide)
        all_charges.add(charge)
    
    return all_peptides, all_charges


def calibrate_triton(all_precursors, predictions_by_name, knots):
    """Calibrate NCE values using the same logic as NCE_align.py."""
    offsets = []
    valid_NCEs = []
    num_precursors = []
    num_scans = []
    NCE2pep2z2offset = defaultdict(dict)
    debug_data = []  # Collect debugging information
    
    # Extract unique peptides and charges from predictions
    all_peptides, all_charges = get_unique_peptides_and_charges(all_precursors)
    
    print("Found {} unique peptides and {} unique charges".format(len(all_peptides), len(all_charges)))
    
    # Test the NCE targets
    for NCE_target in NCE_TARGETS:
        values = []
        weights = []
        num_scans_NCE = 0
        
        # Calculate NCE range
        NCEs = get_nce_range(NCE_target)
        
        for pep in all_peptides:
            NCE2pep2z2offset[NCE_target][pep] = dict()
            for pep_z in all_charges:
                if pep_z != TARGET_CHARGE:  # Only process target charge
                    continue
                
                weighted_SAs, weight, scans, bestNCE = compute_SA_offsets(
                    all_precursors, pep, pep_z, NCE_target, NCEs, predictions_by_name, knots, debug_data
                )
                if weighted_SAs is None:
                    continue
                
                num_scans_NCE += scans
                
                # Calculate offset
                bestNCE_diff = bestNCE - NCE_target
                
                values.append(round(bestNCE_diff, 3))
                weights.append(np.sqrt(weight))
                
                NCE2pep2z2offset[NCE_target][pep][pep_z] = round(bestNCE_diff, 3)
        
        if len(values) == 0:
            continue
        
        # Calculate final offset using median
        NCE_offset = np.median(values)
        
        offsets.append(NCE_offset)
        valid_NCEs.append(NCE_target)
        num_precursors.append(len(values))
        num_scans.append(num_scans_NCE)
    
    return offsets, valid_NCEs, num_precursors, num_scans, NCE2pep2z2offset, debug_data


def determine_target_NCEs(filename):
    """Determine target NCEs based on filename like NCE_align.py."""
    if "DDA" in filename:
        return [28]
    elif "2xIT" in filename:
        return [20, 23]
    else:
        return [25, 30, 35, 40]


def save_debug_data(debug_data, output_prefix):
    """Save debugging data to CSV file."""
    debug_file = "{}_debug.csv".format(output_prefix)
    
    if not debug_data:
        print("No debug data collected - creating empty debug file.")
        # Create empty CSV with headers
        with open(debug_file, 'w') as f:
            f.write("original_name,precursor,ion,original_nce,best_nce,spectral_angle,predicted_intensity,observed_intensity\n")
        return
    
    # Convert to DataFrame and save
    df = pd.DataFrame(debug_data)
    
    # Round numerical columns for cleaner output using numpy.round for compatibility
    df['best_nce'] = np.round(df['best_nce'].astype(float), 2)
    df['spectral_angle'] = np.round(df['spectral_angle'].astype(float), 4)
    df['predicted_intensity'] = np.round(df['predicted_intensity'].astype(float), 2)
    df['observed_intensity'] = np.round(df['observed_intensity'].astype(float), 2)
    
    df.to_csv(debug_file, index=False)
    #print("Debug data saved to: {}".format(debug_file))
    #print("Debug data contains {} ion records".format(len(df)))


def save_results(offsets, valid_NCEs, num_precursors, num_scans, output_file, filename, precursors, filtered_precursors=None):
    """Save results in the same format as NCE_align.py."""
    target_NCEs = determine_target_NCEs(filename)
    
    # Only include target NCEs that are actually present in valid_NCEs
    present_target_NCEs = [nce for nce in target_NCEs if nce in valid_NCEs]
    
    # Use filtered_precursors if available, otherwise fall back to all precursors
    precursors_to_check = filtered_precursors if filtered_precursors is not None else precursors
    
    # Get representative date and instrument info from precursors (prefer filtered)
    sample_precursor = None
    for precursor in precursors_to_check:
        if precursor.get('created_date') and precursor.get('instrument_id'):
            sample_precursor = precursor
            break
    
    # Format dates for output
    if sample_precursor and sample_precursor.get('created_date'):
        created_date_str = sample_precursor['created_date'].strftime('%Y-%m-%d')
        instrument_id = sample_precursor.get('instrument_id', 'unknown')
    else:
        created_date_str = "NA"
        instrument_id = "unknown"
    
    # Check if any precursor has a cal_date (prefer filtered_precursors)
    cal_date_str = "NA"
    for precursor in precursors_to_check:
        if precursor.get('cal_date'):
            cal_date_str = precursor['cal_date'].strftime('%Y-%m-%d')
            break
    
    # If no cal_date found and we're using filtered_precursors, also check all precursors
    if cal_date_str == "NA" and filtered_precursors is not None:
        for precursor in precursors:
            if precursor.get('cal_date'):
                cal_date_str = precursor['cal_date'].strftime('%Y-%m-%d')
                break
    
    with open(output_file, "w") as outfile:
        # Write header with calibrated_nce column
        outfile.write("filename\tinstrument_id\tcal_date\tcreated_date\tNCE\toffset\tcalibrated_nce\n")
        
        for NCE in present_target_NCEs:
            offset = offsets[valid_NCEs.index(NCE)]
            calibrated_nce = NCE + offset
            outfile.write("{}\t{}\t{}\t{}\t{}\t{}\t{}\n".format(
                filename, instrument_id, cal_date_str, created_date_str, NCE, offset, calibrated_nce
            ))
    
    print("Results saved to: {}".format(output_file))
    
    # Print summary
    print("\nSummary:")
    print("Valid NCEs: {}".format(valid_NCEs))
    print("Offsets: {}".format(offsets))
    print("Precursors per NCE: {}".format(num_precursors))
    print("Scans per NCE: {}".format(num_scans))
    print("Using {} precursors for date/instrument info".format(
        "filtered" if filtered_precursors is not None else "all"
    ))


def main():
    parser = argparse.ArgumentParser(description='NCE alignment using Triton predictions - Modified to match NCE_align.py')
    parser.add_argument("deisotoped_msp", help="Path to deisotoped MSP file")
    parser.add_argument("triton_predictions", help="Path to Triton predictions CSV")
    parser.add_argument("--knots_file", help="Path to knots JSON file")
    parser.add_argument("--output_prefix", default="nce_alignment", help="Output prefix")
    
    args = parser.parse_args()
    
    # Auto-detect knots file
    if not args.knots_file:
        if args.triton_predictions.endswith('_parsed.csv'):
            args.knots_file = args.triton_predictions.replace('_parsed.csv', '_knots.json')
        else:
            args.knots_file = args.triton_predictions.replace('.csv', '_knots.json')
    
    print("Loading MSP file...")
    precursors = parse_msp_file(args.deisotoped_msp)
    print("Found {} precursors".format(len(precursors)))
    
    print("Loading Triton predictions...")
    predictions_by_name, knots, name_mapping = load_triton_predictions(args.triton_predictions, args.knots_file)

    print("Loaded predictions for {} unique normalized names".format(len(predictions_by_name)))
    print("Knots: {}".format(knots))
    
    # Filter precursors to only those with predictions 
    filtered_precursors = [p for p in precursors if validate_precursor_for_prediction(p, predictions_by_name)]

    print("Filtered to {} precursors with predictions".format(len(filtered_precursors)))
    
    print("\nPerforming NCE calibration...")
    offsets, valid_NCEs, num_precursors, num_scans, NCE2pep2z2offset, debug_data = calibrate_triton(
        filtered_precursors, predictions_by_name, knots
    )
    
    # Save results - pass both precursors and filtered_precursors
    filename = os.path.basename(args.deisotoped_msp).split('.')[0]
    output_file = "{}.NCE".format(args.output_prefix)
    save_results(offsets, valid_NCEs, num_precursors, num_scans, output_file, filename, precursors, filtered_precursors)
    
    # Save debug data
    save_debug_data(debug_data, args.output_prefix)
    
    print("Complete!")

if __name__ == "__main__":
    main()