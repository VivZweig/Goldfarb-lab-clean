#!/usr/bin/env/python
import pandas as pd
import argparse
import csv
import numpy as np
from scipy import interpolate

def filter_psm_data(df):
    """Filter PSM data based on Best Localization > 0.75 and Probability > 0.75."""
    print("=== Applying Quality Filters ===")
    
    original_count = len(df)
    filtered_df = df.copy()
    
    # Convert columns to numeric, handling any non-numeric values
    if 'Best Localization' in filtered_df.columns:
        filtered_df['Best Localization'] = pd.to_numeric(filtered_df['Best Localization'], errors='coerce')
    if 'Probability' in filtered_df.columns:
        filtered_df['Probability'] = pd.to_numeric(filtered_df['Probability'], errors='coerce')
    
    # Apply localization filter
    if 'Best Localization' in filtered_df.columns and 'Parsed Modification' in filtered_df.columns:
        before = len(filtered_df)
        # Keep "Unmodified" peptides even if they don't have localization scores
        # AND keep modified peptides with localization scores > 0.75
        unmodified_mask = filtered_df['Parsed Modification'] == 'Unmodified'
        good_localization_mask = filtered_df['Best Localization'] > 0.75
        localization_filter = unmodified_mask | good_localization_mask
        filtered_df = filtered_df[localization_filter]
        after = len(filtered_df)
        print(f"Localization filter: {before:,} -> {after:,} rows ({before-after:,} removed)")
    
    # Apply probability filter
    if 'Probability' in filtered_df.columns:
        before = len(filtered_df)
        probability_filter = filtered_df['Probability'] > 0.75
        filtered_df = filtered_df[probability_filter]
        after = len(filtered_df)
        print(f"Probability filter: {before:,} -> {after:,} rows ({before-after:,} removed)")
    
    removed_count = original_count - len(filtered_df)
    removal_percentage = (removed_count / original_count) * 100
    
    print(f"\nFiltering Summary:")
    print(f"  Original rows: {original_count:,}")
    print(f"  Filtered rows: {len(filtered_df):,}")
    print(f"  Removed rows: {removed_count:,} ({removal_percentage:.1f}%)")
    
    return filtered_df

parser = argparse.ArgumentParser(
                    prog='MSFragger Filter',
                    description='Filter MSFragger results by ID quality metrics')
parser.add_argument('msfragger_results')
parser.add_argument('raw_path')
parser.add_argument('out_path')
parser.add_argument("--hyperscore", default=30, type=float)
parser.add_argument("--min_purity", default=0.95, type=float)
parser.add_argument("--probability_threshold", default=0.8, type=float)  # For MSFragger probability scores
parser.add_argument("--filterRT", default=1, type=int)
args = parser.parse_args()

#################################################################################

# Read MSFragger results (now with chronologer data already added)
try:
    data = pd.read_csv(args.msfragger_results, low_memory=False)
    print("Successfully read CSV file")
except:
    try:
        data = pd.read_csv(args.msfragger_results, sep='\t', low_memory=False)
        print("Successfully read TSV file")
    except Exception as e:
        print(f"ERROR: Could not read input file: {e}")
        exit(1)

print("Initial data:", len(data.index))

# STEP 1: Apply quality filters (moved from process_msfragger.py)
data = filter_psm_data(data)

# STEP 2: Filter by hyperscore
if "Hyperscore" in data.columns:
    data = data[data["Hyperscore"] >= args.hyperscore]
    print("Post hyperscore filter:", len(data.index))
else:
    print("Warning: Hyperscore column not found")

# STEP 3: Filter by probability if available
if "Probability" in data.columns:
    data = data[data["Probability"] >= args.probability_threshold]
    print("Post probability filter:", len(data.index))

# STEP 4: Optional RT filtering using chronologer data (already integrated in MSFragger results)
if args.filterRT == 1:
    # RT filtering logic since chronologer data is already in the MSFragger results
    if 'Retention' in data.columns and 'Pred_HI' in data.columns:
        print("Applying RT filtering...")
        data = data.sort_values('Retention')
        y_points = np.array(data['Pred_HI'])
        x_points = np.array(data['Retention'])
        
        if len(x_points) > 10:  # Only filter if we have enough points
            model = interpolate.LSQUnivariateSpline(x_points, y_points, 
                                                  np.linspace(np.min(x_points), np.max(x_points), 7)[1:6], k=3)
            deviations = np.abs(y_points - model(x_points))
            mad = np.median(deviations)
            
            # First pass filtering
            mask = deviations <= 10*mad
            x_points = x_points[mask]
            y_points = y_points[mask]
            
            if len(x_points) > 6:  # Ensure we still have enough points
                model = interpolate.LSQUnivariateSpline(x_points, y_points, 
                                                      np.linspace(np.min(x_points), np.max(x_points), 7)[1:6], k=3)
                deviations = np.abs(y_points - model(x_points))
                mad = np.median(deviations)
                
                # Final RT filter
                data = data[np.abs(model(data['Retention']) - data['Pred_HI']) <= 3*mad]
                print("Post RT filter:", len(data.index))
            else:
                print("Warning: Not enough points for second RT filtering pass")
        else:
            print("Warning: Not enough points for RT filtering")
    else:
        print("Warning: Retention and/or Pred_HI columns not found for RT filtering")

# Save filtered results - FIX: Remove the problematic quoting parameter
data.to_csv(args.out_path, index=False)

print("Final filtered data:", len(data.index))
print("Filtered results saved to:", args.out_path)