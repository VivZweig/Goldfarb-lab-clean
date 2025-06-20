import pandas as pd
import os
import re
import argparse
import sys

def extract_single_source_modification(source_file):
    """
    Extract modifications from a single Source File string between 'mod_' and next '_'.
    Maps 'Phospho' -> 'Phosphorylation' and 'Unmod' -> 'Unmodified'.
    For Dimethyl modifications, preserves symm/asymm information.
    
    Parameters:
    source_file (str): Source file name containing modification information
    
    Returns:
    list: List of mapped modification names
    """
    if pd.isna(source_file) or source_file == '':
        return []
    
    # Find all occurrences of mod_[modification]_
    pattern = r'mod_([^_]+)_'
    matches = re.findall(pattern, str(source_file))
    
    # Map specific modifications
    mapped_mods = []
    for mod in matches:
        if mod == "Phospho":
            mapped_mods.append("Phosphorylation")
        elif mod == "Unmod":
            mapped_mods.append("Unmodified")
        elif mod == "Dimethyl":
            # Check for symm or asymm in the source file
            if "mod_Dimethyl_symm_" in str(source_file):
                mapped_mods.append("Dimethyl_symm")
            elif "mod_Dimethyl_asymm_" in str(source_file):
                mapped_mods.append("Dimethyl_asymm")
            else:
                mapped_mods.append("Dimethyl")  # Just Dimethyl without symm/asymm
        else:
            mapped_mods.append(mod)  # Keep other modifications as-is
    
    return mapped_mods

def update_dimethyl_labels(df):
    """
    Update Parsed Modification labels for Dimethyl based on Source File information.
    If Parsed Modification is 'Dimethyl' and Source File contains 'symm' or 'asymm',
    update the label to 'Dimethyl_symm' or 'Dimethyl_asymm' respectively.
    
    Parameters:
    df (pd.DataFrame): DataFrame with 'Parsed Modification' and 'Source File' columns
    
    Returns:
    pd.DataFrame: DataFrame with updated Parsed Modification labels
    """
    print("=== Updating Dimethyl Labels ===")
    
    df_updated = df.copy()
    updates_made = 0
    
    # Find rows where Parsed Modification is 'Dimethyl'
    dimethyl_mask = df_updated['Parsed Modification'] == 'Dimethyl'
    dimethyl_rows = df_updated[dimethyl_mask]
    
    print(f"Found {len(dimethyl_rows):,} rows with 'Dimethyl' modification")
    
    for idx in dimethyl_rows.index:
        source_file = str(df_updated.loc[idx, 'Source File'])
        
        if "mod_Dimethyl_symm_" in source_file:
            df_updated.loc[idx, 'Parsed Modification'] = 'Dimethyl_symm'
            updates_made += 1
        elif "mod_Dimethyl_asymm_" in source_file:
            df_updated.loc[idx, 'Parsed Modification'] = 'Dimethyl_asymm'
            updates_made += 1
        # If just "mod_Dimethyl_" without symm/asymm, leave as 'Dimethyl'
    
    print(f"Updated {updates_made:,} Dimethyl labels with symm/asymm information")
    
    # Show the distribution after updates
    if updates_made > 0:
        dimethyl_variants = df_updated[df_updated['Parsed Modification'].str.contains('Dimethyl', na=False)]['Parsed Modification'].value_counts()
        print("Dimethyl modification distribution after updates:")
        for mod, count in dimethyl_variants.items():
            print(f"  {mod}: {count:,}")
    
    return df_updated

def compare_modifications_simple(df):
    """
    Simple comparison of Parsed Modification and Extracted Modifications columns.
    Extracts source modifications row by row during comparison.
    
    Parameters:
    df (pd.DataFrame): DataFrame with 'Parsed Modification' and 'Source File' columns
    
    Returns:
    dict: Results with matches, mismatches, and statistics
    """
    
    # Compare the columns row by row
    matches = []
    mismatches = []
    
    for idx, row in df.iterrows():         
        parsed_mod = row['Parsed Modification']
        parsed_mod = parsed_mod.strip("[]'\"") if isinstance(parsed_mod, str) else parsed_mod
        
        # Extract modification from source file for this row
        extracted_list = extract_single_source_modification(row['Source File'])
        extracted_mod = extracted_list[0] if extracted_list else ''
        
        if parsed_mod == extracted_mod:
            matches.append(idx)
        else:
            mismatches.append({
                'index': idx,
                'parsed': parsed_mod,
                'source_file': extracted_mod
            })

    # Calculate statistics
    total_rows = len(df)
    num_matches = len(matches)
    num_mismatches = len(mismatches)
    match_percentage = (num_matches / total_rows) * 100 if total_rows > 0 else 0

    results = {
        'total_rows': total_rows,
        'matches': num_matches,
        'mismatches': num_mismatches,
        'match_percentage': match_percentage,
        'mismatch_details': mismatches,
        'match_indices': matches
    }
    
    return results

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

def process_msfragger_data(input_file, output_file):
    """
    Main processing function: load data, apply filters, update dimethyl labels, compare modifications, save results.
    """
    print("=== MSFragger Data Processing ===")
    print(f"Input file: {input_file}")
    
    # Load data - try TSV first since that's what we're using consistently now
    try:
        try:
            df = pd.read_csv(input_file, sep='\t', low_memory=False)
            print(f"Successfully read with tab separator")
        except:
            try:
                df = pd.read_csv(input_file, sep=',', low_memory=False)
                print(f"Successfully read with comma separator")
            except Exception as e:
                print(f"ERROR: Could not read file with either separator: {e}")
                sys.exit(1)
        
        print(f"Loaded {len(df):,} rows with {len(df.columns)} columns")
        print(f"Columns: {list(df.columns)}")
        
    except Exception as e:
        print(f"ERROR: Could not read input file: {e}")
        sys.exit(1)
    
    # Check required columns
    required_cols = ['Parsed Modification', 'Source File']
    missing_cols = [col for col in required_cols if col not in df.columns]
    if missing_cols:
        print(f"ERROR: Missing required columns: {missing_cols}")
        print(f"Available columns: {list(df.columns)}")
        sys.exit(1)
    
    # Apply quality filters
    filtered_df = filter_psm_data(df)
    
    # Update Dimethyl labels based on source file information
    filtered_df = update_dimethyl_labels(filtered_df)
    
    # Compare modifications after filtering and updating labels
    print(f"\n=== Modification Comparison Results ===")
    
    results = compare_modifications_simple(filtered_df)
    print(f"Total filtered rows: {results['total_rows']:,}")
    print(f"Matches: {results['matches']:,}")
    print(f"Mismatches: {results['mismatches']:,}")
    print(f"Match percentage: {results['match_percentage']:.2f}%")
    
    # Show modification type distribution
    if 'Parsed Modification' in filtered_df.columns:
        print(f"\n=== Modification Types in Filtered Data ===")
        mod_counts = filtered_df['Parsed Modification'].value_counts()
        print(f"Total modification types: {len(mod_counts)}")
        print("Top 10 modifications:")
        for mod, count in mod_counts.head(10).items():
            percentage = (count / len(filtered_df)) * 100
            print(f"  {mod}: {count:,} ({percentage:.1f}%)")
    
    # Save filtered data as CSV for final output
    try:
        filtered_df.to_csv(output_file, index=False)
        file_size = os.path.getsize(output_file)
        print(f"\nSaved filtered data to {output_file}")
        print(f"Output file: {len(filtered_df):,} rows, {len(filtered_df.columns)} columns ({file_size:,} bytes)")
        
    except Exception as e:
        print(f"ERROR saving output file: {e}")
        sys.exit(1)
    
    # Return summary statistics
    return {
        'filtered_rows': len(filtered_df),
        'match_percentage': results['match_percentage']
    }

def main():
    parser = argparse.ArgumentParser(description='Process MSFragger data: filter and compare modifications')
    parser.add_argument('--input-file', '-i', required=True, help='Input TSV file')
    parser.add_argument('--output-file', '-o', required=True, help='Output filtered CSV file')
    
    args = parser.parse_args()
    
    if not os.path.exists(args.input_file):
        print(f"ERROR: Input file does not exist: {args.input_file}")
        sys.exit(1)
    
    # Process the data
    results = process_msfragger_data(args.input_file, args.output_file)
    
    print(f"\n=== Final Summary ===")
    print(f"Processing completed successfully!")
    print(f"Final match percentage: {results['match_percentage']:.2f}%")

if __name__ == "__main__":
    main()