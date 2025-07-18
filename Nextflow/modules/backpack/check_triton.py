#!/usr/bin/env python3
"""
Triton NCE Calibration Analysis Script
Analyzes NCE calibration results by plotting m/z vs offset relationships
"""

import argparse
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import re
from collections import defaultdict

def parse_msp_precursor_mz(msp_file):
    """Extract precursor m/z values from MSP file."""
    precursor_mz = {}
    
    with open(msp_file, 'r') as f:
        content = f.read()
    
    # Split by entries
    lines = content.split('\n')
    current_entry = []
    entries = []
    
    for line in lines:
        if line.startswith('Name:') and current_entry:
            entries.append('\n'.join(current_entry))
            current_entry = [line]
        else:
            current_entry.append(line)
    
    if current_entry:
        entries.append('\n'.join(current_entry))
    
    for entry in entries:
        if not entry.strip():
            continue
            
        lines = entry.strip().split('\n')
        name = None
        mz = None
        
        for line in lines:
            if line.startswith('Name:'):
                name_match = re.search(r'Name:\s*(.+)', line)
                if name_match:
                    name = name_match.group(1).strip()
            
            elif line.startswith('Scan Filter:'):
                # Extract m/z from scan filter like "FTMS + c NSI d Full ms2 601.28@hcd40.00"
                mz_match = re.search(r'ms2\s+(\d+\.\d+)@', line)
                if mz_match:
                    mz = float(mz_match.group(1))
            
            elif line.startswith('Comment:'):
                # Also try to extract from comment like "MonoMZ=601.2828"
                if mz is None:
                    mono_match = re.search(r'MonoMZ=(\d+\.\d+)', line)
                    if mono_match:
                        mz = float(mono_match.group(1))
        
        if name and mz:
            precursor_mz[name] = mz
    
    return precursor_mz

def extract_charge_from_name(name):
    """Extract charge state from precursor name."""
    if '/' in name:
        charge_part = name.split('/')[1]
        charge_match = re.search(r'^(\d+)', charge_part)
        if charge_match:
            return int(charge_match.group(1))
    return 2  # Default

def normalize_name_for_matching(name):
    """Normalize name for matching with triton data."""
    nce_match = re.search(r'(.*NCE\d+\.?\d*)', name)
    if nce_match:
        return nce_match.group(1)
    return name

def get_nice_colors(n_colors):
    """Generate a nice color palette without seaborn."""
    # Define a nice color palette manually
    colors = [
        '#1f77b4',  # blue
        '#ff7f0e',  # orange
        '#2ca02c',  # green
        '#d62728',  # red
        '#9467bd',  # purple
        '#8c564b',  # brown
        '#e377c2',  # pink
        '#7f7f7f',  # gray
        '#bcbd22',  # olive
        '#17becf'   # cyan
    ]
    # Cycle through colors if we need more than available
    return [colors[i % len(colors)] for i in range(n_colors)]

def main():
    parser = argparse.ArgumentParser(description='Analyze Triton NCE calibration results')
    parser.add_argument('--triton_nce', required=True, help='Path to triton NCE file')
    parser.add_argument('--triton_csv', required=True, help='Path to triton debug CSV file')
    parser.add_argument('--deisotoped_msp', required=True, help='Path to deisotoped MSP file')
    parser.add_argument('--output_prefix', default='triton_check', help='Output prefix for files')
    
    args = parser.parse_args()
    
    # Load data
    print("Loading MSP file...")
    precursor_mz = parse_msp_precursor_mz(args.deisotoped_msp)
    print("Found {} precursors with m/z values".format(len(precursor_mz)))
    
    print("Loading Triton debug data...")
    triton_df = pd.read_csv(args.triton_csv)
    
    # Calculate offsets and aggregate by precursor
    print("Processing data...")
    precursor_data = []
    
    for precursor_name in triton_df['original_name'].unique():
        precursor_subset = triton_df[triton_df['original_name'] == precursor_name]
        
        if len(precursor_subset) == 0:
            continue
            
        # Get representative values (should be same for all ions from same precursor)
        best_nce = precursor_subset['best_nce'].iloc[0]
        original_nce = precursor_subset['original_nce'].iloc[0]
        precursor_seq = precursor_subset['precursor'].iloc[0]
        spectral_angle = precursor_subset['spectral_angle'].iloc[0]
        
        # Calculate offset
        offset = best_nce - original_nce
        
        # Get charge state
        charge = extract_charge_from_name(precursor_name)
        
        # Get m/z value
        mz = precursor_mz.get(precursor_name, None)
        if mz is None:
            # Try normalized name
            normalized_name = normalize_name_for_matching(precursor_name)
            for full_name, mz_val in precursor_mz.items():
                if normalize_name_for_matching(full_name) == normalized_name:
                    mz = mz_val
                    break
        
        if mz is not None:
            precursor_data.append({
                'precursor_name': precursor_name,
                'precursor_seq': precursor_seq,
                'mz': mz,
                'charge': charge,
                'original_nce': original_nce,
                'best_nce': best_nce,
                'offset': offset,
                'spectral_angle': spectral_angle,
                'num_ions': len(precursor_subset)
            })
    
    # Convert to DataFrame
    df = pd.DataFrame(precursor_data)
    print("Successfully processed {} precursors".format(len(df)))
    
    # Save processed data
    df.to_csv('{}_analysis.csv'.format(args.output_prefix), index=False)
    
    # Create summary statistics
    with open('{}_summary.txt'.format(args.output_prefix), 'w') as f:
        f.write("Triton NCE Calibration Analysis Summary\n")
        f.write("=" * 40 + "\n\n")
        f.write("Total precursors analyzed: {}\n".format(len(df)))
        f.write("Unique charge states: {}\n".format(sorted(df['charge'].unique())))
        f.write("NCE offset range: {:.2f} to {:.2f}\n".format(df['offset'].min(), df['offset'].max()))
        f.write("Mean NCE offset: {:.2f} ± {:.2f}\n".format(df['offset'].mean(), df['offset'].std()))
        f.write("Median NCE offset: {:.2f}\n".format(df['offset'].median()))
        f.write("Mean spectral angle: {:.4f}\n\n".format(df['spectral_angle'].mean()))
        
        f.write("Offset statistics by charge state:\n")
        for charge in sorted(df['charge'].unique()):
            charge_df = df[df['charge'] == charge]
            f.write("  Charge {}: n={}, mean={:.2f}, std={:.2f}\n".format(
                charge, len(charge_df), charge_df['offset'].mean(), charge_df['offset'].std()))
    
    # Create plots
    print("Creating plots...")
    
    # Set matplotlib style for better-looking plots
    plt.style.use('default')
    plt.rcParams['figure.facecolor'] = 'white'
    plt.rcParams['axes.facecolor'] = 'white'
    plt.rcParams['savefig.facecolor'] = 'white'
    
    # Get unique charges and colors
    charges = sorted(df['charge'].unique())
    colors = get_nice_colors(len(charges))
    
    # Plot 1: m/z vs offset, colored by charge
    fig, ax = plt.subplots(figsize=(12, 8))
    
    for i, charge in enumerate(charges):
        charge_df = df[df['charge'] == charge]
        ax.scatter(charge_df['mz'], charge_df['offset'], 
                  label='Charge {} (n={})'.format(charge, len(charge_df)), 
                  alpha=0.6, s=50, color=colors[i])
    
    ax.set_xlabel('Precursor m/z', fontsize=12)
    ax.set_ylabel('NCE Offset (Best NCE - Original NCE)', fontsize=12)
    ax.set_title('NCE Calibration: m/z vs NCE Offset', fontsize=14, fontweight='bold')
    ax.legend()
    ax.grid(True, alpha=0.3)
    
    # Add horizontal line at y=0
    ax.axhline(y=0, color='red', linestyle='--', alpha=0.5)
    
    plt.tight_layout()
    plt.savefig('{}_mz_vs_offset_by_charge.png'.format(args.output_prefix), dpi=300, bbox_inches='tight')
    plt.close()
    
    # Plot 2: Separate panels for each charge state
    n_charges = len(charges)
    
    fig, axes = plt.subplots(1, n_charges, figsize=(5*n_charges, 6), 
                            sharey=True if n_charges > 1 else False)
    
    if n_charges == 1:
        axes = [axes]
    
    for i, charge in enumerate(charges):
        charge_df = df[df['charge'] == charge]
        
        # Scatter plot with spectral angle coloring
        scatter = axes[i].scatter(charge_df['mz'], charge_df['offset'], 
                                 alpha=0.6, s=50, c=charge_df['spectral_angle'], 
                                 cmap='viridis')
        
        axes[i].set_xlabel('Precursor m/z', fontsize=12)
        if i == 0:
            axes[i].set_ylabel('NCE Offset', fontsize=12)
        axes[i].set_title('Charge {} (n={})'.format(charge, len(charge_df)), fontsize=12, fontweight='bold')
        axes[i].grid(True, alpha=0.3)
        axes[i].axhline(y=0, color='red', linestyle='--', alpha=0.5)
        
        # Add colorbar for spectral angle
        cbar = plt.colorbar(scatter, ax=axes[i])
        cbar.set_label('Spectral Angle', fontsize=10)
    
    plt.suptitle('NCE Calibration by Charge State (colored by Spectral Angle)', 
                 fontsize=14, fontweight='bold')
    plt.tight_layout()
    plt.savefig('{}_mz_vs_offset_panels.png'.format(args.output_prefix), dpi=300, bbox_inches='tight')
    plt.close()
    
    # Plot 3: Distribution of offsets
    fig, axes = plt.subplots(2, 1, figsize=(10, 8))
    
    # Histogram
    for i, charge in enumerate(charges):
        charge_df = df[df['charge'] == charge]
        axes[0].hist(charge_df['offset'], bins=30, alpha=0.6, 
                    label='Charge {}'.format(charge), density=True,
                    color=colors[i])
    
    axes[0].set_xlabel('NCE Offset', fontsize=12)
    axes[0].set_ylabel('Density', fontsize=12)
    axes[0].set_title('Distribution of NCE Offsets', fontsize=12, fontweight='bold')
    axes[0].legend()
    axes[0].grid(True, alpha=0.3)
    axes[0].axvline(x=0, color='red', linestyle='--', alpha=0.5)
    
    # Box plot
    charge_offsets = [df[df['charge'] == charge]['offset'].values for charge in charges]
    charge_labels = ['Charge {}'.format(charge) for charge in charges]
    
    bp = axes[1].boxplot(charge_offsets, labels=charge_labels, patch_artist=True)
    
    # Color the box plots
    for patch, color in zip(bp['boxes'], colors):
        patch.set_facecolor(color)
        patch.set_alpha(0.6)
    
    axes[1].set_ylabel('NCE Offset', fontsize=12)
    axes[1].set_title('NCE Offset Distribution by Charge State', fontsize=12, fontweight='bold')
    axes[1].grid(True, alpha=0.3)
    axes[1].axhline(y=0, color='red', linestyle='--', alpha=0.5)
    
    plt.tight_layout()
    plt.savefig('{}_offset_distributions.png'.format(args.output_prefix), dpi=300, bbox_inches='tight')
    plt.close()
    
    # Plot 4: Spectral angle vs offset
    fig, ax = plt.subplots(figsize=(10, 6))
    
    for i, charge in enumerate(charges):
        charge_df = df[df['charge'] == charge]
        ax.scatter(charge_df['offset'], charge_df['spectral_angle'], 
                  label='Charge {}'.format(charge), alpha=0.6, s=50,
                  color=colors[i])
    
    ax.set_xlabel('NCE Offset', fontsize=12)
    ax.set_ylabel('Spectral Angle', fontsize=12)
    ax.set_title('Spectral Angle vs NCE Offset', fontsize=14, fontweight='bold')
    ax.legend()
    ax.grid(True, alpha=0.3)
    ax.axvline(x=0, color='red', linestyle='--', alpha=0.5)
    
    plt.tight_layout()
    plt.savefig('{}_spectral_angle_vs_offset.png'.format(args.output_prefix), dpi=300, bbox_inches='tight')
    plt.close()
    
    print("Analysis complete!")
    print("Generated plots:")
    print("  - {}_mz_vs_offset_by_charge.png".format(args.output_prefix))
    print("  - {}_mz_vs_offset_panels.png".format(args.output_prefix)) 
    print("  - {}_offset_distributions.png".format(args.output_prefix))
    print("  - {}_spectral_angle_vs_offset.png".format(args.output_prefix))
    print("Generated data: {}_analysis.csv".format(args.output_prefix))
    print("Generated summary: {}_summary.txt".format(args.output_prefix))

if __name__ == "__main__":
    main()