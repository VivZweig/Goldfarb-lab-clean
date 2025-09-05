#!/usr/bin/env python
import yaml
import os
os.environ['KMP_DUPLICATE_LIB_OK']='True'
import sys
import numpy as np
import msp
import argparse
from collections import defaultdict
from scipy.optimize import nnls
import annotation
import bisect
import numpy as np
import pyopenms as oms
import clr

from System import *
from System.Collections.Generic import *

clr.AddReference(os.path.join(os.path.dirname(__file__),"../libs/ThermoFisher.CommonCore.Data.dll"))
clr.AddReference(os.path.join(os.path.dirname(__file__),"../libs/ThermoFisher.CommonCore.RawFileReader.dll"))

from ThermoFisher.CommonCore.RawFileReader import RawFileReaderAdapter
from ThermoFisher.CommonCore.Data.Business import Device

parser = argparse.ArgumentParser(
                    prog='Quad fit',
                    description='Estimates quad transmission efficiency')
parser.add_argument("msp_path")
parser.add_argument("raw_path")
parser.add_argument("out_path")
parser.add_argument("--max-zero-intensity-ratio", type=float, default=0.8, 
                   help="Maximum ratio of scans with zero center isotope intensity before terminating (default: 0.8)")
parser.add_argument("--min-scans-check", type=int, default=100,
                   help="Minimum number of scans to process before checking failure ratio (default: 100)")
args = parser.parse_args()

if not os.path.exists(args.out_path): os.makedirs(args.out_path)

# Tracking variables for early termination
zero_intensity_count = 0
total_scans_processed = 0
    
def processFile(file, raw_path):
    global zero_intensity_count, total_scans_processed
    
    filename = file.split('/')[-1]
    print("Processing file: {}".format(filename))
    
    cal_date = extractCal(raw_path)
    
    scan_count = 0
    successful_scans = 0
    failed_scans = 0
    
    with open(os.path.join(args.out_path, filename + ".quad"), 'w') as outfile:
        for i, scan in enumerate(msp.read_msp_file(file)):
            if i > 0 and i % 10000 == 0: 
                print("Processed {} scans".format(i))
            
            if scan.getAnnotatedBasePeakIntensity() <= 0: 
                continue
            
            scan_count += 1
            total_scans_processed += 1
            
            try:
                result_scan = fit_scan(scan, cal_date, outfile)
                if result_scan is not None:
                    successful_scans += 1
                else:
                    failed_scans += 1
            except Exception as e:
                print("Error processing scan {}: {}".format(scan_count, str(e)))
                failed_scans += 1
                continue
            
            # Check for early termination after processing minimum number of scans
            if (total_scans_processed >= args.min_scans_check and 
                total_scans_processed % 50 == 0):  # Check every 50 scans after minimum
                
                zero_ratio = float(zero_intensity_count) / float(total_scans_processed)
                
                if zero_ratio > args.max_zero_intensity_ratio:
                    print("TERMINATING: Too many scans with zero center isotope intensity")
                    print("  Zero intensity scans: {} / {} ({:.1%})".format(
                        zero_intensity_count, total_scans_processed, zero_ratio))
                    print("  Threshold exceeded: {:.1%}".format(args.max_zero_intensity_ratio))
                    print("  This file appears to have systematic issues with isotope detection")
                    
                    # Create a marker file to indicate early termination
                    marker_file = os.path.join(args.out_path, filename + ".terminated")
                    with open(marker_file, 'w') as marker:
                        marker.write("File terminated due to excessive zero center isotope intensity\n")
                        marker.write("Zero intensity ratio: {:.3f}\n".format(zero_ratio))
                        marker.write("Scans processed: {}\n".format(total_scans_processed))
                        marker.write("Threshold: {:.3f}\n".format(args.max_zero_intensity_ratio))
                    
                    # Exit with a specific code to indicate early termination
                    sys.exit(2)
    
    print("Processing Summary:")
    print("  Total scans with base peak: {}".format(scan_count))
    print("  Successfully processed: {}".format(successful_scans))
    print("  Failed processing: {}".format(failed_scans))
    print("  Zero center isotope intensity: {} ({:.1%})".format(
        zero_intensity_count, float(zero_intensity_count) / float(total_scans_processed) if total_scans_processed > 0 else 0))
    
    # Check if we have enough successful scans for meaningful analysis
    if successful_scans < 10:
        print("WARNING: Very few successful scans ({}) - results may not be reliable".format(successful_scans))
        # Create a marker file to indicate insufficient data
        marker_file = os.path.join(args.out_path, filename + ".insufficient_data")
        with open(marker_file, 'w') as marker:
            marker.write("File processed but has insufficient successful scans\n")
            marker.write("Successful scans: {}\n".format(successful_scans))
            marker.write("Total scans: {}\n".format(scan_count))
            
def extractCal(file):
     # extract calibration date
    rawFile = RawFileReaderAdapter.FileFactory(file)
                
    rawFile.SelectInstrument(Device.MS, 1)
    cal_date = "NA"
    for i, header in enumerate(rawFile.GetTuneDataHeaderInformation()):
        if header.Label == "IsolationCalibration":
            cal_date = rawFile.GetTuneDataValues(0, True).Values[i]
            break
        
    return cal_date   
            
def get_clean_frags(scan):
    ambig_frags = set()
    clean_frags = set()
    # get clean fragments
    for i, annot_list in enumerate(scan.annotations):
        if scan.mask[i] != 0: continue
        if len(annot_list.entries) == 1:
            annot = annot_list.entries[0]
            annot_name = annot.getName()
            if annot_name not in ambig_frags:
                #if annot.length >= 4 or annot.getType() == "p":
                    clean_frags.add(annot_name)
        elif len(annot_list.entries) > 1:
            for annot in annot_list.entries:
                annot_name = annot.getName()
                ambig_frags.add(annot_name)
                if annot_name in clean_frags:
                    clean_frags.remove(annot_name)
    return clean_frags

# skips if no isotopes are observed
def get_observed_isotopes(scan, frags, max_iso):
    frag2isotopes = defaultdict(lambda: np.zeros(max_iso+1))
    frag2annot = dict()
    for i, annot_list in enumerate(scan.annotations):
        if len(annot_list.entries) == 1:
            annot = annot_list.entries[0]
            annot_name = annot.getName()
            if annot_name not in frags: continue
            
            # Fix: Check if isotope is None before comparison
            if annot.isotope is None:
                continue  # Skip annotations without isotope information
            if annot.isotope > max_iso: 
                continue
                
            frag2isotopes[annot_name][annot.isotope] = scan.spectrum[i].getIntensity()
            frag2annot[annot_name] = annot
    return frag2isotopes, frag2annot

def get_precursor_dist(scan, max_iso):
    pep_formula = scan.peptide.getFormula()
    pep_iso_gen = oms.CoarseIsotopePatternGenerator(1+max_iso)
    try:
        pep_iso_dist = pep_formula.getIsotopeDistribution(pep_iso_gen)
        return np.array([peak.getIntensity() for peak in pep_iso_dist.getContainer()])
    except Exception as e:
        print("Error calculating precursor isotope distribution: " + str(e))
        return None
    
def get_center_isotope(scan, min_iso, max_iso):
    best_diff = 1000
    best_iso = min_iso
    
    for iso in range(min_iso, max_iso+1):
        diff = abs((scan.metaData.monoMz + ((oms.Constants.C13C12_MASSDIFF_U * iso) / scan.metaData.z)) - scan.metaData.isoCenter)
        if diff < best_diff:
            best_diff = diff
            best_iso = iso

    return best_iso
            
def fit_scan(scan, cal_date, outfile):
    global zero_intensity_count
    
    # get isotope range
    max_iso = scan.getMaxIsotope()
    min_iso = scan.getMinIsotope()
    center_iso = get_center_isotope(scan, min_iso, max_iso)
    #if scan.metaData.z < 2 or scan.metaData.z > 3: return
    if scan.metaData.z > 2: 
        max_iso += 2
        min_iso = max(0, min_iso-2)
    else:
        max_iso += 1
        min_iso = max(0, min_iso-1)
    
    # get clean fragments
    clean_frags = get_clean_frags(scan)
    if len(clean_frags) == 0: return
    
    frag2isotopes_init, frag2annot = get_observed_isotopes(scan, clean_frags, max_iso)
    
    # get the top X% abundant fragments
    frag_sums_init = [(frag, sum(frag2isotopes_init[frag])) for frag in frag2isotopes_init]
    frag_sums_init = sorted(frag_sums_init, key=lambda tup: -tup[1])
    
    # Check if we have any fragments at all
    if len(frag_sums_init) == 0:
        return None
    
    total = sum([frag[1] for frag in frag_sums_init])
    prefix_sums = [sum([frag_sums_init[j][1] for j in range(0,i+1)])/total for i in range(len(frag_sums_init))]    
    last_index = bisect.bisect_left(prefix_sums, 0.25) + 1
    
    # Ensure last_index doesn't exceed the length of frag_sums_init
    last_index = min(last_index, len(frag_sums_init))
    
    frag2isotopes = dict()
    frag_sums = []
    
    for i in range(last_index):
        (frag, frag_sum) = frag_sums_init[i]
        frag2isotopes_init[frag] /= frag_sum
        
        annot = frag2annot[frag]
        if annot.length >= 4 or annot.getType() == "p":
            frag2isotopes[frag] = frag2isotopes_init[frag]
            frag_sums.append(frag_sums_init[i])
        
    last_index = len(frag2isotopes)
    if last_index == 0: return

    # build matrix
    num_iso = (max_iso - min_iso) + 1
    A = np.zeros((last_index * (max_iso+1), num_iso))
    b = np.zeros(last_index * (max_iso+1))

    # fill b
    k = 0
    for i in range(last_index):
        for j in range(max_iso + 1):
            b[k] = frag2isotopes[frag_sums[i][0]][j]
            k += 1

    # fill A with error handling
    valid_frags = []
    for i in range(last_index):
        frag = frag_sums[i][0]
        annot = frag2annot[frag]
        frag_valid = True
        
        for iso in range(min_iso, max_iso + 1):
            # compute frag isotope distribution
            iso2eff = {iso : 1}
            try:
                iso_dist = annot.getTheoreticalIsotopeDistribution(scan.peptide, iso2eff)
                iso_dist /= np.sum(iso_dist)
                iso_dist *= frag_sums[i][1]
            except Exception as e:
                print("Error calculating fragment isotope distribution for " + str(frag) + ": " + str(e))
                frag_valid = False
                break
            
            for k, prob in enumerate(iso_dist):
                A[i * (max_iso+1) + k, iso-min_iso] = prob
        
        if frag_valid:
            valid_frags.append(i)
    
    # Check if we have any valid fragments left
    if len(valid_frags) == 0:
        print("No valid fragments found for isotope distribution calculation")
        return
    
    # If some fragments failed, rebuild matrices with only valid fragments
    if len(valid_frags) != last_index:
        print("Rebuilding matrices with " + str(len(valid_frags)) + " valid fragments out of " + str(last_index))
        
        # Rebuild A and b with only valid fragments
        A_new = np.zeros((len(valid_frags) * (max_iso+1), num_iso))
        b_new = np.zeros(len(valid_frags) * (max_iso+1))
        
        # Fill b_new
        k = 0
        for i_new, i_old in enumerate(valid_frags):
            for j in range(max_iso + 1):
                b_new[k] = frag2isotopes[frag_sums[i_old][0]][j]
                k += 1
        
        # Fill A_new
        for i_new, i_old in enumerate(valid_frags):
            frag = frag_sums[i_old][0]
            annot = frag2annot[frag]
            
            for iso in range(min_iso, max_iso + 1):
                iso2eff = {iso : 1}
                try:
                    iso_dist = annot.getTheoreticalIsotopeDistribution(scan.peptide, iso2eff)
                    iso_dist /= np.sum(iso_dist)
                    iso_dist *= frag_sums[i_old][1]
                    
                    for k, prob in enumerate(iso_dist):
                        A_new[i_new * (max_iso+1) + k, iso-min_iso] = prob
                except Exception as e:
                    print("Error in matrix rebuild for " + str(frag) + ": " + str(e))
                    return
        
        A = A_new
        b = b_new
    
    # Solve the system with error handling
    try:
        x = nnls(A, b, maxiter=1000)[0]
    except Exception as e:
        print("Error in NNLS solver: " + str(e))
        return
    
    # Get theoretical distribution with error handling
    x_theo = get_precursor_dist(scan, max_iso)
    if x_theo is None:
        print("Failed to calculate theoretical precursor distribution")
        return
    
    # Check if center isotope has valid intensity
    if center_iso-min_iso < 0 or center_iso-min_iso >= x.shape[0]:
        print("Center isotope index out of range")
        return
        
    if x[center_iso-min_iso] == 0:
        zero_intensity_count += 1
        return
    
    # Check if theoretical distribution is valid
    if center_iso-min_iso >= x_theo.shape[0]:
        print("Center isotope index out of range for theoretical distribution")
        return
        
    if x_theo[center_iso-min_iso] == 0:
        print("Theoretical center isotope has zero intensity")
        return
    
    # Output results
    for i in range(0, x.shape[0]):
        if i >= x_theo.shape[0]:
            break
            
        ratio_theo = x_theo[i] / x_theo[center_iso-min_iso]
        if ratio_theo <= 0.25 or ratio_theo >= 4: continue
        
        ratio = x[i] / x[center_iso-min_iso]
        efficiency = ratio / ratio_theo
        
        try:
            outfile.write("\t".join([str(scan.fileMetaData.created_date),
                                     str(scan.metaData.isoCenter), 
                                     str(scan.metaData.z),
                                     str(cal_date),
                                     str((scan.metaData.monoMz + (((oms.Constants.C13C12_MASSDIFF_U * i) + min_iso) / scan.metaData.z)) - scan.metaData.isoCenter),
                                     str(efficiency)]))
            outfile.write("\n")
        except Exception as e:
            print("Error writing output: " + str(e))
            continue
    
    return True

# Run the main processing
processFile(args.msp_path, args.raw_path)