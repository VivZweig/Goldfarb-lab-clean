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

parser = argparse.ArgumentParser(
                    prog='MSP Deisotoper',
                    description='Deisotoper msp files')
parser.add_argument("msp_path")
parser.add_argument("out_path")
args = parser.parse_args()

# Check if out_path is a directory or a file
if os.path.isdir(args.out_path) or args.out_path.endswith('/'):
    # If it's a directory, make sure it exists
    if not os.path.exists(args.out_path): 
        os.makedirs(args.out_path)
    use_directory = True
else:
    # If it's a file path, make sure the parent directory exists
    parent_dir = os.path.dirname(args.out_path)
    if parent_dir and not os.path.exists(parent_dir):
        os.makedirs(parent_dir)
    use_directory = False

def processFile(file, write_unannotated):
    filename = file.split('/')[-1]
    print(filename)
    
    # Determine output file path
    if use_directory:
        outfile_path = os.path.join(args.out_path, filename + ".deisotoped")
    else:
        outfile_path = args.out_path
    
    with open(outfile_path, 'w') as outfile:
        for i, scan in enumerate(msp.read_msp_file(file)):
            if i > 0 and i % 10000 == 0: print(i)
            
            if scan.getAnnotatedBasePeakIntensity() <= 0: continue
            
            try:
                scan = deisotope(scan)
                scan.writeScan(outfile, write_unannotated, int_prec=5)
            except Exception as e:
                print("Error processing scan " + str(i) + ": " + str(e))
                continue

def deisotope(scan):
    #scan.normalizeToBasePeak()
    #scan.normalizeToTotalAnnotated()
    #scan.normalizeToTotal()
    scan.normalizeToTotalAnnotated(doLOD = True)
    # create dictionary of base_ion2isotopes_index (observed)
    mzs = []
    intensities = []
    annotations = []
    masks = []
    
    base_ion2isotope = defaultdict(list)
    name2annot = dict()
    ambig_annots = set()
    ambig_peaks = []
    ambig_annot_group = []

    for i, annot_list in enumerate(scan.annotations):
        if annot_list.annotationString() == "?":
            mzs.append(scan.spectrum[i].getMZ())
            intensities.append(scan.spectrum[i].getIntensity())
            annotations.append(annotation.annotation_list([]))
            masks.append(0)
        else:
            for annot in annot_list.entries:    
                base_ion2isotope[annot.getName()].append([annot.isotope, scan.spectrum[i].getIntensity()])
                annot.isotope=0
                if annot.getName() not in name2annot:
                    name2annot[annot.getName()] = annot
            if len(annot_list.entries) > 1:
                ambig_peaks.append([scan.spectrum[i].getMZ(), scan.spectrum[i].getIntensity()])
                
                found_ambig_group_indices = set()
                for annot in annot_list.entries:
                    annot_name = annot.getName()
                    ambig_annots.add(annot_name)
                
                    # check if already present in an ambig_annot_group
                    for index, ambig_group in enumerate(ambig_annot_group):
                        if annot_name in ambig_group:
                            found_ambig_group_indices.add(index)
                            
                
                
                # make a new group
                if len(found_ambig_group_indices) == 0:
                    ambig_annot_group.append(set([annot.getName() for annot in annot_list.entries]))
                
                # add to existing group
                elif len(found_ambig_group_indices) == 1:
                    index = list(found_ambig_group_indices)[0]
                    for annot in annot_list.entries:
                        ambig_annot_group[index].add(annot.getName())
                
                # merge multiple groups and then add
                else:
                    new_group = set()
                    for index in found_ambig_group_indices:
                        for annot_name in ambig_annot_group[index]:
                            new_group.add(annot_name)
                    ambig_annot_group = [x for i, x in enumerate(ambig_annot_group) if i not in found_ambig_group_indices]
                    ambig_annot_group.append(new_group)
                    


    for base_ion in base_ion2isotope:
        annot = name2annot[base_ion]
        if base_ion not in ambig_annots:
            if base_ion2isotope[base_ion][0][1] <= 0: # masked outside scan range
                mzs.append(annot.getMZ(scan.peptide))
                intensities.append(base_ion2isotope[base_ion][0][1])
                annotations.append(annotation.annotation_list([annot]))
                masks.append(1)
            #if len(base_ion2isotope[base_ion]) == 1:
            #    mzs.append(annot.getMZ(scan.peptide))
            #    intensities.append(base_ion2isotope[base_ion][0][1])
            #    annotations.append(annotation.annotation_list([annot]))
            #    if base_ion2isotope[base_ion][0][1] > 0: # no deisotoping necessary
            #        masks.append(0)
            #    else:
            #        masks.append(1) # this was masked outside the scan range already
            else:
                try:
                    iso_dist = annot.getTheoreticalIsotopeDistribution(scan.peptide, scan.metaData.iso2eff)
                    observed_dist = np.zeros(len(iso_dist))
                    theo_dist = np.zeros(len(iso_dist))
                    percent_theo_observed = 0.0
                    for iso, prob in enumerate(iso_dist):
                        theo_dist[iso] = prob
                        for isotope_match in base_ion2isotope[base_ion]:
                            if isotope_match[0] == iso:
                                observed_dist[iso] = isotope_match[1]
                                percent_theo_observed += theo_dist[iso]
                    
                    if observed_dist.sum() == 0:
                        print("Warning: Zero intensity for " + str(base_ion) + " in scan " + str(scan.metaData.scanID))
                        continue
                    
                    if np.linalg.norm(observed_dist) == 0 or np.linalg.norm(theo_dist) == 0:
                        print("Warning: Zero norm for " + str(base_ion) + " in scan " + str(scan.metaData.scanID))
                        sim = 0
                    else:
                        sim = (observed_dist*theo_dist).sum() / np.linalg.norm(observed_dist) / np.linalg.norm(theo_dist)
                    
                    mzs.append(annot.getMZ(scan.peptide))
                    intensities.append(observed_dist.sum())
                    annotations.append(annotation.annotation_list([annot]))
                    
                    sim_threshold = 0.9 + (min(1, (observed_dist*theo_dist).sum() / 0.2) * 0.05)
                    
                    #print(percent_theo_observed, sim, sim_threshold)
                    
                    if sim >= sim_threshold:
                        masks.append(0)
                    else:
                        masks.append(2)
                        
                except Exception as e:
                    print("Error calculating isotope distribution for " + str(base_ion) + ": " + str(e))
                    continue
        else:
            # if ambiguous, then sum up all the isotopes and give it a bad isotope mask so that we use it as a maximum intensity constraint
            #totat_int = sum([isotope_match[1] for isotope_match in base_ion2isotope[base_ion]])
            #mzs.append(annot.getMZ(scan.peptide))
            #intensities.append(totat_int)
            #annotations.append(annotation.annotation_list([annot]))
            #masks.append("2")
            
            
            # UNCOMMENT FOR ALTIMETER
            # ambiguous ion group, but the peak itself was clean. Add it as ambiguous
            #mzs.append(annot.getMZ(scan.peptide))
            #intensities.append(base_ion2isotope[base_ion][0][1])
            #annotations.append(annotation.annotation_list([annot]))
            #masks.append(3)
            continue
        
    # FOR NCE CALIBRATION ONLY
    for ambig_group in ambig_annot_group:
        masks.append(5)
        mzs.append(name2annot[list(ambig_group)[0]].getMZ(scan.peptide))
        annotations.append(annotation.annotation_list([name2annot[name] for name in ambig_group]))

        peak_indices = set()
        
        for i, annot_list in enumerate(scan.annotations):
            for annot in annot_list.entries:
                for annot_name in ambig_group:
                    if annot_name == annot.getName():
                        peak_indices.add(i)
                        break
                    
        intensity = sum(scan.spectrum[i].getIntensity() for i in peak_indices)
        intensities.append(intensity)
        

    #for [mz, intensity] in ambig_peaks:
    #    mzs.append(mz)
    #    intensities.append(intensity)
    #    annotations.append(annotation.annotation_list([]))
    #    masks.append(3)

    scan.spectrum.set_peaks([mzs, intensities])
    scan.annotations = annotations
    scan.mask = masks
    

    return scan
 
processFile(args.msp_path, write_unannotated=False)