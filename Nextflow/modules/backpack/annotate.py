#!/usr/bin/env python3
import sys
import os
import pandas as pd
import argparse
import csv
import clr
import re as re
import pyopenms as oms
import utils
import raw_utils
import msp
import annotator
import yaml
from annotation import annotation_list
from pathlib import Path
from scipy import interpolate
import numpy as np
import matplotlib.pyplot as plt

clr.AddReference("System")

from System import *
from System.Collections.Generic import *

clr.AddReference(os.path.normpath("/RawFileReader/Libs/Net471/ThermoFisher.CommonCore.Data.dll"))
clr.AddReference(os.path.normpath("/RawFileReader/Libs/Net471/ThermoFisher.CommonCore.RawFileReader.dll"))

from ThermoFisher.CommonCore.RawFileReader import RawFileReaderAdapter
from ThermoFisher.CommonCore.Data.Business import Device, GenericDataTypes, SampleType, Scan
from ThermoFisher.CommonCore.Data.FilterEnums import IonizationModeType, MSOrderType
from ThermoFisher.CommonCore.Data.Interfaces import IScanEventBase, IScanFilter

parser = argparse.ArgumentParser(
                    prog='MSFragger Annotate',
                    description='Annotate filtered MSFragger results with enhanced phosphate loss support')
parser.add_argument("msfragger_results")  # Pre-filtered MSFragger results
parser.add_argument("raw_path")
parser.add_argument("out_path")
parser.add_argument("--ppm_tol", default=20, type=float)
parser.add_argument("--analyzer", default="FTMS")
parser.add_argument("--reaction", default="hcd")
parser.add_argument("--polarity", default="+", type=str)
parser.add_argument("--min_z", default=1, type=int)
parser.add_argument("--max_z", default=8, type=int)
parser.add_argument("--min_purity", default=0.95, type=float)
parser.add_argument("--min_iso_cs", default=0.99, type=float)
parser.add_argument("--min_iso_target_int", default=0.8, type=float)
parser.add_argument("--quad", type=str)
parser.add_argument("--config", default="config/annotator.yaml", type=str, help="Path to annotator configuration file")
parser.add_argument("--enable_phosphate", default=True, type=bool, help="Enable enhanced phosphate loss annotation")
parser.add_argument("--max_phospho_per_fragment", default=5, type=int, help="Maximum phosphorylation sites to consider per fragment")
parser.add_argument("--report_calibration", action='store_true', 
                   help="Report calibration status and continue with annotation")
args = parser.parse_args()

#################################################################################
# Load configuration file with enhanced settings
config_path = os.path.join(os.path.dirname(__file__), args.config)
with open(config_path, 'r') as stream:
    annot_config = yaml.safe_load(stream)

# Add command-line overrides for phosphate settings
if 'phosphate_settings' not in annot_config:
    annot_config['phosphate_settings'] = {}

annot_config['phosphate_settings']['enabled'] = args.enable_phosphate
annot_config['phosphate_settings']['max_phospho_per_fragment'] = args.max_phospho_per_fragment

print("Annotation Configuration:")
print("  Immonium ions: {}".format(annot_config.get('immonium_ions', False)))
print("  Neutral losses: {}".format(annot_config.get('NLs', False)))
print("  Precursor ions: {}".format(annot_config.get('precursor_ions', False)))
print("  Internal ions: {}".format(annot_config.get('internal_ions', False)))
print("  Enhanced phosphate losses: {}".format(annot_config['phosphate_settings']['enabled']))
print("  Max phospho sites per fragment: {}".format(annot_config['phosphate_settings']['max_phospho_per_fragment']))

#################################################################################

# Read pre-filtered MSFragger results
#data = pd.read_csv(args.msfragger_results, sep="\t")

# Function to validate if CSV was parsed correctly
def is_valid_parsing(data):
    return (data.shape[1] >= 10 and 
            'Spectrum' in data.columns and 
            'PeptideModSeq' in data.columns)

# Try comma first
print("Attempting to read as comma-separated file...")
data = pd.read_csv(args.msfragger_results, sep=",", engine='python')
print("Initial read complete. Shape: {}".format(data.shape))

if not is_valid_parsing(data):
    print("Comma-separated parsing failed. Trying tab-separated...")
    data = pd.read_csv(args.msfragger_results, sep="\t", engine='python')
    print("Tab-separated read complete. Shape: {}".format(data.shape))
    
    if not is_valid_parsing(data):
        print("ERROR: Both comma and tab parsing failed!")
        print("Available columns: {}".format(list(data.columns)))
        print("File may have unusual format. Please check manually.")
        sys.exit(1)
    else:
        print("Successfully loaded as tab-separated file")
else:
    print("Successfully loaded as comma-separated file")

print("Input data shape:", data.shape)
print(data.head(10))

print("Input data:", len(data.index))

#################################################################################
rawFile = RawFileReaderAdapter.FileFactory(args.raw_path)

print('Raw file:', args.raw_path)
rawFile.SelectInstrument(Device.MS, 1)
rawFileMetaData = raw_utils.getFileMetaData(rawFile)

# Add calibration check logic
iso_cal_date = raw_utils.extractIsoCal(rawFile)
calibration_available = iso_cal_date != "NA"

print("Calibration check for {}: {}".format(args.raw_path, 
      "AVAILABLE" if calibration_available else "NOT_AVAILABLE"))
print("Calibration date: {}".format(iso_cal_date))

# If reporting calibration, write the status to a special output file but continue processing
if args.report_calibration:
    base_name = Path(os.path.basename(args.raw_path)).resolve().stem
    with open(os.path.join(args.out_path, base_name + "_calibration_status.txt"), "w") as cal_file:
        cal_file.write("CALIBRATION_FOUND" if calibration_available else "NO_CALIBRATION")
    print("Calibration status written to file, continuing with annotation...")


print("Instrument: {}, ID: {}, Date: {}".format(rawFileMetaData.model, rawFileMetaData.instrument_id, rawFileMetaData.created_date))

# Initialize quad model variable and determine if quad correction will be used
quad_model = None
using_quad_correction = False

if args.quad:
    try:
        quad_models = pd.read_csv(args.quad, sep="\t")
        iso_cal_date = raw_utils.extractIsoCal(rawFile)
        
        matches = quad_models[quad_models.cal == iso_cal_date]
        
        if len(matches) > 0:
            quad_model = matches.iloc[0]
            using_quad_correction = True
            print("Using quad model for calibration date:", iso_cal_date)
        else:
            print("No quad model found for calibration date {}".format(iso_cal_date))
            print("Proceeding without quad model correction")
            
    except Exception as e:
        print("Error processing quad model: {}".format(e))
        print("Proceeding without quad model correction")

# Determine output filename based on whether quad correction is used
base_name = Path(os.path.basename(args.raw_path)).resolve().stem
if using_quad_correction:
    output_filename = base_name + "_reannotated.msp"
else:
    output_filename = base_name + ".msp"

# Initialize annotator with enhanced capabilities
annotator_instance = annotator.annotator()
processed_spectra = 0
phosphorylated_spectra = 0

with open(os.path.join(args.out_path, output_filename), "w") as outfile:
    num_processed = 0
    
    for index, row in data.iterrows():
        try:
            # Extract scan number from Spectrum column (assuming format similar to Sage)
            scan_id = int(row["Spectrum"].split(".")[1])
            
            # Get the scan filter for this scan number
            scanFilter = IScanFilter(rawFile.GetFilterForScanNumber(scan_id))

            # Get the scan event for this scan number
            scanEvent = IScanEventBase(rawFile.GetScanEventForScanNumber(scan_id))
            
            # Get the ionizationMode, MS2 precursor mass, collision energy, and isolation width for each scan
            # Use PeptideModSeq from MSFragger results
            peptide = utils.pepFromSage(row["PeptideModSeq"])  # You'll need to implement this function
            scan_metaData = raw_utils.getMS2ScanMetaData(rawFile, scan_id, scanEvent, scanFilter, peptide, args.ppm_tol, quad_model=quad_model)
            
            if scan_metaData is None: 
                print("Scan {}: no metadata".format(scan_id))
                continue
            if scan_metaData.reactionType != args.reaction: 
                print("Scan {}: wrong reaction ({} != {})".format(scan_id, scan_metaData.reactionType, args.reaction))
                continue
            if scan_metaData.analyzer != args.analyzer: 
                print("Scan {}: wrong analyzer ({} != {})".format(scan_id, scan_metaData.analyzer, args.analyzer))
                continue
            if scan_metaData.z < args.min_z or scan_metaData.z > args.max_z: 
                print("Scan {}: wrong charge ({})".format(scan_id, scan_metaData.z))
                continue
            if scan_metaData.purity < args.min_purity: 
                print("Scan {}: unpure ({:.3f})".format(scan_id, scan_metaData.purity))
                continue
            if scan_metaData.isoFit < args.min_iso_cs: 
                print("Scan {}: bad iso fit ({:.3f})".format(scan_id, scan_metaData.isoFit))
                continue
            if scan_metaData.isoTargInt < args.min_iso_target_int: 
                print("Scan {}: bad iso target ({:.3f})".format(scan_id, scan_metaData.isoTargInt))
                continue
            if scan_metaData.polarity != args.polarity: 
                print("Scan {}: wrong polarity ({} != {})".format(scan_id, scan_metaData.polarity, args.polarity))
                continue
            
            num_processed += 1
            print("Processing scan {} (#{})" .format(scan_id, num_processed))
            
            # Check if peptide is phosphorylated
            phospho_count = annotator_instance.getPhosphateCount(peptide)
            if phospho_count > 0:
                phosphorylated_spectra += 1
                print("  -> Phosphorylated peptide detected: {} phospho sites".format(phospho_count))
            
            spectrum = oms.MSSpectrum()
            centroidStream = rawFile.GetCentroidStream(scan_id, False)
            spectrum.set_peaks([centroidStream.Masses, centroidStream.Intensities])
            annotations = [annotation_list([]) for i in range(spectrum.size())]
            masks = ["?" for i in range(spectrum.size())]
            name = msp.createMSPName(row["PeptideModSeq"], scan_metaData)
            
            scan = msp.scan(name, peptide, rawFileMetaData, scan_metaData, spectrum, annotations, masks)
            
            # First annotation pass
            scan = annotator_instance.annotateScan(scan, error_tol=args.ppm_tol, count_matches=False, config=annot_config)
            
            # Calibration step
            scan = annotator_instance.calibrateSpectrumOLS(scan, args.ppm_tol)
            
            # Clear annotations and re-annotate with calibrated spectrum
            scan.clearAnnotations()
            scan.clearTempMask()
            
            # Final annotation pass with match counting
            scan = annotator_instance.annotateScan(scan, error_tol=args.ppm_tol, count_matches=True, config=annot_config)

            # Write the annotated scan
            scan.writeScan(outfile)
            
        except Exception as e:
            print("Error processing scan {}: {}".format(scan_id, e))
            continue
        
print("\nProcessing Summary:")
print("  Total spectra processed: {}".format(num_processed))
print("  Phosphorylated spectra: {}".format(phosphorylated_spectra))
print("  Quad correction used: {}".format("Yes" if using_quad_correction else "No"))
print("  Raw file: {}".format(args.raw_path))
print("  Output file: {}".format(os.path.join(args.out_path, output_filename)))

# Print annotation statistics if available
if hasattr(annotator_instance, 'match2stats') and annotator_instance.match2stats:
    print("\nAnnotation Statistics:")
    phosphate_annotations = {k: v for k, v in annotator_instance.match2stats.items() if 'HPO' in k}
    if phosphate_annotations:
        print("  Phosphate-related annotations:")
        for annotation_type, (matches, total) in phosphate_annotations.items():
            if total > 0:
                success_rate = (matches / total) * 100
                print("    {}: {}/{} ({:.1f}%)".format(annotation_type, matches, total, success_rate))
    
    # Show top annotation types
    top_annotations = sorted(annotator_instance.match2stats.items(), 
                           key=lambda x: x[1][0] if x[1][1] > 0 else 0, reverse=True)[:10]
    print("  Top annotation types:")
    for annotation_type, (matches, total) in top_annotations:
        if total > 0:
            success_rate = (matches / total) * 100
            print("    {}: {}/{} ({:.1f}%)".format(annotation_type, matches, total, success_rate))