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
                    description='Annotate filtered MSFragger results')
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
args = parser.parse_args()

#################################################################################
with open(os.path.join(os.path.dirname(__file__), "config/annotator.yaml"), 'r') as stream:
    annot_config = yaml.safe_load(stream)

#################################################################################

# Read pre-filtered MSFragger results
data = pd.read_csv(args.msfragger_results, sep=",")

print(data.head(10))

print("Input data:", len(data.index))

#################################################################################
rawFile = RawFileReaderAdapter.FileFactory(args.raw_path)

print('raw file:', args.raw_path)
rawFile.SelectInstrument(Device.MS, 1)
rawFileMetaData = raw_utils.getFileMetaData(rawFile)

print(rawFileMetaData.model, rawFileMetaData.instrument_id, rawFileMetaData.created_date)

if args.quad:
    quad_models = pd.read_csv(args.quad, sep="\t")
    iso_cal_date = raw_utils.extractIsoCal(rawFile)
    quad_model = quad_models[quad_models.cal == iso_cal_date].iloc[0]
    print("quad:", quad_model)
else:
    quad_model = None

annotator = annotator.annotator()
with open(os.path.join(args.out_path, Path(os.path.basename(args.raw_path)).resolve().stem + ".msp"), "w") as outfile:
    num_processed = 0
    for index, row in data.iterrows():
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
            print(scan_id, "no meta data")
            continue
        if scan_metaData.reactionType != args.reaction: 
            print(scan_id, "wrong reaction")
            continue
        if scan_metaData.analyzer != args.analyzer: 
            print(scan_id, "wrong analyzer", scan_metaData.analyzer)
            continue
        if scan_metaData.z < args.min_z or scan_metaData.z > args.max_z: 
            print(scan_id, "wrong charge")
            continue
        if scan_metaData.purity < args.min_purity: 
            print(scan_id, "unpure", scan_metaData.purity)
            continue
        if scan_metaData.isoFit < args.min_iso_cs: 
            print(scan_id, "bad iso fit")
            continue
        if scan_metaData.isoTargInt < args.min_iso_target_int: 
            print(scan_id, "bad iso target")
            continue
        if scan_metaData.polarity != args.polarity: 
            print(scan_id, "wrong polarity")
            continue
        
        num_processed += 1
        print("Processing", scan_id)
        
        spectrum = oms.MSSpectrum()
        centroidStream = rawFile.GetCentroidStream(scan_id, False)
        spectrum.set_peaks([centroidStream.Masses, centroidStream.Intensities])
        annotations = [annotation_list([]) for i in range(spectrum.size())]
        masks = ["?" for i in range(spectrum.size())]
        name = msp.createMSPName(row["PeptideModSeq"], scan_metaData)
        
        scan = msp.scan(name, peptide, rawFileMetaData, scan_metaData, spectrum, annotations, masks)
        
        scan = annotator.annotateScan(scan, error_tol=20.0, count_matches=False, config=annot_config)
        scan = annotator.calibrateSpectrumOLS(scan, 20.0)
        scan.clearAnnotations()
        scan.clearTempMask()
        scan = annotator.annotateScan(scan, error_tol=20.0, count_matches=True, config=annot_config)

        scan.writeScan(outfile)
        
print("Processed spectra:", num_processed, args.raw_path)

