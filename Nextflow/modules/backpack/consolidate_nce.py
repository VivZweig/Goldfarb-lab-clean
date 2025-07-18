import os
import sys
import pandas as pd

frames = []
input_dir = sys.argv[1]
out_path = sys.argv[2]

# Process all .NCE files directly from the input directory
for filename in os.listdir(input_dir):
    if filename.endswith('.NCE') and "ETD" not in filename:
        file_path = os.path.join(input_dir, filename)
        print("Processing: {}".format(file_path))
        if os.path.exists(file_path):
            # Read with header=0 to use first row as column names, not data
            frames.append(pd.read_csv(file_path, sep="\t", header=0))
        else:
            print("MISSING!!", filename)

if not frames:
    print("No NCE files found!")
    sys.exit(1)
        
# Concatenate frames - they already have proper column names from headers
NCE_align_data = pd.concat(frames, ignore_index=True)

# Debug: Check the actual columns after reading with headers
print("Columns after reading with headers:", NCE_align_data.columns.tolist())
print("Shape:", NCE_align_data.shape)
print("First few rows:")
print(NCE_align_data.head())

# Debug: print column info and sample data
print("Final columns:", NCE_align_data.columns.tolist())
print("Shape:", NCE_align_data.shape)
print("Sample data:")
print(NCE_align_data.head())
print("Data types:")
print(NCE_align_data.dtypes)

# Handle missing offset values - if all are NA, create dummy offsets for processing
if NCE_align_data['offset'].isna().all():
    print("Warning: All offset values are NA, creating dummy offsets of 0")
    NCE_align_data['offset'] = 0.0

# Convert date columns - handle 'NA' strings
NCE_align_data['cal_date'] = pd.to_datetime(NCE_align_data['cal_date'], errors='coerce')
NCE_align_data['created_date'] = pd.to_datetime(NCE_align_data['created_date'], errors='coerce')

NCE_align_data = NCE_align_data.sort_values(by=['created_date'])

###################
# Smoothing - only if we have valid offset data and valid dates
if not NCE_align_data['offset'].isna().all() and not NCE_align_data['created_date'].isna().all():
    print("Performing smoothing on offset data...")
    try:
        smoothed_data = NCE_align_data.groupby(['cal_date', 'instrument_id', 'NCE'])[['offset', 'created_date']].apply(lambda x: x.rolling('12h', min_periods=1, center=True, on='created_date').mean()).reset_index()
        
        print("Smoothed data columns:", smoothed_data.columns.tolist())
        print("Smoothed data shape:", smoothed_data.shape)
        print("Smoothed data sample:")
        print(smoothed_data.head())
        
        if 'offset' in smoothed_data.columns:
            smoothed_data['offset_aligned'] = smoothed_data['offset']
            if 'level_3' in smoothed_data.columns:
                smoothed_data.drop(['offset', 'level_3'], axis=1, inplace=True)
            else:
                smoothed_data.drop(['offset'], axis=1, inplace=True)
        else:
            print("Warning: offset column missing from smoothed data, skipping smoothing")
            NCE_align_data['offset_aligned'] = NCE_align_data['offset']
            smoothed_data = None
        
        ################
        # Merge smoothed data back only if smoothing worked
        if smoothed_data is not None and 'offset_aligned' in smoothed_data.columns:
            smoothed_data = smoothed_data.set_index(['instrument_id', 'NCE', 'cal_date', 'created_date'])
            NCE_align_data = NCE_align_data.set_index(['instrument_id', 'NCE', 'cal_date', 'created_date'])
            
            NCE_align_data = pd.concat([NCE_align_data, smoothed_data], axis=1, join="inner")
            
            NCE_align_data.reset_index(inplace=True)
            
            ## Impute by NCE + cal date
            s = (pd.merge_asof(
                     NCE_align_data.sort_values('created_date').reset_index(),            # Full Data Frame
                     NCE_align_data.sort_values('created_date').dropna(subset=['offset_aligned']), # Subset with valid scores
                     by=['instrument_id','cal_date','NCE'],                                         # Only within `'cn'` group
                     on='created_date', direction='nearest'                   # Match closest date 
                              )
                   .set_index('index')
                   .offset_aligned_y)
            
            NCE_align_data['offset_aligned'] = NCE_align_data['offset_aligned'].fillna(s, downcast='infer')
            
            ## Impute by cal date
            NCE_align_summarized = NCE_align_data.groupby(['cal_date', 'instrument_id'])['offset_aligned'].mean().reset_index()
            
            s = (pd.merge_asof(
                     NCE_align_data.sort_values('cal_date').reset_index(),            # Full Data Frame
                     NCE_align_summarized.sort_values('cal_date').dropna(subset=['offset_aligned']), # Subset with valid scores
                     by=['instrument_id','cal_date'],                                         # Only within `'cn'` group
                     on='cal_date', direction='nearest'                   # Match closest date 
                              )
                   .set_index('index')
                   .offset_aligned_y)
            
            NCE_align_data['offset_aligned'] = NCE_align_data['offset_aligned'].fillna(s, downcast='infer')
        else:
            # If smoothing failed, just use the original offset values
            print("Using original offset values without smoothing")
            NCE_align_data['offset_aligned'] = NCE_align_data['offset']
    except Exception as e:
        print("Error during smoothing: {}".format(str(e)))
        print("Using original offset values without smoothing")
        NCE_align_data['offset_aligned'] = NCE_align_data['offset']
else:
    # If all offsets are NA or dates are invalid, just add a dummy offset_aligned column
    print("Skipping smoothing and imputation due to NA offset values or invalid dates")
    NCE_align_data['offset_aligned'] = NCE_align_data['offset']

NCE_align_data.to_csv(out_path, sep="\t", index=False)