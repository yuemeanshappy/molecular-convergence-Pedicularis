# This script is used for process the csubst results after running csubst analyze.
# It can 
# summarize the statistics of each orthogroup into a csv file called cb_stats_all_{trait}.csv 
# select qualified orthogroups, which the fg_enrichment_factor is larger than 1, into another csv file called cb_stats_qualified_{trait}.csv
# and select qualified branch pairs of each qualified orthogroups, whose omegaCany2spe > 5 and OCNany2spe >2 into a csv file called {OG_ID}_arity_qualified_branch_pairs.csv

# To run this script,
# 1. python process_csubst_results_multi_traits.py -m orthogroup -i input_dir_of_all_orthogroups -o output_dir -f foreground file
# It will create two folders called 0.all_ogs and 1.qualified_ogs under the output_dir

# 2.python process_csubst_results_multi_traits.py  -m branch -i output_dir_from_above -o output_dir branch  -f foreground file
# It will generate the third folder called 1.qualified_branch_pairs
# within this, it will cretae a folder for each trait
import os
import argparse
from pathlib import Path
import pandas as pd
import csv

def process_orthogroups(input_dir, output_dir, foreground_df):
    # extract traits of interests (the first column is name)
    fg_traits = foreground_df.columns[1:].tolist()

    # Identify folders starting with "OG"
    input_path = Path(input_dir)
    folders = [file for file in input_path.iterdir() if file.is_dir() and file.name.startswith('OG')]
    
    print(f"Processing {len(folders)} orthogroup folders...")

    # setup temporary directory to avoid memory accumulation
    temp_dir = Path(output_dir) / "temp_stats"
    temp_dir.mkdir(parents=True, exist_ok=True)
    
    # open temporary file handles for each trait
    temp_files = {}
    temp_writers = {}
    for trait in fg_traits:
        headers = [
            'orthogroup_ID', 'arity', f'fg_enrichment_factor_{trait}',
            f'num_qualified_fg_{trait}', 'num_qualified_all',
            f'num_fg_{trait}', 'num_all', 'median_omegaCany2spe_all',
            f'median_omegaCany2spe_fg_{trait}', f'fg_qualified_percentage_{trait}'
        ]
        f = open(temp_dir / f"temp_{trait}.tsv", 'w', newline='')
        writer = csv.writer(f, delimiter='\t')
        writer.writerow(headers)
        temp_files[trait] = f
        temp_writers[trait] = writer

    # iterate each orthogroup folder ONCE
    for idx, folder in enumerate(folders):
        # Print progress every 500 files
        if idx % 500 == 0:
            print(f"Processing folder {idx}/{len(folders)}...")
        
        file_dir = folder / "csubst_w_s" / "csubst_cb_stats.tsv"
        if not file_dir.exists():
            continue
        
        try:
            with open(file_dir, mode='r', encoding='utf-8') as f:
                reader = csv.reader(f, delimiter='\t')
                raw_header = next(reader)
                
                # MANUALLY SIMULATE PANDAS RENAMING (e.g., num_all, num_all.1, num_all.2)
                counts = {}
                renamed_header = []
                for col in raw_header:
                    if col not in counts:
                        counts[col] = 0
                        renamed_header.append(col)
                    else:
                        counts[col] += 1
                        renamed_header.append(f"{col}.{counts[col]}")
                
                # Create a map of Renamed Column Name -> Index
                col_to_idx = {name: i for i, name in enumerate(renamed_header)}

                for row in reader:
                    # extract arity and handle suffix using your original logic
                    arity = int(row[col_to_idx['arity']])
                    suffix = f".{arity - 2}" if arity > 2 else ""
                    
                    # Extract common columns using your original naming guidance
                    # helper to safely get float
                    def get_f(col_name):
                        if col_name in col_to_idx:
                            val = row[col_to_idx[col_name]]
                            return float(val) if val else 0.0
                        return 0.0

                    num_all_val = get_f(f'num_all{suffix}')
                    num_qualified_all_val = get_f(f'num_qualified_all{suffix}')
                    median_omega_all = get_f('median_omegaCany2spe_all')
                    
                    # Process ALL traits
                    for fg_trait in fg_traits:
                        # Follow your original naming: suffix for counts, no suffix for median_omega
                        num_fg_val = get_f(f'num_fg_{fg_trait}{suffix}')
                        num_qualified_fg = get_f(f'num_qualified_fg_{fg_trait}{suffix}')
                        median_omega_fg = get_f(f'median_omegaCany2spe_fg_{fg_trait}')
                        
                        # Calculate enrichment factor
                        if num_fg_val == 0 or num_all_val == 0 or num_qualified_all_val == 0:
                            enrichment_factor = 0
                        else:
                            enrichment_factor = (num_qualified_fg / num_qualified_all_val) / (num_fg_val / num_all_val)
                        
                        # Calculate percentage
                        qualified_percentage = (num_qualified_fg / num_fg_val) if num_fg_val > 0 else 0
                        
                        # Write to temp file
                        temp_writers[fg_trait].writerow([
                            folder.name, arity, enrichment_factor,
                            num_qualified_fg, num_qualified_all_val,
                            num_fg_val, num_all_val,
                            median_omega_all, median_omega_fg,
                            qualified_percentage
                        ])
                        
        except Exception as e:
            # print(f"Error in {folder.name}: {e}") # Debugging
            continue
            
    # close all temporary file handles
    for f in temp_files.values():
        f.close()

    # process the temporary files into final csv files (same as previous logic)
    for fg_trait in fg_traits:
        temp_file_path = temp_dir / f"temp_{fg_trait}.tsv"
        if not temp_file_path.exists():
            continue
            
        summary_df = pd.read_csv(temp_file_path, delimiter='\t')

        output_subdir = os.path.join(output_dir, "0.all_ogs")
        os.makedirs(output_subdir, exist_ok=True)
        summary_df.to_csv(os.path.join(output_subdir, f"cb_stats_all_{fg_trait}.csv"), index=False)

        output_subdir_qual = os.path.join(output_dir, "1.qualified_ogs")
        os.makedirs(output_subdir_qual, exist_ok=True)
        
        enrich_col = f'fg_enrichment_factor_{fg_trait}'
        candidate_orthogroups_df = summary_df[summary_df[enrich_col] >= 1].sort_values(
            by=[enrich_col], ascending=[False]
        )
        candidate_orthogroups_df.to_csv(os.path.join(output_subdir_qual, f"cb_stats_qualified_{fg_trait}.csv"), index=False)
        
        temp_file_path.unlink()

    if temp_dir.exists():
        temp_dir.rmdir()

def process_branches(input_dir, output_dir, foreground_df):
    # This section remains optimized but maintains your original filtering logic
    fg_traits = foreground_df.columns[1:].tolist()

    for fg_trait in fg_traits:
        candidate_orthogroups_file = os.path.join(output_dir, "1.qualified_ogs", f"cb_stats_qualified_{fg_trait}.csv")
        if not os.path.exists(candidate_orthogroups_file):
            continue

        candidate_orthogroups_df = pd.read_csv(candidate_orthogroups_file)

        for _, row in candidate_orthogroups_df.iterrows():
            candidate_orthogroups_ID = row['orthogroup_ID']
            k = int(row['arity'])

            cb_file_dir = os.path.join(input_dir, candidate_orthogroups_ID, f"csubst_cb_{k}.tsv")
            if os.path.exists(cb_file_dir):
                branch_headers = [f'branch_id_{i}' for i in range(1, k + 1)]
                columns_to_keep = branch_headers + [f'is_fg_{fg_trait}', 'omegaCany2spe', 'OCNany2spe']
                
                try:
                    cb_df = pd.read_csv(cb_file_dir, delimiter='\t', usecols=columns_to_keep)
                    cb_df_extracted = cb_df[(cb_df['omegaCany2spe'] >= 5) & (cb_df['OCNany2spe'] >= 2)]
                    
                    if not cb_df_extracted.empty:
                        cb_df_extracted = cb_df_extracted.sort_values(by='omegaCany2spe', ascending=False)
                        output_path = os.path.join(output_dir, "1.qualified_branch_pairs", fg_trait)
                        os.makedirs(output_path, exist_ok=True)
                        output_filename = f"{candidate_orthogroups_ID}_{k}_qualified_branch_pairs.csv"
                        cb_df_extracted.to_csv(os.path.join(output_path, output_filename), index=False)
                except:
                    continue

def main():
    parser = argparse.ArgumentParser(description="Process csubst orthogroups and branches.")
    parser.add_argument("-m", "--mode", choices=["orthogroup", "branch"])
    parser.add_argument("-i", "--input_dir", required=True)
    parser.add_argument("-o", "--output_dir", required=True)
    parser.add_argument("-f", "--foreground_file", required=True)
    args = parser.parse_args()

    os.makedirs(args.output_dir, exist_ok=True)
    foreground_df = pd.read_csv(args.foreground_file, delimiter='\t')

    if args.mode == "orthogroup":
        process_orthogroups(args.input_dir, args.output_dir, foreground_df)
    elif args.mode == "branch":
        process_branches(args.input_dir, args.output_dir, foreground_df)

if __name__ == "__main__":
    main()
