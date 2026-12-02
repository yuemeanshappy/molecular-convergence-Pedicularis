import argparse
import json
import os
from glob import glob
import pandas as pd


def parse_absrel_files(json_all_branches_dir, json_trait_dir, output_csv, target_traits):
    """Parses aBSREL JSON files driven by the master files, calculates enrichment,

    and filters/exports tables without topological independence checks.
    """
    all_rows = []
    # Master loop driven by the "all branches" directory
    master_json_files = glob(os.path.join(json_all_branches_dir, "*.json"))

    for master_file_path in master_json_files:
        filename = os.path.basename(master_file_path)
        name_part = filename.replace(".json", "")
        
        # Extract OG_ID from the master filename 
        # Accounts for either "OGXXXXXXX_all_branches" or just "OGXXXXXXX"
        if "_all_branches" in name_part:
            og_id = name_part.replace("_all_branches", "")
        else:
            og_id = name_part

        # 1. Open the "all branches" master JSON to extract total metrics and robust significance
        with open(master_file_path, "r") as f:
            try:
                # Read the file as raw text first
                file_content = f.read()

                # Clean all invalid HyPhy tokens globally
                for bad_token in ["-nan", "nan", "-inf", "inf", "-Infinity", "Infinity"]:
                    file_content = file_content.replace(f":{bad_token}", ":null").replace(f": {bad_token}", ": null")

                # Parse the cleaned string
                master_data = json.loads(file_content)
            except (json.JSONDecodeError, KeyError, TypeError) as e:
                print(f"Warning: Error processing master file {filename}: {e}")
                continue

        master_branch_attributes = master_data.get("branch attributes")["0"]
        num_all_branches = len(master_branch_attributes)
        
        if num_all_branches == 0:
            continue

        # Pre-parse and cache the robust significance status for all branches in this master file
        # This prevents re-parsing the master attributes multiple times for each trait loop
        master_branches_processed = {}
        num_all_significant_branches = 0

        for item_key, item_value in master_branch_attributes.items():
            if item_key.startswith("Node"):
                base_name = item_key
            else:
                base_name = item_value.get("original name", item_key)
                
            # Inline clean_name functionality to avoid adding an extra standalone function
            if pd.isna(base_name):
                cleaned_base_name = base_name
            else:
                parts = str(base_name).split("|")
                cleaned_base_name = "|".join(parts[:2]) if len(parts) >= 2 else str(base_name)
            
            # Extract values for robust significance filters
            rate_dist = item_value.get("Rate Distributions", [])
            min_rate_val = min(row[1] for row in rate_dist if len(row) > 1) if rate_dist else None
            branch_length = item_value.get("Full adaptive model")
            corrected_p = item_value.get("Corrected P-value")

            # Evaluate Robust Significance
            is_robust_sig = False
            if branch_length is not None and min_rate_val is not None:
                if branch_length >= 0.01 and min_rate_val >= 0.01:
                    if corrected_p is not None and corrected_p < 0.05:
                        is_robust_sig = True
                        
            if is_robust_sig:
                num_all_significant_branches += 1
                
            master_branches_processed[cleaned_base_name] = is_robust_sig

        # 2. Inner loop: check the 4 target traits for this specific Orthogroup
        for trait in target_traits:
            # Construct the expected trait-specific file path
            trait_file_path = os.path.join(json_trait_dir, f"{og_id}_{trait}.json")
            
            # If this orthogroup doesn't have a file for this trait, skip it
            if not os.path.exists(trait_file_path):
                continue

            # Open the trait-specific JSON to identify foreground branches
            with open(trait_file_path, "r") as f:
                try:
                    file_content = f.read()
                    for bad_token in ["-nan", "nan", "-inf", "inf", "-Infinity", "Infinity"]:
                        file_content = file_content.replace(f":{bad_token}", ":null").replace(f": {bad_token}", ": null")
                    trait_data = json.loads(file_content)
                except (json.JSONDecodeError, KeyError, TypeError) as e:
                    print(f"Warning: Error processing trait file {os.path.basename(trait_file_path)}: {e}")
                    continue
            
            trait_branch_attributes = trait_data.get("branch attributes")["0"]
            trait_tested = trait_data.get("tested")["0"]
            
            foreground_branch_names = set()
            for item_key, item_value in trait_branch_attributes.items():
                is_tested_status = trait_tested.get(item_key)
                if is_tested_status != "background" and is_tested_status is not None:
                    if item_key.startswith("Node"):
                        t_base_name = item_key
                    else:
                        t_base_name = item_value.get("original name", item_key)
                        
                    # Inline clean_name functionality for foreground names
                    if pd.isna(t_base_name):
                        cleaned_t_name = t_base_name
                    else:
                        t_parts = str(t_base_name).split("|")
                        cleaned_t_name = "|".join(t_parts[:2]) if len(t_parts) >= 2 else str(t_base_name)
                        
                    foreground_branch_names.add(cleaned_t_name)

            # 3. Cross-reference foreground branches against the master metrics
            num_foreground_branches = 0
            num_foreground_significant_branches = 0

            for cleaned_name, is_robust_sig in master_branches_processed.items():
                if cleaned_name in foreground_branch_names:
                    num_foreground_branches += 1
                    if is_robust_sig:
                        num_foreground_significant_branches += 1

            # 4. Calculate Enrichment Metrics
            if num_foreground_branches > 0 and num_all_significant_branches > 0:
                fg_rate = num_foreground_significant_branches / num_foreground_branches
                bg_rate = num_all_significant_branches / num_all_branches
                fg_enrichment_factor = fg_rate / bg_rate if bg_rate > 0 else 0.0
            else:
                fg_enrichment_factor = 0.0
                
            all_rows.append({
                "og_id": og_id,
                "trait": trait,
                "num_all_branches": num_all_branches,
                "num_all_significant_branches": num_all_significant_branches,
                "num_foreground_branches": num_foreground_branches,
                "num_foreground_significant_branches": num_foreground_significant_branches,
                "foreground_enrichment_factor": round(fg_enrichment_factor, 4)
            })

    # Convert to final dataframe
    df = pd.DataFrame(all_rows)

    if not df.empty:
        # Filter constraints to keep matching logic robust (drops empty/singular edge instances)
        df_filtered = df[(df["num_foreground_branches"] != 1) & (df["num_foreground_significant_branches"] != 0)]
        
        # Sort out results neatly
        df_sorted = df_filtered.sort_values(by=["og_id", "trait"], ascending=[True, False])
        df_sorted.to_csv(output_csv, index=False)
        print(f"Successfully calculated enrichment factors driven by master files into {output_csv}")
    else:
        print("No data calculated.")


if __name__ == "__main__":
    # Set up command-line argument parsing
    parser = argparse.ArgumentParser(
        description="Parse aBSREL JSON files to compile a trait-based selection summary table with enrichment metrics."
    )
    parser.add_argument(
        "-m",
        "--master_dir",
        required=True,
        help="Directory containing the background & reference master JSON files (all branches).",
    )
    parser.add_argument(
        "-i",
        "--input_dir",
        required=True,
        help="Directory containing the foreground trait-specific orthogroup JSON files.",
    )
    parser.add_argument(
        "-o",
        "--output_csv",
        required=True,
        help="Path for the output summary CSV file.",
    )

    args = parser.parse_args()

    # The 4 target traits to look up for each Orthogroup
    target_traits = ["beakless", "pink", "yellow", "tube"]

    # execute parsing routine
    parse_absrel_files(
        json_all_branches_dir=args.master_dir,
        json_trait_dir=args.input_dir,
        output_csv=args.output_csv,
        target_traits=target_traits
    )