import argparse
import json
import os
from glob import glob
from itertools import combinations
import pandas as pd
import toytree


def check_branch_independence(tree_path, branch_ids):
    """Checks if a list of significant branch name strings are independent.

    Uses direct dictionary matching on the 'branch_name' series to avoid
    get_nodes limitations.
    """
    try:
        tree = toytree.tree(tree_path)
    except Exception:
        return "Tree file not found/readable"

    # 1. Assign cleaned names to your new data column feature on the tree
    tree = tree.set_node_data(
        feature="branch_name",
        data={
            idx: name.rsplit("|", 1)[0]
            for idx, name in tree.get_node_data("name").items()
            if name
        },
    )

    # 2. Pull the series directly and extract node indices where the branch_name matches
    branch_name_series = tree.get_node_data("branch_name")

    matched_nodes = []
    successfully_mapped_names = []

    for b_name in branch_ids:
        # Find the idx where the custom feature matches our target string exactly
        for idx, mapped_name in branch_name_series.items():
            if mapped_name == b_name:
                matched_nodes.append(tree[idx])  # Get node object directly via index
                successfully_mapped_names.append(b_name)
                break


    # 3. Direct CSUBST pairwise check on the node objects
    for node_a, node_b in combinations(matched_nodes, 2):
        # Rule A: No direct ancestor-descendant relationship
        if node_a in node_b.get_ancestors() or node_b in node_a.get_ancestors():
            return "Not Independent"

        # Rule B: Not immediate sister branches
        if node_a.up == node_b.up and node_a.up is not None:
            return "Not Independent"

    return "Independent"


def parse_absrel_files(json_dir, output_csv, tree_dir):
    """Parses aBSREL JSON files, checks evolutionary independence, and filters/exports tables."""
    # initialize a list to hold all parsed json information
    all_rows = []

    # get all json files
    json_files = glob(os.path.join(json_dir, "*.json"))

    for file_path in json_files:
        # get filenames
        filename = os.path.basename(file_path)
        name_part = filename.replace(".json", "")

        # get OG_ID and trait
        og_id, trait = name_part.rsplit("_", 1)

        # count the number of tested branches and the number of significant branches for each json file
        num_tested_branches = 0
        num_tested_significant_branches = 0
        num_internal_significant_branches = 0
        num_tip_significant_branches = 0

        # track the specific branch IDs that are significant
        significant_branch_ids = []

        # open each file
        with open(file_path, "r") as f:
            try:
                # Read the file as raw text first
                file_content = f.read()

                # Clean all invalid HyPhy tokens globally
                for bad_token in [
                    "-nan",
                    "nan",
                    "-inf",
                    "inf",
                    "-Infinity",
                    "Infinity",
                ]:
                    file_content = file_content.replace(
                        f":{bad_token}", ":null"
                    ).replace(f": {bad_token}", ": null")

                # Parse the cleaned string
                data = json.loads(file_content)

                # get branch attributes
                branch_attributes = data.get("branch attributes")["0"]

                # get which branches are tested
                tested = data.get("tested")["0"]

                # get branch length, dS, and corrected P value for each branch
                for item_key, item_value in branch_attributes.items():
                    # remove background branches
                    is_tested = tested.get(item_key)
                    if is_tested == "background" or is_tested is None:
                        continue  # Skip background branches immediately

                    # add branches that pass filtration
                    num_tested_branches += 1

                    # get dS or minimum dS if tested in different models
                    rate_dist = item_value.get("Rate Distributions", [])
                    min_rate_val = None
                    if rate_dist:
                        # Extracts the minimum of the second element (index 1, dS) across all rows
                        min_rate_val = min(
                            row[1] for row in rate_dist if len(row) > 1
                        )

                    # get branch length
                    branch_length = item_value.get("Full adaptive model")

                    # remove branches with short length (<0.01) and low dS value (<0.01)
                    if branch_length is None or min_rate_val is None:
                        continue

                    if branch_length < 0.01 or min_rate_val < 0.01:
                        continue

                    # check for significance
                    corrected_p = item_value.get("Corrected P-value")
                    if corrected_p is not None and corrected_p < 0.05:
                        num_tested_significant_branches += 1

                        # choose the starting string based on "Node"
                        if item_key.startswith("Node"):
                            base_name = item_key
                        else:
                            base_name = item_value.get("original name", item_key)

                        # Chop off everything after the last '|'
                        # e.g., "A|B|132" becomes "A|B"
                        tree_formatted_id = base_name.rsplit("|", 1)[0]
                        significant_branch_ids.append(tree_formatted_id)

                        if item_value.get("original name"):
                            num_tip_significant_branches += 1
                        else:
                            num_internal_significant_branches += 1

                # calculate percentage of branches that are significant
                percentage = 0.0
                if num_tested_branches > 0:
                    percentage = (
                        num_tested_significant_branches / num_tested_branches
                    )

                percentage_internal = 0.0
                if num_tip_significant_branches > 0:
                    percentage_internal = (
                        num_internal_significant_branches
                        / num_tip_significant_branches
                    )

                # check independence
                # Locate the tree file for the current orthogroup
                tree_path = os.path.join(tree_dir, f"{og_id}_tree.nwk")

                # Evaluate independence based on the number of significant branches found
                if num_tested_significant_branches > 1:
                    independence_status = check_branch_independence(
                        tree_path, significant_branch_ids
                    )
                elif num_tested_significant_branches == 1:
                    independence_status = "Independent (Single Branch)"
                else:
                    independence_status = "No Significant Branches"

                # append to all rows
                all_rows.append(
                    {
                        "og_id": og_id,
                        "trait": trait,
                        "num_foreground_branches": num_tested_branches,
                        "num_foreground_significant_branches": num_tested_significant_branches,
                        "percentage": round(percentage, 4),
                        "num_internal_foreground_significant_branches": num_internal_significant_branches,
                        "num_tip_foreground_significant_branches": num_tip_significant_branches,
                        "percentage_internal_foreground_significant": round(
                            percentage_internal, 4
                        ),
                        "independence": independence_status,
                    }
                )

            except (json.JSONDecodeError, KeyError, TypeError) as e:
                print(f"Warning: Error processing file {filename}: {e}")

    # convert to dataframe
    if all_rows:
        df = pd.DataFrame(all_rows)

        # remove OGs whose foreground significant branches are only 1 or 0, and remove beak
        df_filtered = df[
            (df["num_foreground_branches"] != 1)
            & (df["num_foreground_significant_branches"] != 0)
            & (df["trait"] != "beak")
        ]

        # sort all filtered rows
        df_sorted = df_filtered.sort_values(
            by=["trait", "percentage"], ascending=[True, False]
        )

        # isolate only independent configurations and sort
        df_independent = df_filtered[df_filtered["independence"] == "Independent"]
        df_independent_sorted = df_independent.sort_values(
            by=["trait", "percentage"], ascending=[True, False]
        )

        # Save output summary (adjust filename tracking based on your naming preference)
        df_sorted.to_csv(output_csv, index=False)
        print(f"Successfully saved sorted summary to {output_csv}")

        # Extract the directory and filename to prefix "independent_" correctly
        output_dir = os.path.dirname(output_csv)
        filename = os.path.basename(output_csv)
        
        # Keep it as a CSV filename
        independent_csv_path = os.path.join(output_dir, f"independent_{filename}")

        # Isolate only independent configurations, sort, and save as CSV
        df_independent = df_filtered[df_filtered["independence"] == "Independent"]
        df_independent_sorted = df_independent.sort_values(
            by=["trait", "percentage"], ascending=[True, False]
        )
        
        # Save independent dataframe using standard comma separation
        df_independent_sorted.to_csv(independent_csv_path, index=False)
        print(f"Successfully saved independent orthogroups to {independent_csv_path}")

    else:
        print("No valid data processed or JSON files found.")


if __name__ == "__main__":
    # Set up command-line argument parsing
    parser = argparse.ArgumentParser(
        description="Parse aBSREL JSON files to compile a trait-based selection summary table with topological validation."
    )
    parser.add_argument(
        "-i",
        "--input_dir",
        required=True,
        help="Directory containing the orthogroup JSON files.",
    )
    parser.add_argument(
        "-o",
        "--output_csv",
        required=True,
        help="Path for the output summary CSV file.",
    )
    parser.add_argument(
        "-t",
        "--tree_dir",
        required=True,
        help="Directory containing the orthogroup Newick tree files.",
    )

    args = parser.parse_args()

    # execute parsing routine
    parse_absrel_files(
        json_dir=args.input_dir,
        output_csv=args.output_csv,
        tree_dir=args.tree_dir,
    )