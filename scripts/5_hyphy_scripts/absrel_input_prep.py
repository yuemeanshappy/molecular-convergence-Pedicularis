import os
import argparse
import subprocess
import toytree

def prepare_absrel(input_dir, output_dir, og_list_file):
    # setup output structure
    tree_out_dir = os.path.join(output_dir, "absrel_trees")
    align_out_dir = os.path.join(output_dir, "absrel_input_alignments")
    os.makedirs(tree_out_dir, exist_ok=True)
    os.makedirs(align_out_dir, exist_ok=True)

    # read OG names from the provided text file
    with open(og_list_file, "r") as f:
        ogs = [line.strip() for line in f if line.strip()]

    # define traits
    traits = ["pink", "yellow", "beak", "beakless", "tube"]

    # iterate each og
    for og in ogs:
        og_path = os.path.join(input_dir, og)
        print(f"Processing {og}...")
        
        # get tree and alignment directory
        tree_path = os.path.join(og_path, "csubst_w_s", "csubst_tree.nwk")
        alignment_path = os.path.join(og_path, "csubst_w_s", "csubst_alignment_codon.fa")

        # 1. Load Tree
        tree = toytree.io.tree(tree_path)
        
        # add branch id as a new feature
        tree = tree.set_node_data(
            feature="branch_id",
            data={idx: name.split("|")[-1] for idx, name in tree.get_node_data("name").items()}
        )

        # retrieve the newly created branch_id data for mapping
        branch_ids = tree.get_node_data("branch_id")
        
        # 2. iterate through traits
        for trait in traits:
        	# read trait file
            trait_file_name = f"csubst_target_branch_{trait}.txt"
            trait_file_path = os.path.join(og_path, "csubst_w_s", trait_file_name)

            if os.path.exists(trait_file_path):
                with open(trait_file_path, "r") as f:
                    target_ids = set(line.strip() for line in f if line.strip())

                # assign Foreground based on the branch_id column
                tree = tree.set_node_data(
                    feature=f"{trait}",
                    data={idx: "Foreground" if bid in target_ids else "" for idx, bid in branch_ids.items()}
                )

                # Write Newick and swap to HyPhy format
                # Note: toytree includes the feature name in the bracket by default
                raw_nwk = tree.write(path=None, features=[f"{trait}"])
                
                # Dynamic replacement to get the clean {Foreground} tag HyPhy needs
                target_tag = f"[&{trait}=Foreground]"
                final_nwk = raw_nwk.replace(target_tag, "{Foreground}")

                tree_filename = f"{og}_{trait}_tree.nwk"
                with open(os.path.join(tree_out_dir, tree_filename), "w") as f:
                    f.write(final_nwk)

        # 3. Clean Alignment with seqkit
        if os.path.exists(alignment_path):
            align_out_path = os.path.join(align_out_dir, f"{og}_align.fa")
            cmd = f"seqkit grep -v -i -r -p 'Node' {alignment_path} > {align_out_path}"
            subprocess.run(cmd, shell=True, check=True)

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Prepare HyPhy aBSREL input.")
    parser.add_argument("-i", "--input", required=True, help="Input directory")
    parser.add_argument("-o", "--output", required=True, help="Output directory")
    parser.add_argument("-f", "--file", required=True, help="OG list file")
    
    args = parser.parse_args()
    prepare_absrel(args.input, args.output, args.file)
