# Identify Gene-Level Convergent Adaptive Signals

## Objective

Identify orthogroups exhibiting gene-level episodic positive selection and determine whether positive selection signals are enriched in predefined foreground lineages.

## Workflow Overview

1. Screen all orthogroups for gene-wide positive selection using HyPhy BUSTED and retain orthogroups with `p < 0.05`. `HyPhy BUSTED v2.1`; `busted_parse.py`
2. Identify branch-specific episodic positive selection on predefined foreground branches using HyPhy aBSREL. Calculate the proportion of foreground branches exhibiting positive selection for each orthogroup and select the top 10% ranked orthogroups for each floral trait. `HyPhy aBSREL v2.1`; `absrel_input_prep.py`; `absrel_parse.py`; `select_top10.sh`
3. Reanalyze the selected orthogroups using HyPhy aBSREL with all branches tested to assess whether positive selection is enriched in the foreground lineages or is more widespread across the gene tree. Calculate the foreground enrichment factor (FEF) and retain orthogroups with `FEF > 1` as candidate orthogroups for each floral trait. `HyPhy aBSREL v2.1`; `absrel_fg_enrich.py`

## Reference Data

The following data are used as inputs:

- Refined orthogroup nucleotide sequence alignments: `./data/1.orthogroup_alignment_dir`
- Filtered and rooted orthogroup gene trees: `./data/2.orthogroup_gene_tree`
- Predefined foreground branches: `./scripts/3_csubst_blastx_scripts/foreground_multi_traits.tsv`

The predefined foreground branches are identified by adding the label `Foreground` to the corresponding branches in the orthogroup gene trees.

The output files can be found at:

- BUSTED JSON results for each orthogroup: `./data/7.hyphy/1.busted`
- Summary of BUSTED results: `./data/7.hyphy/1.busted_summary.csv`
- Orthogroups passing the BUSTED significance threshold: `./data/7.hyphy/1.busted_significant_orthogroups.txt`

- aBSREL JSON results for predefined foreground branches: `./data/7.hyphy/2.absrel`
- Summary of aBSREL results: `./data/7.hyphy/2.absrel_foreground_summary.csv`
- Results after independent-branch filtering: `./data/7.hyphy/2.absrel_independent_branches.csv`
- Top 10% orthogroups ranked by the proportion of foreground branches exhibiting positive selection selected for each floral trait: `./data/7.hyphy/2.absrel_top10_orthogroups.csv`

- aBSREL JSON results with all branches tested: `./data/7.hyphy/3.absrel_all_branches`
- Summary of foreground enrichment results: `./data/7.hyphy/3.absrel_foreground_enrichment.csv`
- Final candidate orthogroups with FEF > 1: `./data/7.hyphy/3.absrel_filtered_candidate_orthogroups.csv`

## Detailed Workflow

## Step 1. Run HyPhy BUSTED for all orthogroups and identify significant positive selection signals

1. **Input:**
   - Refined orthogroup nucleotide sequence alignments (`orthogroup_alignment_dir`).
   - Rooted orthogroup gene trees (`rooted_gene_tree_dir`).

2. **Output:**
   - BUSTED JSON results for each orthogroup (`busted_results_dir`).
   - Summary of BUSTED results (`1.busted_summary.csv`).
   - Orthogroups with `p-value < 0.05` in the `test_results` column (`1.busted_significant_orthogroups.txt`).

3. **Software:** `HyPhy BUSTED v2.1`; `busted_parse.py`

**Example code:**

```bash
# Run BUSTED for each orthogroup
find ${rooted_gene_tree_dir} -type f -name '*.rooted' -size +1b | while IFS= read -r tree_file; do
    # Extract the orthogroup ID from the parent directory name
    orthogroup=$(basename "$(dirname "${tree_file}")")

    # Define the input alignment and output JSON file
    alignment_file=${orthogroup_alignment_dir}/${orthogroup}/${orthogroup}.msa.nt.fa
    output_file=${busted_results_dir}/${orthogroup}.json

    hyphy CPU=2 busted \
        --alignment ${alignment_file} \
        --tree ${tree_file} \
        --output ${output_file}
done

# Parse BUSTED results and identify significant orthogroups
python busted_parse.py \
    -i ${busted_results_dir} \
    -o ./
```

## Step 2. Run HyPhy aBSREL on predefined foreground branches and select the top 10% of orthogroups

1. **Input:**
   - Refined orthogroup nucleotide sequence alignments (`orthogroup_alignment_dir`).
   - Rooted orthogroup gene trees (`rooted_gene_tree_dir`).
   - Significant orthogroups identified by BUSTED (`busted_sig_results.txt`).
   - Predefined foreground branch mapping (`foreground_multi_traits.tsv`).

2. **Output:**
   - Prepared orthogroup alignments (`absrel_input_alignment_dir`).
   - Prepared orthogroup gene trees with `Foreground` labels (`absrel_tree_dir`).
   - aBSREL JSON results for predefined foreground branches (`absrel_results_dir`).
   - Parsed aBSREL results (`2.absrel_foreground_summary.csv`).
   - Results retaining independent branches with significant positive selection (`2.absrel_independent_branches.csv`).
   - Top 10% of orthogroups selected for further analysis (`2.absrel_top10_orthogroups.csv`).

3. **Software:** `HyPhy aBSREL v2.1`; `absrel_input_prep.py`; `absrel_parse.py`; `select_top10.sh`

**Example code:**

```bash
# Prepare input alignments and gene trees for aBSREL
# Add the label "Foreground" to predefined foreground branches
python absrel_input_prep.py \
    -i ${rooted_gene_tree_dir} \
    -o ${absrel_dir} \
    -f ./busted_sig_results.txt

# Run aBSREL on predefined foreground branches
for tree_file in ${absrel_tree_dir}/*_tree.nwk; do
    # Extract the orthogroup/foreground identifier from the tree filename
    base_name=$(basename "${tree_file}" _tree.nwk)

    # Extract the orthogroup ID (e.g., OG_10001 from OG_10001_pink)
    orthogroup=$(echo "${base_name}" | cut -d'_' -f1,2)

    # Define input and output files
    alignment_file=${absrel_input_alignment_dir}/${orthogroup}_align.fa
    output_file=${absrel_results_dir}/${base_name}.json

    hyphy CPU=2 absrel \
        --alignment ${alignment_file} \
        --tree ${tree_file} \
        --branches Foreground \
        --output ${output_file}
done

# Parse aBSREL results
# Retain branches with:
#   - Benjamini-Hochberg corrected p-value < 0.05
#   - Branch length >= 0.01
#   - Synonymous substitutions per site (dS) >= 0.01
# Exclude orthogroups in which positively selected branches are not independent,
# including direct ancestor-descendant relationships and immediate sister relationships.
python absrel_parse.py \
    -i ${absrel_results_dir} \
    -o ${absrel_parse_dir} \
    -t ${absrel_tree_dir}

# Select the top 10% of orthogroups
./select_top10.sh
```

## Step 3. Run HyPhy aBSREL on all branches, calculate the foreground enrichment factor, and select candidate orthogroups

1. **Input:**
   - Prepared orthogroup nucleotide sequence alignments (`absrel_input_alignment_dir`).
   - Prepared orthogroup gene trees (`absrel_tree_dir`).
   - Orthogroups selected from the top 10% in Step 2 (`absrel-all-branches-to-finish.txt`).
   - aBSREL results from predefined foreground branches (`absrel_results_dir`).

2. **Output:**
   - aBSREL JSON results with all branches tested (`all_branch_results_dir`).
   - Foreground enrichment factor for each orthogroup (`3.absrel_foreground_enrichment.csv`).
   - Filtered candidate orthogroups with `FEF > 1` (`3.absrel_filtered_candidate_orthogroups.csv`).

3. **Software:** `HyPhy aBSREL v2.1`; `absrel_fg_enrich.py`

**Example code:**

```bash
# Run aBSREL with all branches tested
while IFS= read -r item; do
    # Skip empty lines
    [[ -z "${item}" ]] && continue

    # Remove carriage returns
    base_name=$(echo "${item}" | tr -d '\r')

    # Extract the orthogroup ID (e.g., OG_10001 from OG_10001_pink)
    orthogroup=$(echo "${base_name}" | cut -d'_' -f1,2)

    # Define input and output files
    alignment_file=${absrel_input_alignment_dir}/${orthogroup}_align.fa
    tree_file=${absrel_tree_dir}/${base_name}_tree.nwk
    output_file=${all_branch_results_dir}/${base_name}.json

    hyphy CPU=2 absrel \
        --alignment ${alignment_file} \
        --tree ${tree_file} \
        --output ${output_file}
done

# Calculate the foreground enrichment factor (FEF)
# Select orthogroups with FEF > 1
python absrel_fg_enrich.py \
    -m ${all_branch_results_dir} \
    -i ${absrel_results_dir} \
    -o ${all_branch_dir}
```