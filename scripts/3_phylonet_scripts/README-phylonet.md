# Run PhyloNET to Detect Introgression

## Objective

Use PhyloNET to detect introgression among *Pedicularis* species based on subsampled rooted gene trees, and visualize the inferred phylogenetic networks.

## Workflow Overview

1. Subsample rooted gene trees into three datasets for PhyloNET analysis: NET1 (all clades), NET2 (Clade 1), and NET3 (Clades 3 and 4). `twig v.0.0.5`;
2. Run PhyloNET, summarize the results, and visualize the inferred phylogenetic networks. `PhyloNET`; `phylonet_mpl_orchestrator.py`;`parallel_plotter.py`

## Reference Data

The following data are used as inputs under `./data/5.phylonet/input`

- Rooted gene tree set: `tree-set-glabel-filtered-rooted.nwk`
- PhyloNET sample list: `NET1.tsv`;`NET2.tsv`;`NET3.tsv`
- PhyloNET configuration files: `NET1.json`; `NET2.json`; `NET3.json`

The output files can be found under `./data/5.phyloNET/results`:

- PhyloNET summary results for NET2 and NET3: `NET1_all_runs.tsv`;`NET2_all_runs.tsv`;`NET3_all_runs.tsv`
- Visualization files for the inferred networks: `NET1_report.pdf`;`NET2_report.pdf`;`NET3_report.pdf`

## Detailed Workflow

## Step 1. Subsample rooted gene trees for NET1, NET2, and NET3
1. **Input:**
   - Rooted gene tree set (`tree_set`).
   - Sample lists defining the taxa included in each analysis (`sample_list_tsv`).
2. **Output:**
   - Subsampled rooted gene trees (`subsample_tree_set`)
3. **Software:** `twig v0.0.5`
**Example code:**

```bash
# Subsample trees
twig tree-filter \
    -i ${tree_set} \
    -d "|" -di 0 \
    -I {sample_list_tsv} \
    -ri \
    -c 1 \
    -m 20 \
    --subsample \
    --collapse \
    --require \
    > ${subsample_tree_set}
```

## Step 2. Run PhyloNET, summarize the results, and visualize the inferred phylogenetic networks

1. **Input:**
   - Subsampled rooted gene trees for NET2 and NET3 from Step 1 (`subsample_tree_set`).
   - PhyloNET configuration files (`json_file`).
   - Corresponding TSV input files (`sample_list_tsv`).
2. **Output:**
   - PhyloNET analysis results (`phylonet_results`)
3. **Software:** `PhyloNET`; `Julia`;`phylonet_mpl_orchestrator.py`;`parallel_plotter.py`

**Example code:**
```bash
# Run the PhyloNET analysis
python phylonet_mpl_orchestrator.py --config ${json_file} plan
python phylonet_mpl_orchestrator.py --config ${json_file} build
python phylonet_mpl_orchestrator.py --config ${json_file} submit --k all

# Check analysis status
python phylonet_mpl_orchestrator.py --config ${json_file} status

# Summarize results
python phylonet_mpl_orchestrator.py --config ${json_file} summarize

# Set the Julia project environment
export JULIA_PROJECT=${JULIA_ENV_PREFIX}/share/julia/environments/julia

# Visualize NET2
python parallel_plotter.py \
    --config ${json_file} \
    --canon-method none

```