# CSUBST and BLASTX Analyses

## Objective

Identify candidate orthogroups which have site-level convergent adaptation signals associated with floral traits.


## Workflow Overview

1. Run Csubst analyses for each orthogroup and identify candidate orthogroups. `twig v.0.0.5`; `CSUBST v.1.4.9`; `process_csubst_results_multi_traits.py`
2. Perform BLASTX searches for all orthogroups `blastx v.2.16.0`
3. Select candidate orthogroups for each floral trait using functional annotations and KEGG pathways. `select_best_hit_and_map_function.ipynb`

## Reference Data

The following data generated in the **Build Species Tree** workflow are used as inputs:

- Filtered and rooted gene trees: `./data/2.orthogroup_gene_tree`
- Refined orthogroup nucleotide sequence alignments: `./data/1.orthogroup_alignment_dir`
- Rooted single-copy species tree: `./data/3.species_tree/ultrametric-sptree-accpplabel-filtered-rooted-singlecopy.nwk`

The foreground branch mapping file used for CSUBST is: `./scripts/3_csubst_blastx_scripts/foreground_multi_traits.tsv`

The following output files are available in the project directory:

- Original CSUBST output for each orthogroup: `./data/6.csubst/csubst_results`
- Summary statistics for each orthogroup and floral trait: `./data/6.csubst/summary_statistics/cb_stats_qualified_traits.tsv`
- Original BLASTX output for each orthogroup: `./data/6.blastx/blastx_results`
- Combined BLASTX results for all orthogroups: `./data/6.blastx/all_ogs_blastx_results.tsv`

- Single best BLASTX hit for each orthogroup with functional annotation: `./scripts/3_csubst_blastx_scripts/all_ogs_single_best_hit_with_function.csv`
- Top 10% of qualified orthogroups with the highest `k*saturation` for each floral trait: `./scripts/3_csubst_blastx_scripts/top10_qualified_ogs_with_function.csv`
- Final candidate orthogroups selected based on the top-10% results, KEGG pathway genes, and functional annotations: `./scripts/3_csubst_blastx_scripts/final_candidate_ogs.csv`


## Detailed Workflow

## Step 1. Run CSUBST analyses for each orthogroup and identify candidate orthogroups

1. **Input:**
   - Filtered and rooted gene trees (`rooted_gene_tree_dir`).
   - Refined orthogroup nucleotide sequence alignments (`orthogroup_alignment_dir`).
   - Foreground branch mapping (`foreground_file`).
2. **Output:**
   - Original CSUBST results for each orthogroup (`csubst_results_dir`).
   - Summary statistics for each orthogroup and floral trait (`csubst_summary_dir`).
3. **Software:** twig v.0.0.5; CSUBST v.1.4.9; process_csubst_results_multi_traits.py

**Example code:**

```bash
# Run CSUBST for each orthogroup
for orthogroup in ${orthogroups[@]}; do
    output_dir=${csubst_results_dir}/${orthogroup}

    mkdir -p ${output_dir}

    twig csubst \
        -a ${orthogroup_alignment_dir}/${orthogroup}/${orthogroup}.msa.nt.fa \
        -t ${rooted_gene_tree_dir}/${orthogroup}.glabel.rooted \
        -b \
        -g ${foreground_file} \
        -c 'OCNany2spe,2.0|omegaCany2spe,5.0' \
        -m 10 \
        -u 2 \
        -o ${output_dir} \
        -e py39
done


# Process CSUBST results
# Summarize statistics for each orthogroup and floral trait
# Select qualified orthogroups with fg_enrichment_factor >= 1
python process_csubst_results_multi_traits.py \
    -m orthogroup \
    -i ${csubst_results_dir} \
    -o ${csubst_summary_dir} \
    -f ${foreground_file}

# The result-processing script generates:
# cb_stats_all_{trait}.csv: summary statistics for all orthogroups for each floral trait.
# cb_stats_qualified_{trait}.csv: statistics for qualified orthogroups with fg_enrichment_factor greater than or equal to 1.
```

## Step 2. Perform BLASTX searches for all orthogroups

1. **Input:**
   - Refined nucleotide sequence alignments (`orthogroup_alignment_dir`).
   - Arabidopsis thaliana protein sequences used to build the BLAST database (downloaded from [link](https://ftp.ebi.ac.uk/ensemblgenomes/pub/release-60/plants/fasta/arabidopsis_thaliana/pep/Arabidopsis_thaliana.TAIR10.pep.all.fa.gz))
2. **Output:**
   - BLASTX results for each orthogroup (blastx_results_dir).
   - Combined BLASTX results for all orthogroups (all_ogs_blastx_results.tsv).
   - BLASTX execution log (blastx_log.txt).
3. **Software:** blastx v.2.16.0+

**Example code:**

```bash
# Create a local protein database
makeblastdb \
    -in Arabidopsis_thaliana.TAIR10.pep.all.fa \
    -dbtype prot \
    -out ${blast_database_prefix}

# Define output directories
blastx_results_dir=./data/6.blastx
longest_sequence_dir=${blastx_results_dir}/longest_sequences
individual_results_dir=${blastx_results_dir}/blastx_results
out_tsv=${blastx_results_dir}/all_ogs_blastx_results.tsv
log_file=${blastx_results_dir}/blastx_log.txt

# Create output directories
mkdir -p ${longest_sequence_dir} ${individual_results_dir}

# Write the header line to the combined output TSV file
# The first column is the orthogroup ID, followed by standard BLAST tabular output columns
echo -e "orthogroup\tqseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\tsstart\tsend\tevalue\tbitscore" \
    > ${out_tsv}

# Initialize the log file
> ${log_file}

# Run BLASTX for each orthogroup
for orthogroup in ${orthogroups[@]}; do

    # Input nucleotide alignment
    fasta=${orthogroup_alignment_dir}/${orthogroup}/${orthogroup}.msa.nt.fa

    # Extract the longest sequence from the alignment
    longest_fa=${longest_sequence_dir}/${orthogroup}_longest.fa

    # Sort sequences by length and retain the longest sequence
    # Replace gaps with N
    seqkit sort -l -r ${fasta} \
        | seqkit head -n 1 \
        | sed '/^>/! s/-/N/g' \
        > ${longest_fa}

    # Run BLASTX against the Arabidopsis thaliana protein database
    # Retain the five best hits with E-value <= 1e-10
    blastx \
        -query ${longest_fa} \
        -db ${blast_database_prefix} \
        -evalue 1e-10 \
        -max_target_seqs 5 \
        -outfmt 6 \
        > ${individual_results_dir}/${orthogroup}.blast \
        2> >(while IFS= read -r line; do
            printf '%s\t%s\n' "${orthogroup}" "${line}" >> ${log_file}
        done)

    # Append the orthogroup ID to each BLASTX result and combine results
    awk -v og="${orthogroup}" 'BEGIN{OFS="\t"} {print og, $0}' \
        ${individual_results_dir}/${orthogroup}.blast \
        >> ${out_tsv}

done
```

## Step 3. Select candidate orthogroups for each floral trait using functional annotations and KEGG pathways

1. **Input:** 
   - Qualified orthogroups identified in Step 1 (cb_stats_qualified_floral_traits.csv)
   - Combined BLASTX results for all orthogroups (all_ogs_blastx_results.tsv)
   - Functional annotation for Arabidopsis thaliana (downloaded from [link](https://www.uniprot.org/id-mapping))
   - KEGG pathway genes associated with flavonoid biosynthesis, carotenoid biosynthesis, and hormone signal transduction (KEGG_genes.csv)
   - Keywords associated with floral traits (keywords.txt)
2. **Output:**
   - Single best hit for all orthogroups with function annotation (all_ogs_single_best_hit_with_function.csv)
   - Top 10% of qualified orthogroups with the highest `k*saturation` for each floral trait (top10_qualified_ogs_with_function.csv)
   - Final candidate orthogroups selected based on the top-10% results, KEGG pathway genes, and functional annotations (final_candidate_ogs.csv)
3. **Software:** select_best_hit_and_map_function.ipynb
