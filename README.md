# Bristol Bacteria Meat Mystery — Bioinformatics Pipeline (BIOLM0052)

This repository contains the scripts, inputs, and outputs for analysing 100 bacterial DNA sequences (*rpoB*) collected across 8 fictional fast-food outlets in Bristol. Each stage is organised in its own numbered folder (`01` to `07`), with input files and scripts placed together and outputs saved into a local `result/` (or `result_new/`) subdirectory.

## Directory Structure

- `01Prepare the data/` — Bash script to merge the 100 FASTA files across `outlet_01`–`outlet_08` and add outlet names to headers, plus the Blue Pebble HPC Clustal Omega DNA alignment job.
- `02Identify sequence groups/` — R analysis calculating pairwise DNA distances (raw and JC69), PCoA, k-means clustering, silhouette analysis, and PCoA figures (`fig1_pcoa_by_outlet.png`, `fig2_pcoa_by_cluster.png`).
- `03Select representative sequences/` — Python script selecting one full-length representative DNA sequence per cluster using within-cluster mean JC69 distance.
- `04Predict ORFs and translate/` — Python script scanning the three forward reading frames with bacterial genetic code Table 11, translating the longest ORF, and computing basic protein properties.
- `05Investigate the bacterial taxa/` — Reference and outgroup protein sequences selected from NCBI BLASTP, plus a Python script combining the 5 representatives, 20 references, and 1 outgroup into a 26-sequence FASTA file.
- `06Align the sequences/` — Blue Pebble HPC Clustal Omega protein alignment job and resulting 26-sequence alignment (`combined_26_proteins_aligned.fasta`).
- `07Estimate a phylogeny/` — Python script using Biopython to compute a BLOSUM62 protein distance matrix, construct and root a Neighbour-Joining (NJ) tree with *Escherichia coli* as outgroup, and export the tree and figure (`fig3_rooted_nj_tree.png`).

## Software Dependencies

- **Bash** (standard Linux/macOS shell, `awk`, `sed`)
- **Clustal Omega** `v1.2.4` (run on University of Bristol Blue Pebble HPC, module `clustal-omega/1.2.4-skoy`)
- **R** (`>= 4.3`) with packages: `ape`, `cluster`, `ggplot2`
- **Python** (`>= 3.10`) with packages: `pandas`, `matplotlib`, `biopython`

## How to Reproduce the Workflow

Run each script from inside its own folder so that relative filenames resolve directly:

### 1. Prepare the data & DNA alignment (`01Prepare the data/`)
```bash
cd "01Prepare the data/raw_data/sequences_by_outlet"
bash all_sequence_fasta.sh
```
This combines the 100 outlet FASTA files into `all_sequences.fasta` with headers formatted as `>seqXXX_outlet_XX`.

**Manual HPC step:** `all_sequences.fasta` was uploaded to Blue Pebble HPC and aligned with Clustal Omega (`--seqtype=DNA --outfmt=fasta --threads=4`) using `01Prepare the data/HPC_Work/hpc_clustalo.slurm.sh`, producing `all_sequences_aligned.fasta`.

### 2. Identify sequence groups (`02Identify sequence groups/`)
Copy `all_sequences_aligned.fasta` into `02Identify sequence groups/` and run:
```bash
cd "02Identify sequence groups"
Rscript sequence_group_tables.R
```
- Computes pairwise raw (*p*) and Jukes–Cantor (`JC69`) distances with `ape::dist.dna(..., pairwise.deletion = TRUE)`.
- Runs PCoA (`cmdscale`, `k = 10`) and evaluates k-means clustering for `k = 2..10` (`nstart = 25`, `set.seed(123)`) using mean silhouette width (`cluster::silhouette`).
- Optimal clustering is `k = 5` (mean silhouette = 0.812), saved to `result_new/pcoa_coordinates_and_clusters.csv`, `result_new/pairwise_distances_jc69.csv`, and `result_new/pairwise_distances_raw.csv`.

### 3. Select representative sequences (`03Select representative sequences/`)
Copy `all_sequences.fasta` and the three CSV files from `02/result_new/` into `03Select representative sequences/` and run:
```bash
cd "03Select representative sequences"
python3 01_select_representatives.py
```
- Filters for sequences matching the most common (modal) length in each cluster, divisible by 3, with a valid bacterial start codon (`ATG`/`GTG`/`TTG`), terminal stop codon (`TAA`/`TAG`/`TGA`), and no internal stop codons in frame 0.
- Selects the eligible sequence with the lowest mean within-cluster JC69 distance:
  - Cluster 1 (`n=22`, outlets 01–08): `seq092_outlet_08` (3,615 bp)
  - Cluster 2 (`n=17`, outlets 01 & 02 only): `seq068_outlet_01` (3,552 bp)
  - Cluster 3 (`n=22`, outlets 01–06, 08): `seq033_outlet_05` (3,507 bp)
  - Cluster 4 (`n=22`, outlets 01–08): `seq074_outlet_05` (3,489 bp)
  - Cluster 5 (`n=17`, outlets 02, 04–08): `seq053_outlet_02` (3,564 bp)
- Saves `result/representative_dna_sequences.fasta`, `result/representative_sequences_table.csv`, and `result/all_candidates_ranking_by_cluster.csv`.

### 4. Predict ORFs and translate (`04Predict ORFs and translate/`)
Copy `representative_dna_sequences.fasta` and `representative_sequences_table.csv` from `03/result/` into `04Predict ORFs and translate/` and run:
```bash
cd "04Predict ORFs and translate"
python3 01_predict_orfs_and_translate.py
```
- Translates all three forward reading frames (`frame = 0, 1, 2`) using NCBI Bacterial Genetic Code (`table = 11`, `to_stop = False`), splits on `*`, and keeps the longest unbroken ORF (frame 0 in all five representatives, 1,162–1,204 aa).
- Because all five bacterial *rpoB* genes begin with alternative bacterial start codons (`GTG` or `TTG`), the initial residue is adjusted to methionine (`M`) to reflect bacterial translation initiation.
- Computes molecular weight, isoelectric point (pI), and GRAVY score via `Bio.SeqUtils.ProtParam.ProteinAnalysis` and saves `result/representative_proteins.fasta` and `result/orf_and_protein_summary.csv`.

### 5. Investigate the bacterial taxa (`05Investigate the bacterial taxa/`)
**Manual BLASTP step:** Each of the five translated proteins in `representative_proteins.fasta` was searched against the NCBI non-redundant protein database (`nr`) using web BLASTP (default parameters). All five queries matched **DNA-directed RNA polymerase subunit beta (RpoB)** with 100% query coverage and `E = 0.0`. For each representative, four species-resolved RefSeq (`WP_`) references were selected to provide taxonomic breadth (focal species, close congener, divergent congener, and sister genus within the same family; 20 references in total, saved in `reference_sequences.fasta`). *Escherichia coli* RpoB (`WP_195184466.1`, Pseudomonadota) was chosen as the outgroup (`outgroup_sequence.fasta`) because all five focal groups belong to Bacillota or Actinomycetota.

Copy `representative_proteins.fasta` and `orf_and_protein_summary.csv` from `04/result/` into `05Investigate the bacterial taxa/` and run:
```bash
cd "05Investigate the bacterial taxa"
python3 01_combine_sequences_for_alignment.py
```
- Combines all 26 sequences into `result/combined_26_proteins.fasta` and writes `result/sequence_list_26.csv`.

### 6. Align the protein sequences (`06Align the sequences/`)
**Manual HPC step:** `combined_26_proteins.fasta` from `05/result/` was uploaded to Blue Pebble HPC and aligned using `06Align the sequences/06job_data_HPCresult/hpc_clustalo_protein.slurm.sh` (`clustalo --seqtype=Protein --outfmt=fasta --threads=4`), producing `combined_26_proteins_aligned.fasta` (26 sequences, 1,563 aligned columns).

### 7. Estimate a phylogeny (`07Estimate a phylogeny/`)
Copy `combined_26_proteins_aligned.fasta` from `06` into `07Estimate a phylogeny/` and run:
```bash
cd "07Estimate a phylogeny"
python3 01_build_nj_tree.py
```
- Calculates pairwise protein distances under the `BLOSUM62` matrix (`Bio.Phylo.TreeConstruction.DistanceCalculator`), builds a Neighbour-Joining tree (`DistanceTreeConstructor().nj`), roots the tree on `WP_195184466.1_Escherichia_coli` (splitting the root branch evenly between outgroup and ingroup), and exports:
  - `result/fig3_rooted_nj_tree.png`
  - `result/nj_tree.nex` and `result/nj_tree.nwk`
  - `result/blosum62_distance_matrix.csv`

## Methodological Reflections

- **JC69 distance & PCoA/k-means:** JC69 corrects raw nucleotide divergence for multiple substitutions before PCoA ordination. Evaluating `k = 2..10` with silhouette width provided an objective justification for `k = 5` rather than choosing the group count visually.
- **Representative selection:** Filtering out truncated sequences and choosing the cluster medoid (minimum mean within-cluster JC69 distance) ensures each representative is both complete for translation and central to its sequence group.
- **Bacterial translation (Table 11):** Checking all three forward frames confirmed that frame 0 spans 100% of each sequence with no internal stops, while frames 1 and 2 are heavily fragmented (43–250 aa). Recognising bacterial alternative start codons (`GTG`/`TTG` -> `M`) prevented a spurious N-terminal mismatch in BLASTP and alignment.
- **Outgroup & NJ tree choice:** *E. coli* (Pseudomonadota) is distantly related enough to sit reliably outside both Actinomycetota and Bacillota while remaining alignable across the conserved RpoB core. A Biopython BLOSUM62 Neighbour-Joining tree provides a fast, reproducible distance-based phylogeny directly aligned with course methods, though it does not generate bootstrap support values or explicitly model site-rate heterogeneity (a limitation discussed in the written report).
