# 3D Protein Structure Representation via Contact Maps

## Project overview

This project investigates how much information about a protein's three-dimensional (3D) Cα backbone can be recovered from a binary residue contact map. A set of *Escherichia coli* protein structures is retrieved from the RCSB Protein Data Bank (PDB), converted into Cα coordinate traces, represented as contact networks, and reconstructed using a ShRec3D-style shortest-path and classical multidimensional scaling (MDS) procedure. Reconstructed structures are compared with their corresponding experimental coordinate traces.

The analysis is a **structure-reconstruction and validation experiment**: the contact maps are generated from experimentally determined structures, and the reconstructed coordinates are compared with those same structures. 

## Research objectives

1. Assemble a reproducible expanded sample of 1,000 *E. coli* protein polymer entities from the RCSB PDB.
2. Extract residue-level Cα coordinates from the experimental structural files.
3. Build binary contact maps using one fixed distance threshold.
4. Reconstruct 3D residue coordinates from contact-network graph distances.
5. Quantify reconstruction performance using distance-based correlations and errors, and aligned coordinate RMSD.
6. Visualise original and reconstructed Cα traces for successful cases.

## Dataset and selection

The expanded experiment queries the RCSB Search API for experimental protein polymer entities whose source organism is *Escherichia coli* (taxonomy ID 562). The downloader selects 1,000 entities using random seed 42. The selected entities and download outcomes are recorded in `experiment_1000/ecoli_dataset/metadata/ecoli_protein_download_report.csv`. Multiple entities can share one mmCIF file, so the number of structure files is not expected to equal the number of selected entities. The RCSB result set can change over time; the downloaded report and structures are the definitive record of this run.

### Coordinate representation

Coordinates are read from RCSB mmCIF files using Biopython. For each selected polymer entity, the script identifies its associated structural chain(s), extracts **Cα atoms from standard amino-acid residues**, and retains the longest matching chain candidate. Each retained Cα coordinate represents one residue. The resulting coordinate table contains residue number, insertion code, residue name, and X/Y/Z positions in ångströms.

This is a Cα-backbone representation, not an all-atom representation. Water molecules and non-standard residues are excluded by the current extraction procedure. Coordinate validation outcomes for the expanded experiment are written to `experiment_1000/ecoli_dataset/metadata/ecoli_coordinate_validation_summary.csv`.

### Sequence deduplication

Canonical polymer sequences are read from the mmCIF entity-polymer records. Exact duplicate sequences are grouped, and the first occurrence is retained as the representative for reconstruction. This avoids processing repeated identical sequences, but it is **not** a sequence-homology or structural-similarity clustering procedure: related but non-identical sequences can remain in the dataset.

For the expanded experiment, the unique-protein table and FASTA file are saved under `experiment_1000/ecoli_dataset/metadata/` and `experiment_1000/ecoli_dataset/sequences/`.

## Methodology

### 1. Contact-map construction

For a protein with N retained Cα atoms, the Euclidean distance between residues i and j is calculated from their experimental coordinates:

`d(i,j) = ||r(i) - r(j)||₂`

The binary contact map is defined in the current implementation as:

`C(i,j) = 1 if d(i,j) < 8.0 Å; otherwise C(i,j) = 0.`

The diagonal is set to zero, and the map is symmetric. The threshold is fixed at 8.0 Å for all proteins; it is not tuned separately for individual structures. Contact maps and contact-density information are saved for each processed protein.

**Method-specific note:** the implementation uses a strict less-than comparison (`< 8.0 Å`). Confirm this convention against the exact contact definition in the reference paper supplied for the project before treating the implementation as an exact reproduction of that paper.

### 2. Contact network and graph distances

Each residue is represented by a graph node. An undirected edge is placed between two nodes when the corresponding entries in the binary contact map equal one. Connected components are checked before reconstruction. Proteins whose contact graph is disconnected are marked as `DISCONNECTED` and are not passed to shortest-path MDS.

For a connected graph, unweighted shortest-path distances are calculated between all node pairs. Every contact edge therefore has unit graph length. These graph distances are used as the input dissimilarities for the embedding step.

### 3. ShRec3D-style reconstruction using classical MDS

The shortest-path distance matrix is squared and double-centred to construct the classical MDS Gram matrix:

`B = -1/2 J D² J`

where D is the graph shortest-path distance matrix and J is the centring matrix. The symmetric Gram matrix is eigendecomposed. The three largest positive eigenvalues and their eigenvectors are retained to obtain a three-dimensional coordinate for each residue.

This is a **ShRec3D-style adaptation** using binary, unweighted contacts and unit-length graph edges. It should not be described as a complete reproduction of every detail of any particular ShRec3D or protein-specific reconstruction publication unless the implementation is checked against that paper's precise algorithm.

### 4. Structure comparison and evaluation

The reconstructed and experimental Cα traces are compared using the same residue ordering.

For each structure, pairwise Euclidean distances are calculated for all unique residue pairs (the upper triangle of the distance matrices, excluding the diagonal). The following distance-based metrics are computed:

- Pearson correlation between original and reconstructed pairwise distances.
- Spearman rank correlation between original and reconstructed pairwise distances.
- Mean absolute error (MAE), maximum absolute error, and root mean square error (RMSE) after a least-squares scalar adjustment of reconstructed pairwise distances.
- Aligned coordinate RMSD after centring and optimal rotation/reflection and scale adjustment of the reconstructed coordinates to the original coordinates.

The correlation coefficients describe agreement in pairwise-distance patterns. The scale-adjusted errors quantify differences in pairwise distances after one global scale factor. Aligned RMSD measures coordinate agreement after removing translation, rotation/reflection, and global scale differences; it is therefore not an unaligned absolute-coordinate error.

### 5. Aggregate statistics and visualisation

Successful reconstructions are summarised using mean, median, standard deviation, minimum, and maximum for the evaluation metrics. The plotting script creates distributions of Pearson correlation and aligned RMSD, a correlation-versus-RMSD scatter plot, and a per-protein RMSD plot. The visualisation script generates side-by-side 3D plots of the original and aligned reconstructed Cα traces, coloured by residue sequence position.

Failed and disconnected structures are retained in the per-protein summary with their status. Aggregate metric summaries are calculated only for rows with status `OK`; therefore, the number of successful reconstructions and the number excluded from metric aggregation must always be reported alongside aggregate results.

## Repository workflow

Run the scripts from the repository root, in this order:

| Script | Purpose |
|---|---|
| `06_download_ecoli_dataset.py` | Query RCSB, select 60 entities, download mmCIF files, and write the download report. |
| `07_validate_extract_coordinates.py` | Validate files and extract Cα coordinate CSVs. |
| `08_sequence_deduplication.py` | Extract canonical sequences and retain one representative per exact sequence. |
| `09_batch_shrec3d_ecoli.py` | Generate 8 Å contact maps, reconstruct connected contact networks, and calculate per-protein metrics. |
| `10_aggregate_reconstruction_statistics.py` | Calculate aggregate descriptive statistics for successful reconstructions. |
| `11_plot_reconstruction_results.py` | Generate summary plots. |
| `12_visualize_3d_reconstructions.py` | Generate original-versus-reconstructed 3D comparison figures. |
| `13_export_reconstruction_scores.py` | Export a per-protein CSV containing reconstruction metrics and the cohort-relative score. |

## Scientific results

The expanded run selected **1,000 *E. coli* protein entities**. The download report records 771 newly downloaded and 229 already-downloaded entries. Coordinate validation succeeded for **990 entities**; **10** were classified as `LOW_CA_COUNT`. No coordinate-extraction failures were recorded. Exact-sequence deduplication of the 990 validated entries retained **449 unique sequence representatives** and identified **541 exact duplicates**. This is exact sequence deduplication, not homology clustering.

The reconstruction summary contains 449 representative proteins: **445 status-OK reconstructions** and **4 `DISCONNECTED` contact graphs**. Aggregate statistics are calculated only for the 445 successful reconstructions.

For successful reconstructions, mean Pearson correlation was **0.9474** (median 0.9575; SD 0.0344; range 0.8022–0.9915), and mean Spearman correlation was **0.9502** (median 0.9565; SD 0.0272; range 0.8201–0.9889). Mean aligned RMSD was **5.85 Å** (median 4.80 Å; SD 3.51 Å; range 2.04–21.40 Å). Mean distance RMSE was **3.85 Å** (median 3.07 Å), and mean MAE was **2.95 Å** (median 2.35 Å).

The Pearson-versus-RMSD analysis showed a moderate negative association (r = **−0.56**). Most proteins cluster at high correlation and lower RMSD, but the metrics do not produce a perfect good/bad separation. In particular, **20 successful proteins** have Pearson correlation ≥ 0.95 and aligned RMSD > 8 Å. Thus, high pairwise-distance correlation alone does not guarantee close coordinate-level reconstruction. The composite score in `reconstruction_scores.csv` is a cohort-relative ranking aid, not an absolute correctness threshold.

## Expanded experiment folder layout

The 1,000-entity experiment is isolated under `experiment_1000/`. Scripts 06–08 write dataset files and metadata there; scripts 09–13 write reconstruction results, plots, aggregate statistics, and scores under `experiment_1000/results_ecoli_8A/`. The repository-root `ecoli_dataset/` and `results_ecoli_8A/` folders are retained for the earlier 500-protein baseline. Keep these paths separate when running or comparing experiments.

## Limitations

1. **Cα-only representation:** the method reconstructs a residue-level Cα trace, not full atomic coordinates, side chains, or chemically refined protein structures.
2. **Single fixed threshold:** only an 8.0 Å contact threshold is used. Reconstruction quality may depend on threshold choice, and the strict `< 8.0 Å` convention should be checked against the project reference paper.
3. **Binary, unweighted graph:** all contacts are assigned equal unit edge length. The graph shortest-path distance is therefore not the same as the original Euclidean distance and discards information about how close a contacting pair is.
4. **Disconnected networks:** disconnected contact graphs cannot be embedded by the current all-pairs shortest-path workflow and are excluded from successful reconstruction metrics. The reported success rate must be interpreted with this exclusion in mind.
5. **Exact-sequence deduplication only:** identical sequences are removed, but homologous or structurally redundant proteins with non-identical sequences may remain.
6. **Alignment affects RMSD:** the reported aligned RMSD includes optimal global scale and rotation/reflection adjustment. It measures shape agreement after alignment, not absolute placement or native scale recovery.
7. **Pairwise observations are dependent:** the many residue-pair distances within one protein are not statistically independent. Correlation p-values should therefore be interpreted cautiously and should not be treated as independent experimental replicates.
8. **Experimental structure and chain selection:** only one model is used, and the longest matching chain candidate is retained for each entity. Missing residues, unresolved segments, alternate conformations, and differences between experimental constructs may affect comparisons.
9. **Dataset scope:** the sample is a seeded selection from the RCSB query results available at download time, not a random sample from all possible protein sequences or organisms.

## Output folders

The main generated folders are:

- `ecoli_dataset/` and `results_ecoli_8A/` — retained earlier 500-protein baseline data and outputs.
- `experiment_1000/ecoli_dataset/cif_files/` — mmCIF structures for the expanded 1,000-entity run.
- `experiment_1000/ecoli_dataset/coordinates/` — validated Cα coordinate tables.
- `experiment_1000/ecoli_dataset/metadata/` — download, validation, deduplication, and unique-protein reports.
- `experiment_1000/ecoli_dataset/sequences/` — sequence FASTA and related files.
- `experiment_1000/results_ecoli_8A/contact_maps/` — binary contact maps.
- `experiment_1000/results_ecoli_8A/reconstructed_coordinates/` — reconstructed and aligned coordinates.
- `experiment_1000/results_ecoli_8A/plots/` — statistical plots for the expanded run.
- `experiment_1000/results_ecoli_8A/reconstruction_scores.csv` — per-protein reconstruction metrics and cohort-relative score.
- `experiment_1000/results_ecoli_8A/aggregate_reconstruction_statistics.csv` — aggregate statistics for successful reconstructions.

## Reproducibility

The selection script uses random seed 42. For reproducible reporting, retain the RCSB download report, coordinate-validation report, deduplication report, per-protein reconstruction summary, aggregate statistics, and generated figures from the same run. RCSB entries and metadata can change, so the exact downloaded files and reports are the definitive record of a particular analysis.

## Expanded dataset run (supervisor request)

The original 500-protein baseline is retained in the repository-root dataset and results folders. The expanded experiment uses separate paths under `experiment_1000/` so its inputs and outputs do not overwrite the baseline. In this branch, the downloader selection size is configurable through `NUMBER_OF_PROTEINS` (default: 500) and the sampling seed through `RANDOM_SEED` (default: 42). The recorded expanded run used 1,000 entities.

Run the existing pipeline in this order from the repository root:

```bash
# macOS/Linux
NUMBER_OF_PROTEINS=1000 python 06_download_ecoli_dataset.py
python 07_validate_extract_coordinates.py
python 08_sequence_deduplication.py
python 09_batch_shrec3d_ecoli.py
python 10_aggregate_reconstruction_statistics.py
python 11_plot_reconstruction_results.py
python 13_export_reconstruction_scores.py
```

On Windows PowerShell, set the variable first:
```powershell
$env:NUMBER_OF_PROTEINS = "1000"
python 06_download_ecoli_dataset.py
```

The reconstruction script now requests only the three largest MDS eigenpairs
rather than calculating the full eigenspectrum. This reduces the eigensolver
workload for larger proteins while retaining the same classical-MDS formulation.
The final score CSV is saved at `experiment_1000/results_ecoli_8A/reconstruction_scores.csv` and contains raw Pearson correlation and aligned RMSD alongside a cohort-relative composite score based on equal-weight percentile ranks.
The composite is for ranking within this dataset, not an absolute correctness
threshold; the RMSD-versus-correlation scatter plot should be inspected before
assigning good/bad reconstruction classes.

## Author

**Ishini Nayanathara Langappuli**

Research project: *3D Protein Structure Representation via Contact Maps*
