# 3D Protein Structure Representation via Contact Maps

## Project overview

This project investigates how much information about a protein's three-dimensional (3D) Cα backbone can be recovered from a binary residue contact map. A set of *Escherichia coli* protein structures is retrieved from the RCSB Protein Data Bank (PDB), converted into Cα coordinate traces, represented as contact networks, and reconstructed using a ShRec3D-style shortest-path and classical multidimensional scaling (MDS) procedure. Reconstructed structures are compared with their corresponding experimental coordinate traces.

The analysis is a **structure-reconstruction and validation experiment**: the contact maps are generated from experimentally determined structures, and the reconstructed coordinates are compared with those same structures. 

## Research objectives

1. Assemble a reproducible sample of 60 *E. coli* protein polymer entities from the RCSB PDB.
2. Extract residue-level Cα coordinates from the experimental structural files.
3. Build binary contact maps using one fixed distance threshold.
4. Reconstruct 3D residue coordinates from contact-network graph distances.
5. Quantify reconstruction performance using distance-based correlations and errors, and aligned coordinate RMSD.
6. Visualise original and reconstructed Cα traces for successful cases.

## Dataset and selection

The dataset script queries the RCSB Search API for experimental protein polymer entities whose source organism is *Escherichia coli*. The organism taxonomy identifier is 562. It selects 60 entity identifiers using Python's random number generator with seed 42, then downloads the corresponding mmCIF structure files. Several entities may belong to the same PDB entry, so the number of downloaded structure files can be smaller than the number of selected entities.

The selected entities and download outcomes are recorded in `ecoli_dataset/metadata/ecoli_protein_download_report.csv`. The selection is reproducible for a fixed set and ordering of RCSB search results; the live RCSB database may change over time.

### Coordinate representation

Coordinates are read from RCSB mmCIF files using Biopython. For each selected polymer entity, the script identifies its associated structural chain(s), extracts **Cα atoms from standard amino-acid residues**, and retains the longest matching chain candidate. Each retained Cα coordinate represents one residue. The resulting coordinate table contains residue number, insertion code, residue name, and X/Y/Z positions in ångströms.

This is a Cα-backbone representation, not an all-atom representation. Water molecules and non-standard residues are excluded by the current extraction procedure. Coordinate validation outcomes are written to `ecoli_dataset/metadata/ecoli_coordinate_validation_summary.csv`.

### Sequence deduplication

Canonical polymer sequences are read from the mmCIF entity-polymer records. Exact duplicate sequences are grouped, and the first occurrence is retained as the representative for reconstruction. This avoids processing repeated identical sequences, but it is **not** a sequence-homology or structural-similarity clustering procedure: related but non-identical sequences can remain in the dataset.

The unique-protein table and FASTA file are saved under `ecoli_dataset/metadata/` and `ecoli_dataset/sequences/`.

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

## Scientific results

In the recorded run, the workflow began with **60 selected *E. coli* protein entities**, corresponding to **56 distinct mmCIF structure files**. Following coordinate validation and exact-sequence deduplication, **54 unique protein entries** were successfully reconstructed and visualised. The 3D visualisation status report recorded 54 successful figures and no visualisation failures for those successful reconstructions.

Two candidate structures were excluded from successful reconstruction because their contact graphs were disconnected. The reconstruction and aggregate-statistics scripts explicitly distinguish these cases from successful structures; aggregate correlation and error summaries are calculated only for proteins with status `OK`.

The results demonstrate that the implemented pipeline can produce 3D Cα embeddings from threshold-derived contact networks for the successfully connected cases. The per-protein correlation, distance-error, and aligned-RMSD values should be interpreted together: high correlation indicates preservation of relative pairwise-distance patterns, while RMSD and scale-adjusted errors quantify geometric disagreement after alignment or scaling. The numerical aggregate values should be taken directly from `aggregate_reconstruction_statistics.csv` and `ecoli_shrec3d_8A_summary.csv` generated by the final run, rather than inferred from the number of successful reconstructions.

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

- `ecoli_dataset/cif_files/` — downloaded mmCIF structures.
- `ecoli_dataset/coordinates/` — extracted Cα coordinate tables.
- `ecoli_dataset/metadata/` — selection, validation, and deduplication reports.
- `ecoli_dataset/sequences/` — sequence FASTA and related files.
- `results_ecoli_8A/contact_maps/` — binary contact maps.
- `results_ecoli_8A/reconstructed_coordinates/` — reconstructed and aligned coordinates.
- `results_ecoli_8A/plots/` — statistical plots.
- `results_ecoli_8A/3D_visualizations/` — 3D comparison figures and visualisation status report.

## Reproducibility

The selection script uses random seed 42. For reproducible reporting, retain the RCSB download report, coordinate-validation report, deduplication report, per-protein reconstruction summary, aggregate statistics, and generated figures from the same run. RCSB entries and metadata can change, so the exact downloaded files and reports are the definitive record of a particular analysis.

## Expanded dataset run (supervisor request)

The original dataset downloader selected 60 entities. For the larger follow-up
analysis, the selection size is configurable through the `NUMBER_OF_PROTEINS`
environment variable (default: 500) and the deterministic sampling seed through
`RANDOM_SEED` (default: 42). Begin with 500 candidates; increase to 1000 after
checking download/validation yield and runtime.

Run the existing pipeline in this order from the repository root:

```bash
# macOS/Linux
NUMBER_OF_PROTEINS=500 python 06_download_ecoli_dataset.py
python 07_validate_extract_coordinates.py
python 08_sequence_deduplication.py
python 09_batch_shrec3d_ecoli.py
python 10_aggregate_reconstruction_statistics.py
python 11_plot_reconstruction_results.py
python 13_export_reconstruction_scores.py
```

On Windows PowerShell, set the variable first:
```powershell
$env:NUMBER_OF_PROTEINS = "500"
python 06_download_ecoli_dataset.py
```

The reconstruction script now requests only the three largest MDS eigenpairs
rather than calculating the full eigenspectrum. This reduces the eigensolver
workload for larger proteins while retaining the same classical-MDS formulation.
The final score CSV contains raw Pearson correlation and aligned RMSD alongside
a transparent cohort-relative composite score (equal-weight percentile ranks).
The composite is for ranking within this dataset, not an absolute correctness
threshold; the RMSD-versus-correlation scatter plot should be inspected before
assigning good/bad reconstruction classes.

## Author

**Ishini Nayanathara Langappuli**

Research project: *3D Protein Structure Representation via Contact Maps*
