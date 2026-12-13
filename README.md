# 3D Protein Structure Representation via Contact Maps

**Reconstruction of *E. coli* Cα Backbones Using Graph Shortest Paths and Classical Multidimensional Scaling**

## 1. Project Overview

This project investigates the reconstruction of three-dimensional protein structures from binary contact maps.

The workflow uses experimentally determined *Escherichia coli* protein structures obtained from the Research Collaboratory for Structural Bioinformatics Protein Data Bank (RCSB PDB). Cα coordinates are extracted from the structures and converted into binary contact maps. These contact maps are then represented as undirected graphs, and three-dimensional coordinates are reconstructed using graph shortest paths and classical Multidimensional Scaling (MDS).

The reconstructed structures are evaluated by comparing their pairwise distances and aligned coordinates with the original structures.

This is a contact-map-based reconstruction experiment using known structures as input, rather than de novo protein folding from amino acid sequences.

## 2. Expanded Dataset: 1,000 Protein Entities

The expanded experiment increases the dataset from the original smaller dataset to 1,000 selected *E. coli* protein entities.

The expanded experiment is stored separately in the `experiment_1000/` directory to preserve the earlier baseline dataset and its results.

### 2.1 Dataset Statistics

The dataset was obtained using the RCSB PDB with the *E. coli* taxonomy identifier (562).

The following results were obtained:

| Dataset processing stage | Number |
|---|---:|
| Selected protein entities | 1,000 |
| Successfully validated and extracted | 990 |
| Low Cα atom count | 10 |
| Failed coordinate extraction | 0 |
| Unique sequences after deduplication | 449 |
| Exact duplicate sequences removed | 541 |

Exact sequence deduplication was applied to avoid reconstructing identical protein sequences multiple times. This procedure retains one representative for each identical sequence and does not perform homology-based clustering.

### 2.2 Reconstruction Statistics

The reconstruction pipeline was applied to the 449 unique protein sequences.

| Reconstruction outcome | Number |
|---|---:|
| Successful reconstructions | 445 |
| Disconnected contact graphs | 4 |
| Total unique sequences processed | 449 |

The reconstruction success rate was approximately 99.1% among the 449 unique sequence representatives.

The output retained the four disconnected contact graphs as unsuccessful reconstruction cases.

## 3. Methodology

### 3.1 Dataset Acquisition

Protein structures were obtained from the RCSB PDB using the *E. coli* taxonomy identifier (562).

The dataset selection workflow uses a configured random seed to support reproducibility.

### 3.2 Coordinate Extraction and Validation

The mmCIF structure files were processed using Biopython.

Cα coordinates were extracted from standard amino acid residues. Coordinate validation was performed to identify structures with insufficient Cα atoms or unavailable coordinate information.

### 3.3 Sequence Deduplication

Protein sequences were compared using exact sequence matching.

Duplicate sequences were removed, retaining one representative per unique sequence.

### 3.4 Contact Map Generation

A binary contact map was constructed using an 8 Å Cα distance threshold.

The contact matrix is defined as:

$$
C_{ij} =
\begin{cases}
1, & \text{if } d_{ij} < 8.0\,\text{\AA},\\
0, & \text{otherwise}.
\end{cases}
$$

where $d_{ij}$ represents the Euclidean distance between residues $i$ and $j$.

The matrix is symmetric, with zero diagonal entries.

### 3.5 Graph Representation

Each residue is represented as a graph node, and each contact is represented as an undirected, unit-weight edge.

Graph connectivity is checked before calculating shortest-path distances.

Disconnected graphs are excluded from the complete shortest-path and MDS reconstruction procedure.

### 3.6 Shortest-Path Calculation

For connected graphs, all-pairs shortest-path distances are calculated using the unweighted graph representation.

These graph distances provide the input for the subsequent multidimensional scaling procedure.

### 3.7 Three-Dimensional Reconstruction Using Classical MDS

Classical Multidimensional Scaling is applied to embed the shortest-path distance matrix into three dimensions.

The double-centred matrix is calculated as:

$$
B = -\frac{1}{2}JD^{2}J
$$

where:

- $B$ is the double-centred matrix.
- $D$ is the shortest-path distance matrix.
- $D^2$ is the element-wise squared distance matrix.
- $J$ is the centring matrix, defined as:

$$
J = I - \frac{1}{n}\mathbf{1}\mathbf{1}^{T}
$$

where $I$ is the identity matrix, $\mathbf{1}$ is a column vector of ones, and $n$ is the number of residues.

The three largest positive eigenvalues and their corresponding eigenvectors are used to obtain the reconstructed three-dimensional coordinates.

The implemented approach is a ShRec3D-style adaptation based on graph shortest paths and classical MDS.

## 4. Reconstruction Evaluation

The reconstructed structures are evaluated using the following metrics:

- **Pearson correlation:** Measures the linear association between original and reconstructed pairwise distances.
- **Spearman correlation:** Measures the rank correlation between pairwise distances.
- **Mean Absolute Error (MAE):** Measures the average absolute pairwise-distance error.
- **Maximum Absolute Error:** Measures the largest absolute pairwise-distance error.
- **Distance RMSE:** Measures the root mean square pairwise-distance error.
- **Aligned RMSD:** Measures coordinate-level deviation after structural alignment.

Both pairwise-distance agreement and coordinate-level accuracy are considered when evaluating reconstruction quality.

## 5. Results: Expanded 1,000-Entity Experiment

The aggregate statistics below were calculated using the 445 successfully reconstructed proteins.

| Evaluation metric | Mean | Median | Standard deviation |
|---|---:|---:|---:|
| Pearson correlation | 0.9474 | 0.9575 | 0.0344 |
| Spearman correlation | 0.9502 | 0.9565 | 0.0272 |
| Aligned RMSD (Å) | 5.8531 | 4.8049 | 3.5102 |
| Distance RMSE (Å) | 3.8531 | 3.0684 | 2.4135 |
| Mean Absolute Error (Å) | 2.9480 | 2.3453 | 1.9001 |

### 5.1 Distribution of Pearson Correlation

The Pearson correlation distribution indicates generally strong agreement between the original and reconstructed pairwise distances.

The mean Pearson correlation was approximately 0.947, with a median of 0.958.

### 5.2 Distribution of Aligned RMSD

The aligned RMSD distribution shows variation in coordinate-level reconstruction accuracy.

The mean aligned RMSD was approximately 5.85 Å, while the median was approximately 4.80 Å.

The distribution is right-skewed, indicating that a smaller group of proteins has considerably larger reconstruction errors.

### 5.3 Pearson Correlation versus Aligned RMSD

The relationship between Pearson correlation and aligned RMSD was investigated to determine whether correctly and poorly reconstructed proteins form clearly distinguishable groups.

A moderate negative association was observed between the two metrics (Pearson correlation versus aligned RMSD: r = -0.564).

Most proteins were concentrated in the region of high Pearson correlation and relatively low RMSD. However, the scatter plot did not reveal a clear separation into two distinct reconstruction-quality groups.

Importantly, 20 proteins showed Pearson correlation values of at least 0.95 while having aligned RMSD values greater than 8 Å.

This demonstrates that high pairwise-distance correlation does not necessarily guarantee accurate three-dimensional coordinate reconstruction.

### 5.4 Ranked Reconstruction Error Across Proteins

The aligned RMSD values were sorted from lowest to highest to produce a ranked reconstruction-error plot.

This visualization includes all 445 successfully reconstructed proteins without displaying individual protein labels, avoiding the overlapping labels in the previous version.

The mean RMSD (5.85 Å) and median RMSD (4.80 Å) are indicated by reference lines.

The ranked plot provides a clearer overview of the distribution of reconstruction errors and highlights the proteins with comparatively larger RMSD values.

## 6. Per-Protein Reconstruction Scores

The file `reconstruction_scores.csv` contains the reconstruction metrics and scores for the 449 unique protein representatives.

The exported score combines the Pearson correlation percentile and the inverse aligned-RMSD quality percentile using equal weighting.

The resulting score ranges from 0 to 100 and provides a relative ranking within the current dataset.

It should be interpreted as a cohort-relative reconstruction score, not as an absolute probability or universal measure of structural accuracy.

## 7. Repository Structure

The expanded experiment is organised separately from the earlier baseline dataset.

```text
3D-Protein-Structure-Representation-via-Contact-Maps/
│
├── ecoli_dataset/
│   ├── cif_files/
│   ├── coordinates/
│   └── metadata/
│
├── results_ecoli_8A/
│   ├── contact_maps/
│   ├── reconstructed_coordinates/
│   └── plots/
│
├── experiment_1000/
│   │
│   ├── ecoli_dataset/
│   │   ├── cif_files/
│   │   ├── coordinates/
│   │   └── metadata/
│   │
│   └── results_ecoli_8A/
│       ├── contact_maps/
│       ├── reconstructed_coordinates/
│       ├── plots/
│       ├── 3D_visualizations/
│       ├── ecoli_shrec3d_8A_summary.csv
│       ├── aggregate_reconstruction_statistics.csv
│       └── reconstruction_scores.csv
│
├── 06_download_ecoli_dataset.py
├── 07_validate_extract_coordinates.py
├── 08_sequence_deduplication.py
├── 09_batch_shrec3d_ecoli.py
├── 10_aggregate_reconstruction_statistics.py
├── 11_plot_reconstruction_results.py
├── 12_visualize_reconstructed_structures.py
├── 13_export_reconstruction_scores.py
│
├── README.md
└── .gitignore
```

The original `ecoli_dataset/` and `results_ecoli_8A/` folders preserve the earlier baseline experiment. The expanded experiment uses the separate `experiment_1000/` directory.

## 8. Running the Expanded Experiment

The following instructions assume Windows, Python, and VS Code.

Open the repository folder in VS Code and open a PowerShell terminal.

Make sure the terminal is located in the repository root directory.

### Step 1: Install the required Python packages

```powershell
pip install numpy pandas scipy matplotlib biopython requests
```

### Step 2: Configure the dataset size

Set the number of selected protein entities to 1,000:

```powershell
$env:NUMBER_OF_PROTEINS = "1000"
```

The environment variable must be set before executing the download script.

### Step 3: Run the dataset acquisition script

```powershell
python 06_download_ecoli_dataset.py
```

### Step 4: Validate and extract coordinates

```powershell
python 07_validate_extract_coordinates.py
```

### Step 5: Perform sequence deduplication

```powershell
python 08_sequence_deduplication.py
```

### Step 6: Perform batch reconstruction

```powershell
python 09_batch_shrec3d_ecoli.py
```

### Step 7: Calculate aggregate reconstruction statistics

```powershell
python 10_aggregate_reconstruction_statistics.py
```

### Step 8: Generate reconstruction plots

```powershell
python 11_plot_reconstruction_results.py
```

### Step 9: Generate three-dimensional visualizations

```powershell
python 12_visualize_reconstructed_structures.py
```

### Step 10: Export per-protein reconstruction scores

```powershell
python 13_export_reconstruction_scores.py
```

**Important:** The scripts for the expanded experiment must use the `experiment_1000/ecoli_dataset/` and `experiment_1000/results_ecoli_8A/` paths. This ensures that the expanded experiment does not overwrite the earlier baseline outputs.

## 9. Main Output Files

The main output files generated by the pipeline are:

| File | Description |
|---|---|
| `ecoli_protein_download_report.csv` | Protein entity selection and structure download information |
| `ecoli_coordinate_validation_summary.csv` | Coordinate extraction and validation results |
| `ecoli_sequence_deduplication_report.csv` | Exact sequence deduplication results |
| `ecoli_unique_proteins.csv` | Unique protein sequence representatives |
| `ecoli_shrec3d_8A_summary.csv` | Individual reconstruction metrics and status |
| `aggregate_reconstruction_statistics.csv` | Aggregate reconstruction statistics |
| `reconstruction_scores.csv` | Per-protein reconstruction scores |

The plots are saved in:

`experiment_1000/results_ecoli_8A/plots/`

The main visualizations include:

1. Distribution of Pearson Correlation.
2. Distribution of Aligned RMSD.
3. Pearson Correlation versus Aligned RMSD.
4. Ranked RMSD Across Successful Reconstructions.

## 10. Discussion and Limitations

The expanded experiment demonstrates that the graph-shortest-path and classical-MDS pipeline can be applied to hundreds of unique *E. coli* protein sequences.

The results show generally strong pairwise-distance correlations. However, coordinate-level reconstruction accuracy varies considerably across proteins.

The Pearson correlation and aligned RMSD metrics provide different information. Correlation evaluates the association between pairwise distances, whereas aligned RMSD evaluates coordinate-level deviations after alignment.

Consequently, a protein may have a high correlation while still showing relatively large coordinate reconstruction errors.

Several limitations should be considered:

- Only Cα backbone coordinates are used.
- Binary contact maps discard exact pairwise-distance information.
- A single 8 Å contact threshold is applied.
- Exact sequence deduplication is used instead of homology-based clustering.
- Disconnected contact graphs cannot be processed using the complete all-pairs shortest-path procedure.
- Protein chain selection and coordinate availability may influence the dataset.
- The exported reconstruction score is relative to the selected dataset.

Future work could investigate alternative contact thresholds, weighted contact maps, sequence-separation restrictions, and larger or independent protein datasets.

## 11. Conclusion

This project developed and evaluated a computational pipeline for reconstructing three-dimensional protein structures from binary contact maps using graph shortest paths and classical Multidimensional Scaling.

The expanded experiment selected 1,000 *E. coli* protein entities, of which 990 passed coordinate validation. After exact sequence deduplication, 449 unique protein sequences remained, and 445 were successfully reconstructed.

The results demonstrated generally strong pairwise-distance correlations, with a mean Pearson correlation of approximately 0.947. However, the aligned RMSD analysis showed considerable variation in coordinate-level reconstruction accuracy.

The RMSD-versus-correlation analysis revealed that high correlation does not always correspond to accurate three-dimensional reconstruction. This highlights the importance of evaluating reconstructed structures using multiple complementary metrics.

## 12. References

1. Duarte, J. M. et al. (2010). Optimal contact definition for reconstruction of Contact Maps. *BMC Bioinformatics*, 11, 283.
2. Adhikari, B. and Cheng, J. (2016). Protein Residue Contacts and Prediction Methods. *Methods in Molecular Biology*, 1415, 463–476.
3. Di Lena, P. et al. (2009). On the Reconstruction of Three-dimensional Protein Structures from Contact Maps. *Algorithms*, 2(1), 76–92.
4. Vassura, M. et al. (2008). Reconstruction of 3D structures from protein contact maps. *IEEE/ACM Transactions on Computational Biology and Bioinformatics*, 5(3), 357–367.
5. Cock, P. J. A. et al. (2009). Biopython: freely available Python tools for computational molecular biology and bioinformatics. *Bioinformatics*, 25(11), 1422–1423.
6. Berman, H. M. et al. (2000). The Protein Data Bank. *Nucleic Acids Research*, 28(1), 235–242.
7. Torgerson, W. S. (1952). Multidimensional scaling: I. Theory and method. *Psychometrika*, 17, 401–419.
