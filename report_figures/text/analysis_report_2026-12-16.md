# Mouse lung single-cell RNA-seq: preliminary major cell-type annotation

**Report date:** 16 December 2026. **Scope:** consolidation of the existing
uncorrected-PCA clustering (resolution 0.6, 40 clusters) into 15 preliminary
major cell types, using only previously computed marker and annotation
evidence. No QC, doublet detection, normalization, PCA, clustering, UMAP,
marker testing, or enrichment step was rerun for this report; the new stage
performed metadata assignment, aggregation, and visualization only.

The GitHub copy of this report includes the embedded figures and small tables.
Links to large objects and PDFs require access to the project directory on RED,
`/share/lab_teng/naimafahmi/projects/mouse_multimodal`.

## 1. Data and prior processing

Eight Cell Ranger filtered matrices (mouse, `refdata-gex-GRCm39-2024-A`) were
processed in the earlier pipeline stages, which are documented in detail in
[analysis_report_2026-12-20.md](analysis_report_2026-12-20.md) and the
[project README](README.md). In brief:

| Stage | Method | Key settings |
|---|---|---|
| Per-sample QC | `scuttle::isOutlier` | 3 MADs; lower cutoffs on log counts and genes, upper cutoff on mitochondrial % |
| Doublets | `scDblFinder` per capture | default 10x doublet-rate assumptions; doublets removed |
| Merge | Seurat v5 | 122,076 cells; raw counts retained in `RNA` counts layer |
| Normalization | `LogNormalize`, scale 10,000 | 3,000 VST variable genes, scaled |
| PCA | 50 components | PCs 1–30 used downstream; seed `20261214` |
| Graph and clustering | SNN on PCs 1–30, Louvain | resolution 0.6 selected as exploratory baseline (40 clusters) |
| UMAP | on PCs 1–30 | reduction `umap_pca` |
| Markers | `FindAllMarkers`, Wilcoxon | positive only, `min.pct 0.1`, `logfc.threshold 0.25` |
| Annotation evidence | CellMarker enrichment, UCell, SingleR | see section 3 |

Cell retention per sample after QC and doublet removal:

| Label | Sample ID | Input cells | Retained | Retained % |
|---|---:|---:|---:|---:|
| A | 1916 | 26,315 | 19,586 | 74.4 |
| B | 1992 | 23,305 | 16,973 | 72.8 |
| C | 1993 | 18,211 | 13,727 | 75.4 |
| D | 1996 | 15,765 | 12,088 | 76.7 |
| E | 2012 | 16,926 | 13,284 | 78.5 |
| F | 2010 | 16,941 | 13,154 | 77.6 |
| G | 2161 | 21,288 | 16,622 | 78.1 |
| H | 2141 | 21,321 | 16,642 | 78.1 |
| **Total** | | **160,072** | **122,076** | **76.3** |

Sample labels A–H identify captures only. Group and genotype fields in
[sample_metadata.csv](sample_metadata.csv) are still empty, so no condition
comparisons are made in this report.

## 2. Methods for this report

Stage script: [09_report_2026-12-16.R](09_report_2026-12-16.R), run as Slurm
job `25456079` via [09_report_2026-12-16.sbatch](09_report_2026-12-16.sbatch).

1. The existing joint object
   `results/03_joint_embeddings/joint_pca_harmony.rds` was loaded. Only its
   `pca_snn_res.0.6` cluster column, `umap_pca` reduction, and RNA layers were
   used. The file is unchanged.
2. A cluster-to-cell-type mapping with a confidence level and review note for
   each cluster
   ([annotations/major_celltypes_pca_0.6_2026-12-16.csv](annotations/major_celltypes_pca_0.6_2026-12-16.csv))
   was assigned to cells as metadata columns `major_cell_type`,
   `major_cell_type_confidence`, `major_cell_type_source`, and
   `major_cell_type_status = "preliminary"`. The cluster factor was also stored
   as `pca_cluster_0.6`.
3. Figures and tables were generated from that metadata: UMAPs, canonical
   marker dot plots (using the 14 four-gene signatures saved by the evidence
   stage), per-sample counts and percentages, stacked bars, a heatmap, and the
   mean per-cluster detection rate of each canonical signature.
4. The annotated object was saved separately as
   `results/09_report_2026-12-16/joint_pca_major_cell_types.rds`.

The mapping was decided from the evidence in section 3 using these rules:

- **CellMarker** over-representation was the primary reference. The
  best-ranked set and the most specific set in the top three were considered,
  because large generic sets (e.g. 183-gene *Monocyte*, 343-gene *Epithelial
  cell*) rank first by size for many clusters.
- **Canonical lineage markers** (dot plot, section 4.3) and the cluster's own
  top markers were required to be consistent with the CellMarker call.
- **UCell** signature means and **SingleR** labels were used as cross-checks.
  SingleR's `MouseRNAseqData` reference lacks lung epithelial, erythroid,
  platelet, and plasma labels, so its output was treated as uninformative
  where it disagreed with marker evidence for those lineages.
- Confidence **high**: all sources agree and the lineage markers are strong.
  **Moderate**: lineage call is supported but at least one of the following
  applies: a sample-restricted cluster, atypical top markers, conflicting
  off-lineage signal, weak detection of lineage markers, or a cell-cycle
  dominated profile. **Low**: no consistent lineage evidence; such clusters
  are labelled `Unresolved`.

Confidence summary: **64.4%** of cells (78,615) are in high-confidence
clusters, **34.3%** (41,891) in moderate-confidence clusters, and **1.3%**
(1,570) are unresolved.
[confidence_summary.csv](results/09_report_2026-12-16/confidence_summary.csv)

## 3. Annotation evidence per cluster

All evidence is reused from the completed stages
([05_markers/pca_0.6](results/05_markers/pca_0.6/),
[06_annotation_evidence/pca_0.6](results/06_annotation_evidence/pca_0.6/)):

- *CellMarker*: hypergeometric over-representation of each cluster's
  significant markers (Bonferroni p < 0.05) in 190 CellMarker mouse gene sets
  (lung tissue and immune tissues), background 33,670 gene symbols, BH
  adjustment within cluster. Numbers are overlap/set size.
- *Selected markers*: the cluster's highest-fold-change `FindAllMarkers` genes
  detected in at least 50% of its cells.
- *UCell*: highest-scoring of 14 canonical four-gene signatures (mean per
  cluster). The Alveolar_II signature (Sftpc/Sftpb/Sftpa1/Abca3) is the top
  signature in 18 clusters including lymphocyte and endothelial clusters,
  consistent with ambient surfactant RNA, and was not used to call type II
  cells on its own.
- *SingleR*: cluster-level label against `celldex::MouseRNAseqData` with the
  gap to the second-best label (Δ).

Confidence levels other than *high* are shown in bold. The full mapping with
review notes is in
[cluster_to_major_cell_type.csv](results/09_report_2026-12-16/cluster_to_major_cell_type.csv).

| Cluster | Cells (%) | Top sample | CellMarker best set | Most specific set in top 3 | Selected markers | Top UCell | SingleR (Δ) | Assigned type | Confidence |
|---:|---:|---|---|---|---|---|---|---|---|
| 0 | 14,917 (12.2) | F 21% | lung: Immune cell 45/67, p=2e-32 | — | Ccn3, Slc39a2, Gal, Chil3 | Myeloid 0.55 | Macrophages (0.25) | Macrophages | high |
| 1 | 9,855 (8.1) | H 27% | immune: Macrophage 67/188, p=3e-25 | lung: B cell 17/21 | Cd79a, Ms4a1, Iglc3, Iglc2 | B_cell 0.71 | B cells (0.14) | B cells | high |
| 2 | 7,013 (5.7) | A 100% | lung: Neutrophil 27/42, p=8e-25 | — | Cxcl3, Ccl3, G0s2, Acod1 | Neutrophil 0.48 | Granulocytes (0.26) | Neutrophils | **moderate** |
| 3 | 6,230 (5.1) | C 62% | lung: Epithelial cell 190/343, p=5e-87 | — | Cidea, Fst, Eps8l3, S100a14 | Epithelial 0.92 | Endothelial cells (0.26) | Epithelial cells | high |
| 4 | 5,774 (4.7) | F 17% | lung: Endothelial cell 146/163, p=4e-117 | immune: Endothelial cell 15/21 | Gja4, Gpihbp1, Fam110d, Plvap | Endothelial 0.67 | Endothelial cells (0.13) | Endothelial cells | high |
| 5 | 5,654 (4.6) | D 24% | lung: Immune cell 54/67, p=2e-56 | lung: Macrophage 47/72 | C1qa, C1qc, C1qb, Apoe | Myeloid 0.71 | Macrophages (0.15) | Macrophages | high |
| 6 | 5,048 (4.1) | B 21% | immune: Monocyte 47/183, p=2e-14 | lung: T cell 17/29 | Lef1, Dusp10, Tcf7, Prkcq | Alveolar_II 0.47 | T cells (0.06) | T cells | **moderate** |
| 7 | 4,856 (4.0) | B 38% | lung: Neutrophil 28/42, p=1e-27 | — | Retnlg, S100a8, S100a9, Ifitm1 | Neutrophil 0.61 | Granulocytes (0.53) | Neutrophils | high |
| 8 | 4,844 (4.0) | A 99% | lung: Epithelial cell 85/343, p=1e-23 | — | F3, Epcam, Ctla2a, Krt19 | Epithelial 0.71 | Macrophages (0.01) | Epithelial cells | **moderate** |
| 9 | 4,593 (3.8) | G 27% | lung: Epithelial cell 136/343, p=5e-57 | lung: Type II pneumocyte 18/31 | Ank3, Cacna1c, Thsd4, Itga9 | Alveolar_II 0.72 | Macrophages (0.16) | Epithelial cells | **moderate** |
| 10 | 3,856 (3.2) | D 18% | lung: Immune cell 55/67, p=2e-54 | — | Adgre4, Ifitm6, Clec4a1, F13a1 | Myeloid 0.69 | Monocytes (0.34) | Monocytes | high |
| 11 | 3,797 (3.1) | G 32% | immune: Macrophage 48/188, p=1e-15 | — | Fabp5, S100a1, Atp6v0d2, Ftl1 | Alveolar_II 0.62 | Macrophages (0.27) | Macrophages | **moderate** |
| 12 | 3,498 (2.9) | B 25% | immune: Monocyte 54/183, p=3e-21 | immune: T cell 21/34 | Il2ra, Cxcr6, Icos, Ctla4 | Alveolar_II 0.43 | T cells (0.69) | T cells | high |
| 13 | 3,443 (2.8) | H 29% | lung: Endothelial cell 85/163, p=1e-49 | lung: Type i pneumocyte 14/30 | Adamts9, Rhoj, Ldb2, Samd12 | Alveolar_II 0.62 | Endothelial cells (0.06) | Endothelial cells | high |
| 14 | 3,071 (2.5) | B 99% | lung: Epithelial cell 116/343, p=2e-49 | lung: Type II pneumocyte 20/31 | Gkn1, Tff1, Cbr2, Sftpa1 | Alveolar_II 0.74 | Macrophages (0.04) | Epithelial cells | **moderate** |
| 15 | 2,836 (2.3) | H 22% | lung: Endothelial cell 101/163, p=7e-74 | — | Epas1, Ace, Calcrl, Ly6c1 | Alveolar_II 0.62 | Endothelial cells (0.05) | Endothelial cells | high |
| 16 | 2,733 (2.2) | C 94% | lung: Epithelial cell 113/343, p=7e-47 | lung: Cancer cell 13/31 | Muc5b, Mcpt2, Dmbt1, Gkn2 | Alveolar_II 0.47 | Macrophages (0.05) | Epithelial cells | **moderate** |
| 17 | 2,601 (2.1) | H 43% | lung: Epithelial cell 90/343, p=7e-34 | lung: Type II pneumocyte 18/31 | S100g, Cbr2, Gstm1, Cbr3 | Alveolar_II 0.74 | Macrophages (0.08) | Epithelial cells | **moderate** |
| 18 | 2,575 (2.1) | D 46% | immune: Monocyte 67/183, p=7e-31 | immune: T cell 25/34 | Cd8a, Ccl5, Cd8b1, Cd7 | T_cell 0.49 | T cells (0.19) | T cells | high |
| 19 | 2,491 (2.0) | B 21% | immune: Natural killer cell 59/128, p=6e-33 | lung: T cell 16/29 | Klra8, ENSMUSG00000121359, Ncr1, Cma1 | NK_cell 0.79 | NK cells (0.06) | NK cells | high |
| 20 | 2,404 (2.0) | C 61% | lung: Epithelial cell 222/343, p=9e-103 | lung: Alveolar type 2 cell 11/20 | Ror2, Hnf4a, Pcsk6, Efna5 | Epithelial 0.59 | Endothelial cells (0.33) | Epithelial cells | **moderate** |
| 21 | 2,397 (2.0) | G 23% | lung: Fibroblast 72/139, p=6e-34 | — | Pclaf, Birc5, Bub1, Nuf2 | Myeloid 0.49 | Macrophages (0.15) | Proliferating cells | **moderate** |
| 22 | 2,369 (1.9) | H 19% | lung: Matrix fibroblast 102/163, p=5e-85 | lung: Smooth muscle cell 23/37 | Mgp, Gpx3, Bgn, Prkg1 | Alveolar_II 0.52 | Fibroblasts (0.60) | Fibroblasts | high |
| 23 | 2,295 (1.9) | H 19% | immune: Plasmacytoid dendritic cell 63/169, p=6e-35 | lung: Dendritic cell 24/28 | Flt3, Htr7, Cst3, Pkib | Dendritic 0.58 | Monocytes (0.06) | Dendritic cells | high |
| 24 | 2,292 (1.9) | G 38% | lung: Epithelial cell 243/343, p=9e-149 | lung: Type II pneumocyte 25/31 | 2610028H24Rik, Npw, Ager, Itih4 | Alveolar_II 0.81 | Endothelial cells (0.06) | Epithelial cells | high |
| 25 | 1,697 (1.4) | B 56% | immune: Macrophage 49/188, p=2e-12 | lung: B cell 13/21 | Ebf1, Bank1, Pax5, Immp2l | Alveolar_II 0.63 | B cells (0.12) | B cells | **moderate** |
| 26 | 1,442 (1.2) | D 28% | lung: Epithelial cell 231/343, p=2e-126 | lung: Type II pneumocyte 22/31 | Gsta2, Aldh3a1, Gsta3, Efna3 | Alveolar_II 0.73 | Endothelial cells (0.30) | Epithelial cells | high |
| 27 | 1,410 (1.2) | E 32% | immune: Erythroid terminal differentiation cell 6/8, p=8e-10 | lung: Type II pneumocyte 6/31 | Hbb-bt, Alas2, Hbb-bs, Hba-a2 | Alveolar_II 0.59 | Macrophages (0.06) | Erythroid cells | high |
| 28 | 1,265 (1.0) | A 100% | immune: Natural killer cell 41/128, p=5e-21 | lung: T cell 21/29 | Cd5, Camk4, Trac, Icos | T_cell 0.38 | T cells (0.65) | T cells | **moderate** |
| 29 | 1,126 (0.9) | A 100% | immune: B cell 27/54, p=5e-21 | lung: B cell 17/21 | Pou2af1, Bank1, Pax5, Cd19 | B_cell 0.59 | B cells (0.10) | B cells | high |
| 30 | 1,005 (0.8) | B 32% | lung: Immune cell 28/67, p=9e-12 | — | Htr2c, 9530059O14Rik, Kcnip4, Nrg4 | Alveolar_II 0.42 | Macrophages (0.27) | Unresolved | **low** |
| 31 | 518 (0.4) | H 49% | immune: Natural killer cell 29/128, p=2e-11 | immune: T cell 14/34 | Rag1, Arpp21, Dynlt5, Dntt | T_cell 0.59 | T cells (0.07) | Unresolved | **low** |
| 32 | 428 (0.4) | D 31% | lung: Fibroblast 82/139, p=7e-35 | — | H1f5, Fbxo5, Clspn, H2ac4 | T_cell 0.47 | T cells (0.33) | T cells | **moderate** |
| 33 | 400 (0.3) | H 64% | lung: Immune cell 35/67, p=1e-26 | — | Prg4, Alox15, Vmn2r26, Serpinb2 | Macrophage 0.83 | Macrophages (0.09) | Macrophages | high |
| 34 | 393 (0.3) | C 98% | immune: B cell 26/54, p=2e-28 | lung: B cell 17/21 | Pou2af1, Ighd, Cd79b, Iglc3 | B_cell 0.64 | B cells (0.13) | B cells | high |
| 35 | 334 (0.3) | H 30% | immune: Monocyte 18/183, p=2e-05 | lung: Megakaryocyte 4/4 | Tubb1, Gp9, Treml1, Gp5 | Alveolar_II 0.60 | Macrophages (0.18) | Platelets/megakaryocytes | high |
| 36 | 228 (0.2) | D 33% | lung: B cell 11/21, p=9e-12 | immune: B cell 14/54 | Iglv3, Jchain, Tnfrsf17, Igha | Plasma 0.67 | B cells (0.44) | Plasma cells | high |
| 37 | 191 (0.2) | A 22% | lung: Epithelial cell 133/343, p=7e-65 | lung: Ciliated cell 35/37 | Zbbx, Lrriq1, Cfap65, Rgs22 | Epithelial 0.51 | Epithelial cells (0.10) | Epithelial cells | high |
| 38 | 150 (0.1) | D 25% | lung: Endothelial cell 91/163, p=1e-76 | immune: Endothelial cell 14/21 | Ptx3, Ccl21a, Reln, Sema3d | Alveolar_II 0.44 | Endothelial cells (0.09) | Endothelial cells | high |
| 39 | 47 (0.0) | E 38% | immune: B cell 25/54, p=5e-36 | lung: B cell 16/21 | Trim7, Igkc, Mzb1, Gm30211 | B_cell 0.64 | B cells (0.12) | Unresolved | **low** |

[Full marker table](results/05_markers/pca_0.6/find_all_markers.csv) ·
[CellMarker enrichment](results/06_annotation_evidence/pca_0.6/cellmarker_enrichment.csv) ·
[UCell means](results/06_annotation_evidence/pca_0.6/ucell_mean_by_cluster.csv) ·
[SingleR predictions](results/06_annotation_evidence/pca_0.6/singler_cluster_predictions.csv) ·
[canonical signature detection by cluster](results/09_report_2026-12-16/canonical_signature_pct_detected_by_cluster.csv)

## 4. Results

### 4.1 Clusters and samples on the PCA UMAP

![PCA UMAP labelled by resolution 0.6 cluster](report_figures_2026-12-16/umap_pca_clusters_res0.6.png)

![PCA UMAP colored by sample](report_figures_2026-12-16/umap_pca_sample.png)

[cluster PDF](results/09_report_2026-12-16/umap_pca_clusters_res0.6.pdf) ·
[sample PDF](results/09_report_2026-12-16/umap_pca_sample.pdf)

### 4.2 Major cell types

| Major cell type | Clusters | Cells | % of all cells | Lowest cluster confidence |
|---|---|---:|---:|---|
| Epithelial cells | 3, 8, 9, 14, 16, 17, 20, 24, 26, 37 | 30,401 | 24.9 | moderate |
| Macrophages | 0, 5, 11, 33 | 24,768 | 20.3 | moderate |
| B cells | 1, 25, 29, 34 | 13,071 | 10.7 | moderate |
| T cells | 6, 12, 18, 28, 32 | 12,814 | 10.5 | moderate |
| Endothelial cells | 4, 13, 15, 38 | 12,203 | 10.0 | high |
| Neutrophils | 2, 7 | 11,869 | 9.7 | moderate |
| Monocytes | 10 | 3,856 | 3.2 | high |
| NK cells | 19 | 2,491 | 2.0 | high |
| Proliferating cells | 21 | 2,397 | 2.0 | moderate |
| Fibroblasts | 22 | 2,369 | 1.9 | high |
| Dendritic cells | 23 | 2,295 | 1.9 | high |
| Erythroid cells | 27 | 1,410 | 1.2 | high |
| Platelets/megakaryocytes | 35 | 334 | 0.3 | high |
| Plasma cells | 36 | 228 | 0.2 | high |
| Unresolved | 30, 31, 39 | 1,570 | 1.3 | low |

![PCA UMAP colored by preliminary major cell type](report_figures_2026-12-16/umap_major_cell_type.png)

![PCA UMAP colored by assignment confidence](report_figures_2026-12-16/umap_major_cell_type_confidence.png)

Moderate-confidence regions are mainly the sample-restricted epithelial and
immune clusters (sections 4.4 and 5), the surfactant-high myeloid cluster 11,
the naive-type T-cell cluster 6, and the two proliferating clusters.

![PCA UMAP split by sample, colored by major cell type](report_figures_2026-12-16/umap_major_cell_type_split_sample.png)

[cell type PDF](results/09_report_2026-12-16/umap_major_cell_type.pdf) ·
[confidence PDF](results/09_report_2026-12-16/umap_major_cell_type_confidence.pdf) ·
[split PDF](results/09_report_2026-12-16/umap_major_cell_type_split_sample.pdf) ·
[annotated UMAP coordinates](results/09_report_2026-12-16/umap_pca_coordinates_annotated.csv)

### 4.3 Canonical markers

Grouped by major cell type, the lineage markers separate as expected: Cd3d/
Cd3e/Trac/Cd247 in T cells; Cd79a/Cd79b/Ms4a1/Cd19 in B cells; Nkg7/Klrb1c/
Ncr1/Prf1 in NK cells; Csf1r in monocytes; Adgre1/C1qa/C1qb/C1qc in
macrophages; Flt3 in dendritic cells; S100a8/S100a9/Csf3r in neutrophils;
Epcam/Krt8/Krt18/Krt19 in epithelial cells; Pecam1/Cdh5/Kdr/Emcn in
endothelial cells; Col1a1/Col1a2/Dcn/Pdgfra in fibroblasts; Mzb1/Jchain/Sdc1/
Xbp1 in plasma cells. Lyz2, Cd74, H2-Ab1, and the surfactant genes are
detected broadly across types. No cluster shows a mast-cell (Kit/Cpa3/Tpsb2/
Ms4a2) or pericyte (Rgs5/Cspg4/Des) profile at this resolution.

![Canonical marker dot plot grouped by major cell type](report_figures_2026-12-16/dotplot_canonical_major_cell_type.png)

![Canonical marker dot plot by cluster](report_figures_2026-12-16/dotplot_canonical_cluster.png)

[by type PDF](results/09_report_2026-12-16/dotplot_canonical_major_cell_type.pdf) ·
[by cluster PDF](results/09_report_2026-12-16/dotplot_canonical_cluster.pdf) ·
[dot plot data](results/09_report_2026-12-16/dotplot_canonical_major_cell_type_data.csv)

### 4.4 Cell-type counts and proportions by sample

Cells per sample:

| Major cell type | A | B | C | D | E | F | G | H |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T cells | 1,424 | 2,205 | 594 | 2,709 | 1,413 | 1,598 | 1,265 | 1,606 |
| B cells | 1,138 | 1,904 | 414 | 1,677 | 1,955 | 1,134 | 1,915 | 2,934 |
| NK cells | 254 | 511 | 119 | 283 | 345 | 303 | 394 | 282 |
| Plasma cells | 36 | 15 | 12 | 75 | 13 | 40 | 14 | 23 |
| Macrophages | 1,681 | 2,323 | 1,678 | 2,535 | 3,907 | 4,378 | 4,595 | 3,671 |
| Monocytes | 192 | 434 | 370 | 676 | 627 | 339 | 605 | 613 |
| Dendritic cells | 301 | 390 | 117 | 250 | 201 | 319 | 276 | 441 |
| Neutrophils | 6,999 | 1,868 | 876 | 304 | 477 | 320 | 598 | 427 |
| Epithelial cells | 6,961 | 4,836 | 8,175 | 1,547 | 1,310 | 1,854 | 3,073 | 2,645 |
| Endothelial cells | 216 | 1,492 | 689 | 1,350 | 1,451 | 1,915 | 2,518 | 2,572 |
| Fibroblasts | 116 | 348 | 244 | 261 | 226 | 289 | 441 | 444 |
| Erythroid cells | 37 | 31 | 124 | 173 | 458 | 173 | 140 | 274 |
| Platelets/megakaryocytes | 9 | 5 | 17 | 39 | 95 | 25 | 45 | 99 |
| Proliferating cells | 186 | 287 | 237 | 162 | 445 | 249 | 555 | 276 |
| Unresolved | 36 | 324 | 61 | 47 | 361 | 218 | 188 | 335 |
| **Total** | **19,586** | **16,973** | **13,727** | **12,088** | **13,284** | **13,154** | **16,622** | **16,642** |

Percent of cells within each sample:

| Major cell type | A | B | C | D | E | F | G | H |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T cells | 7.3 | 13.0 | 4.3 | 22.4 | 10.6 | 12.1 | 7.6 | 9.7 |
| B cells | 5.8 | 11.2 | 3.0 | 13.9 | 14.7 | 8.6 | 11.5 | 17.6 |
| NK cells | 1.3 | 3.0 | 0.9 | 2.3 | 2.6 | 2.3 | 2.4 | 1.7 |
| Plasma cells | 0.2 | 0.1 | 0.1 | 0.6 | 0.1 | 0.3 | 0.1 | 0.1 |
| Macrophages | 8.6 | 13.7 | 12.2 | 21.0 | 29.4 | 33.3 | 27.6 | 22.1 |
| Monocytes | 1.0 | 2.6 | 2.7 | 5.6 | 4.7 | 2.6 | 3.6 | 3.7 |
| Dendritic cells | 1.5 | 2.3 | 0.9 | 2.1 | 1.5 | 2.4 | 1.7 | 2.7 |
| Neutrophils | 35.7 | 11.0 | 6.4 | 2.5 | 3.6 | 2.4 | 3.6 | 2.6 |
| Epithelial cells | 35.5 | 28.5 | 59.6 | 12.8 | 9.9 | 14.1 | 18.5 | 15.9 |
| Endothelial cells | 1.1 | 8.8 | 5.0 | 11.2 | 10.9 | 14.6 | 15.1 | 15.5 |
| Fibroblasts | 0.6 | 2.1 | 1.8 | 2.2 | 1.7 | 2.2 | 2.7 | 2.7 |
| Erythroid cells | 0.2 | 0.2 | 0.9 | 1.4 | 3.4 | 1.3 | 0.8 | 1.6 |
| Platelets/megakaryocytes | 0.0 | 0.0 | 0.1 | 0.3 | 0.7 | 0.2 | 0.3 | 0.6 |
| Proliferating cells | 0.9 | 1.7 | 1.7 | 1.3 | 3.3 | 1.9 | 3.3 | 1.7 |
| Unresolved | 0.2 | 1.9 | 0.4 | 0.4 | 2.7 | 1.7 | 1.1 | 2.0 |

![Stacked bar plot of major cell-type proportions per sample](report_figures_2026-12-16/stacked_percent_by_sample.png)

![Heatmap of major cell-type percentages per sample](report_figures_2026-12-16/heatmap_percent_by_sample.png)

Samples A, B, and C differ from D–H. Sample A is 35.7% neutrophils and
35.5% epithelial cells, with only 1.1% endothelial cells and 8.6%
macrophages. Sample C is 59.6% epithelial. Samples D–H are 21–33%
macrophages, 10–16% endothelial cells, and 2–4% neutrophils. In addition,
seven clusters are almost entirely from one capture: clusters 2, 8, 28, and
29 (sample A, together 72% of that sample's cells), cluster 14 (sample B), and
clusters 16 and 34 (sample C). Without group labels these differences cannot
be attributed to condition, dissection, or processing. All proportions are
pooled cell fractions and are descriptive; sample-level replication is needed
for any statistical comparison.

[counts](results/09_report_2026-12-16/major_cell_type_counts_by_sample.csv) ·
[percentages](results/09_report_2026-12-16/major_cell_type_percent_by_sample.csv) ·
[long table](results/09_report_2026-12-16/major_cell_type_counts_by_sample_long.csv) ·
[totals](results/09_report_2026-12-16/major_cell_type_totals.csv) ·
[stacked percent PDF](results/09_report_2026-12-16/stacked_percent_by_sample.pdf) ·
[stacked counts PDF](results/09_report_2026-12-16/stacked_counts_by_sample.pdf) ·
[heatmap PDF](results/09_report_2026-12-16/heatmap_percent_by_sample.pdf)

## 5. Uncertain assignments flagged for review

| Cluster(s) | Assigned | Issue | Suggested check |
|---|---|---|---|
| 2, 28 | Neutrophils, T cells | Restricted to sample A; Epcam/Krt genes detected in 73–74% of cells, as broad as the assigned lineage signature. All four sample A clusters (2, 8, 28, 29) share this epithelial background while showing only ~30% surfactant detection, versus 60–75% surfactant in other samples' clusters. Most consistent with sample-specific epithelial ambient RNA rather than misassignment. | Compare cluster 2 with 7 and cluster 28 with 6/12/18; consider ambient-RNA correction |
| 8, 14, 16 | Epithelial cells | Each ≥ 94% from one capture (A, B, C); markers atypical (Gkn1/Tff1, Muc5b/Dmbt1); cluster 16 also enriched for the CellMarker *Cancer cell* set. May be sample-specific epithelial states or malignant cells. | Review with pathology or copy-number inference |
| 9, 17, 20 | Epithelial cells | Supported by CellMarker epithelial sets, but top markers are unusual (Ank3/Cacna1c/Prdm16; S100g/Cbr2; Hnf4a/Pkhd1). | Subcluster epithelial compartment |
| 11 | Macrophages | Myeloid markers plus strong surfactant signal (Alveolar_II UCell 0.62); could be alveolar macrophages with ambient RNA or macrophage–epithelial doublets. | Check scDblFinder scores; ambient correction |
| 6 | T cells | Cd3-positive, naive-type markers, but SingleR Δ 0.06 and T_cell UCell 0.39. | Confirm with Cd4/Cd8/Sell/Ccr7 |
| 25 | B cells | Ebf1/Bank1/Pax5 present but B-cell signature detected in only 40% of cells; 56% sample B. | Check for low-quality or transitional B cells |
| 21, 32 | Proliferating cells, T cells | Cell-cycle genes dominate; cluster 32 is Cd3-positive and was kept as T cells, cluster 21 is of mixed lineage. | Regress or score cell cycle; assign by residual lineage markers |
| 30 | Unresolved | No consistent lineage markers (Htr2c/Kcnip4/Nrg4/Lepr); Itgax detected. | Inspect QC metrics; may be low-quality myeloid cells |
| 31 | Unresolved | Cd3-positive with Rag1/Dntt/Ccr9 — immature-lymphocyte-like, unexpected in lung. | Check for thymic contamination or developing lymphocytes |
| 39 | Unresolved | 47 cells; Cd79a/Cd79b/Ms4a1/Cd19 and Mzb1 clearly expressed, likely B or plasma-like, but too small to resolve. | Could be merged with B cells after review |

## 6. Limitations

- **Annotations are preliminary** and cluster-level. They have not been
  validated against orthogonal data, and no per-cell refinement has been done.
- **Resolution 0.6 and PCs 1–30 are exploratory choices.** Different settings
  would split or merge the clusters, particularly within the epithelial and
  myeloid compartments.
- **Sample confounding.** Several clusters are capture-specific and sample
  composition varies widely. Group and genotype labels are absent, so it is
  unknown whether this reflects biology, tissue sampling, or technical
  batch. No batch correction was applied in this report.
- **Ambient RNA.** Surfactant transcripts are detected in most cells of
  nearly every cluster, and sample A carries an epithelial ambient profile.
  No ambient-RNA correction has been applied; it affects marker-based scores
  and could affect doublet calls.
- **CellMarker enrichment is exploratory.** The background is the whole
  gene-symbol universe, large sets are favoured, and the gene-set file is a
  third-party mirror of CellMarker ([provenance](README.md#cellmarker-provenance)).
- **SingleR reference limits.** `MouseRNAseqData` contains normal tissues and
  a coarse label set; its labels were uninformative for epithelial, erythroid,
  and platelet clusters and cannot identify malignant cells.
- **Marker p-values are cell-level** Wilcoxon tests and are not sample-level
  differential expression.
- **Not done:** group comparisons, TCR integration, T-cell or epithelial
  subclustering, cell-cycle regression, doublet re-assessment after
  annotation.

## 7. Outputs and reproducibility

New files written by this report stage (nothing pre-existing was modified):

| Output | Path |
|---|---|
| Annotated Seurat object | `results/09_report_2026-12-16/joint_pca_major_cell_types.rds` |
| Cluster-to-type mapping with confidence and notes | [cluster_to_major_cell_type.csv](results/09_report_2026-12-16/cluster_to_major_cell_type.csv) |
| Mapping input | [annotations/major_celltypes_pca_0.6_2026-12-16.csv](annotations/major_celltypes_pca_0.6_2026-12-16.csv) |
| Counts, percentages, totals, confidence summary | `results/09_report_2026-12-16/*.csv` |
| Figures (PDF) | `results/09_report_2026-12-16/*.pdf` |
| Figures (PNG, embedded here) | `report_figures_2026-12-16/` |
| Session info | [sessionInfo.txt](results/09_report_2026-12-16/sessionInfo.txt) |

Environment: R 4.4.3, Seurat 5.3.1, SeuratObject 5.4.0; evidence stages used
SingleR 2.8.0 and UCell 2.10.1. Pipeline stages and job IDs: pre-QC
`25437926_1–8`, filtering `25438170_1–8`, joint embedding `25438353`, markers
`25438355`, annotation evidence `25438356`, this report stage `25456079`.

To rerun this stage with a revised mapping (it refuses to overwrite a populated
output directory, so move or rename the previous one first):

```bash
sbatch 09_report_2026-12-16.sbatch /absolute/path/to/revised_mapping.csv
```
