# Mouse lung single-cell RNA-seq data analysis

**Report date:** 24 December 2026  
**Scope:** Consolidated summary of the mouse multimodal lung single-cell RNA-seq analyses performed from 14–23 December 2026.  
**Primary source reports:** [14 December 2026 analysis](https://github.com/naimafahmi/mouse_multimodal/blob/main/analysis_report_2026-12-14.md), [16 December 2026 PCA report](report_figures/text/analysis_report_2026-12-16.md), [20 December 2026 Harmony report](report_figures/text/analysis_report_2026-12-20.md), [Seurat 6 SCT/CCA report](report_figures/text/analysis_report_seurat6_sct_cca_2026-12-20.md), [annotation agreement report](report_figures/text/analysis_report_annotation_agreement_2026-12-20.md), and [TCR validation report](report_figures/text/analysis_report_tcr_validation_2026-12-20.md).

> **Important interpretation:** PCA and SCT-PCA are uncorrected embeddings. Harmony and SCT-CCA are integration methods that correct the low-dimensional representation used for neighbor graphs and clustering. Harmony and CCA do not replace the normalized RNA counts or correct individual-gene expression used for marker testing.

## Section 1: Mouse lung single-cell RNA-seq: data and preliminary cell-type annotation

### 1.1 Input data and sample metadata

Samples A–H identify captures, experimental groups are KL (A, B, C, D) and KLN (E, F, G, H):

| Label | Capture ID | Input cells |
|---|---:|---:|
| A | 1916 | 26,315 |
| B | 1992 | 23,305 |
| C | 1993 | 18,211 |
| D | 1996 | 15,765 |
| E | 2012 | 16,926 |
| F | 2010 | 16,941 |
| G | 2161 | 21,288 |
| H | 2141 | 21,321 |
| **Total** | | **160,072** |

TCR libraries were not integrated into the original RNA-seq clustering, normalization, PCA, Harmony, SCT, or CCA analyses.

The TCR validation included only TCR barcode matches from the 122,076 RNA-seq
cells that passed the RNA-seq QC and doublet filtering described below.
Therefore, TCR-positive cells in this analysis are not additional cells outside
the QC-filtered RNA-seq dataset. In addition, the TCR contigs came from
already-filtered 10x Genomics contig/annotation files; the TCR files had already
been processed to retain cell-associated, high-confidence contigs before they
were matched to the QC-passed RNA-seq barcodes.

### 1.2 Per-sample quality control and filtering

Before filtering, total RNA counts (`nCount_RNA`), detected genes (`nFeature_RNA`), and mitochondrial percentage (`percent.mt`) were calculated. Pre-filter violin, scatter, and Cell Ranger QC plots were generated for every capture.

Quality control was performed separately within each capture with `scuttle::isOutlier`:

- **Median absolute deviation (MAD):** a robust measure of the median-centered spread of a distribution. For a value \(x\), the pipeline used the median of each metric and a cutoff based on three MADs rather than mean and standard deviation, making thresholds less sensitive to outliers.
- **Log-transformed RNA counts:** low-count outliers were identified using the lower three-MAD cutoff.
- **Log-transformed detected genes:** low-gene outliers were identified using the lower three-MAD cutoff.
- **Mitochondrial percentage:** high-mitochondrial outlier cells were identified using the upper three-MAD cutoff.
- No upper RNA-count or detected-gene cutoff was applied.

The QC-passing cells were then evaluated for doublets separately per capture using `scDblFinder` with its default 10x expected-doublet-rate assumptions. Thresholds and doublet calls are computational estimates and may need review for rare or low-RNA populations.

#### Adaptive QC thresholds

| Label | Capture | Minimum RNA counts | Minimum detected genes | Maximum mitochondrial % |
|---|---:|---:|---:|---:|
| A | 1916 | 126.77 | 140.44 | 5.24 |
| B | 1992 | 76.48 | 112.95 | 8.69 |
| C | 1993 | 24.28 | 80.95 | 8.99 |
| D | 1996 | 134.86 | 185.60 | 8.59 |
| E | 2012 | 18.98 | 56.74 | 6.31 |
| F | 2010 | 21.27 | 61.14 | 6.63 |
| G | 2161 | 24.58 | 67.06 | 7.08 |
| H | 2141 | 39.16 | 91.25 | 7.94 |

#### Cell retention

| Label | Capture | Input | After low-count/low-gene and mitochondrial filtering | After doublet filtering | Retained |
|---|---:|---:|---:|---:|---:|
| A | 1916 | 26,315 | 23,046 | 19,586 | 74.4% |
| B | 1992 | 23,305 | 20,259 | 16,973 | 72.8% |
| C | 1993 | 18,211 | 15,391 | 13,727 | 75.4% |
| D | 1996 | 15,765 | 13,552 | 12,088 | 76.7% |
| E | 2012 | 16,926 | 14,954 | 13,284 | 78.5% |
| F | 2010 | 16,941 | 14,667 | 13,154 | 77.6% |
| G | 2161 | 21,288 | 18,891 | 16,622 | 78.1% |
| H | 2141 | 21,321 | 19,042 | 16,642 | 78.1% |
| **Total** | | **160,072** | **139,802** | **122,076** | **76.3%** |

Sequentially, 0 low-count cells, 41 low-gene cells, 20,229 high-mitochondrial cells, and 17,726 predicted doublets were removed. The [combined retention table](report_figures/results/03_joint_embeddings/sample_retention.csv) retains the filtering decisions.

Pre-filter QC figures and complete PDFs:

- [Sample A — 1916 QC PDF](report_figures/results/01_pre_qc/1916/qc_before_filtering.pdf)
- [Sample B — 1992 QC PDF](report_figures/results/01_pre_qc/1992/qc_before_filtering.pdf)
- [Sample C — 1993 QC PDF](report_figures/results/01_pre_qc/1993/qc_before_filtering.pdf)
- [Sample D — 1996 QC PDF](report_figures/results/01_pre_qc/1996/qc_before_filtering.pdf)
- [Sample E — 2012 QC PDF](report_figures/results/01_pre_qc/2012/qc_before_filtering.pdf)
- [Sample F — 2010 QC PDF](report_figures/results/01_pre_qc/2010/qc_before_filtering.pdf)
- [Sample G — 2161 QC PDF](report_figures/results/01_pre_qc/2161/qc_before_filtering.pdf)
- [Sample H — 2141 QC PDF](report_figures/results/01_pre_qc/2141/qc_before_filtering.pdf)

## Section 2: Integration, clustering, and UMAP methods

### 2.1 Merging and normalization

The eight filtered objects were merged with sample-prefixed cell names, retaining original barcodes and raw RNA counts. The merged object contained 122,076 unique cells. Raw counts were validated against each filtered sample.

The shared normalization stage used:

1. Seurat `LogNormalize` with scale factor 10,000.
2. VST-based `FindVariableFeatures`, selecting 3,000 variable genes.
3. Scaling of the variable genes.
4. PCA on the scaled variable-gene matrix, with 50 components.
5. PCs 1–30 for downstream neighbor graphs, clustering, integration, and UMAP.
6. Random seed `20261214`.

The normalization and scaling step does not remove capture/batch effects. It only transforms and scales expression values. Marker testing was always performed on the original or joined log-normalized RNA assay, not on Harmony or CCA-corrected expression.

![PCA elbow plot](report_figures/report_figures_2026-12-14/pca_elbow.png)

[PCA elbow PDF](report_figures/results/03_joint_embeddings/pca_elbow.pdf)

### 2.2 Uncorrected PCA

PCA was calculated from the pooled log-normalized and scaled variable-gene expression. SNN neighbors, Louvain clustering, and UMAP used PCA dimensions 1–30.

![PCA UMAP by sample](report_figures/report_figures_2026-12-14/umap_pca_sample.png)

[PCA sample UMAP PDF](report_figures/results/03_joint_embeddings/umap_pca_sample.pdf) · [PCA split-by-sample UMAP PDF](report_figures/results/03_joint_embeddings/umap_pca_split_sample.pdf) · [PCA resolution-0.6 UMAP PDF](report_figures/results/03_joint_embeddings/umap_pca_res_0.6.pdf)

The PCA analysis was the baseline for the preliminary 16 December cell-type report.

### 2.3 Harmony batch correction

Harmony 2.0.5 was run on PCA dimensions 1–30 with `sample_id` as the correction variable. Harmony converged after seven iterations. It retained both PCA and Harmony low-dimensional embeddings. Harmony corrects the latent representation used for neighbors and clustering; it can remove technical as well as biological variation associated with capture.

For each method, neighbor graphs were constructed using dimensions 1–30 and Louvain clustering was run at resolutions 0.2, 0.4, 0.6, 0.8, and 1.0.

| Resolution | PCA | Harmony | SCT-PCA | SCT-CCA |
|---:|---:|---:|---:|---:|
| 0.2 | 26 | 21 | 27 | 20 |
| 0.4 | 34 | 25 | 39 | 26 |
| 0.6 | 40 | 34 | 47 | 33 |
| 0.8 | 48 | 38 | 53 | 42 |
| 1.0 | 54 | 43 | 59 | 44 |

Resolution 0.6 was selected for major downstream marker and annotation work:

- PCA: 40 clusters
- Harmony: 34 clusters
- SCT-PCA: 47 clusters
- SCT-CCA: 33 clusters

![Harmony UMAP by sample](report_figures/report_figures_2026-12-20/figures/harmony/umap_harmony_sample.png)

![Harmony UMAP resolution 0.6](report_figures/report_figures_2026-12-20/figures/harmony/umap_harmony_res_0.6.png)

![Harmony UMAP split by sample](report_figures/report_figures_2026-12-20/figures/harmony/umap_harmony_split_sample.png)

[Harmony integration sample and cluster data](report_figures/results/03_joint_embeddings/sample_retention.csv)

### 2.4 Seurat 6 SCTransform and CCA integration

The Seurat 6 branch used the same 122,076 QC-passed cells. A separate environment contained Seurat 6.0.1 and sctransform 0.4.3. RNA counts were split by sample and SCTransform v2 was run sample-wise with glmGamPoi, yielding eight sample-specific SCT models and 3,000 consensus features.

Two parallel SCT-based embeddings were retained:

- **SCT-PCA:** uncorrected SCT PCA using dimensions 1–30.
- **SCT-CCA:** CCAIntegration using SCT normalization and dimensions 1–30.

CCA integration used 33 resolution-0.6 clusters for marker testing and independent annotation.

![SCT-PCA UMAP by sample](report_figures/report_figures_seurat6_sct_cca_2026-12-20/figures/sct_pca/umap_sct_pca_sample.png)

![CCA UMAP by sample](report_figures/report_figures_seurat6_sct_cca_2026-12-20/figures/cca/umap_cca_sample.png)

![CCA UMAP resolution 0.6](report_figures/report_figures_seurat6_sct_cca_2026-12-20/figures/cca/umap_cca_res_0.6.png)

![CCA UMAP split by sample](report_figures/report_figures_seurat6_sct_cca_2026-12-20/figures/cca/umap_cca_split_sample.png)

[Cluster counts by resolution](report_figures/report_figures_seurat6_sct_cca_2026-12-20/tables/cluster_counts_by_resolution.csv)

## Section 3: Batch and sample-mixing assessment

The batch assessment compared within-cluster neighbor edges in PCA and Harmony graphs, using the original PCA resolution-0.6 clusters as the baseline.

| Graph | Eligible edges | Observed same-sample edges | Composition expectation |
|---|---:|---:|---:|
| PCA | 2,236,639 | 55.0% | 33.6% |
| Harmony | 1,927,035 | 39.6% | 28.3% |

The SCT/CCA comparison used the same baseline-cluster design:

| Method | Observed same-sample edge fraction | Expected fraction |
|---|---:|---:|
| PCA | 0.550 | 0.336 |
| Harmony | 0.396 | 0.283 |
| SCT-PCA | 0.769 | 0.337 |
| SCT-CCA | 0.349 | 0.269 |

Harmony and SCT-CCA showed more sample mixing than their uncorrected PCA counterparts. SCT-CCA had the lowest same-sample edge fraction. This is descriptive, not a significance test. Reduced same-sample association does not prove biological variation was preserved, and residual sample association remained in every graph.


## Section 4: Exploratory marker testing

### 4.1 PCA markers

PCA resolution-0.6 clusters were tested with Seurat 5.3.1 `FindAllMarkers`:

- Wilcoxon rank-sum test
- Positive markers only
- `min.pct = 0.1`
- `logfc.threshold = 0.25`
- Bonferroni-adjusted p-values
- Maximum cells per identity: unlimited

[PCA marker table](report_figures/results/05_markers/pca_0.6/find_all_markers.csv) · [PCA top markers](report_figures/results/05_markers/pca_0.6/top_markers.csv) · [PCA marker dot plot](report_figures/results/05_markers/pca_0.6/top_markers_dotplot.pdf)

### 4.2 Harmony markers

Harmony clusters were tested against the remaining cells using positive Wilcoxon markers on the original log-normalized RNA assay. Harmony-corrected coordinates were not used as marker-expression values.

The run generated 97,438 marker rows across 34 clusters; 75,893 rows had Bonferroni-adjusted `p_val_adj < 0.05`. The `return.thresh = Inf` setting retained markers for every cluster; it does not imply that all rows are significant.

[Harmony complete marker table](report_figures/results/05_markers/harmony_0.6/find_all_markers.csv)

### 4.3 SCT-CCA markers

CCA resolution-0.6 clusters were tested from joined, log-normalized RNA expression using Seurat 6.0.1 and Presto's Wilcoxon backend:

- 82,954 marker rows
- 67,687 Bonferroni-significant rows
- `only.pos = TRUE`
- `min.pct = 0.1`
- `logfc.threshold = 0.25`
- `return.thresh = Inf`

Wilcoxon p-values are cell-level comparisons. They are not sample-level differential-expression tests and are sensitive to pseudoreplication and sample composition.

## Section 5: Annotation evidence

### 5.1 Evidence sources

Each cluster was evaluated using:

1. **CellMarker enrichment:** hypergeometric over-representation of significant cluster markers in 190 mouse lung/immune gene sets. Bonferroni-adjusted enrichment values were calculated within cluster.
2. **Canonical lineage markers and UCell:** selected four-gene signatures were tested or summarized per cluster.
3. **SingleR:** cluster-level labels were assigned using `celldex::MouseRNAseqData`.
4. **Cluster-specific marker genes:** positive marker fold changes and detection rates were reviewed against the reference evidence.

Limitations:

- Large gene sets can rank highly.
- `MouseRNAseqData` lacks useful lung epithelial, erythroid, platelet, and plasma labels.
- Surfactant genes, especially Sftpc/Sftpa1/Sftpb/Abca3, were broadly detected and could reflect ambient RNA.
- Alveolar-II UCell scores were not used alone to assign epithelial identity.
- No ambient-RNA correction was performed.

[PCA CellMarker enrichment](report_figures/results/06_annotation_evidence/pca_0.6/cellmarker_enrichment.csv) · [PCA UCell means](report_figures/results/06_annotation_evidence/pca_0.6/ucell_mean_by_cluster.csv) · [PCA SingleR predictions](report_figures/results/06_annotation_evidence/pca_0.6/singler_cluster_predictions.csv) · [CCA cluster annotation review](report_figures/report_figures_seurat6_sct_cca_2026-12-20/tables/cca_cluster_annotation_review.csv) · [CCA lineage conflict flags](report_figures/report_figures_seurat6_sct_cca_2026-12-20/tables/lineage_conflict_flags.csv)

## Section 6: PCA resolution-0.6 preliminary major-cell-type annotation

The 40 PCA resolution-0.6 clusters were consolidated into 15 preliminary major cell types. Confidence was qualitative:

- **High:** broadly concordant evidence and strong lineage markers.
- **Moderate:** supported lineage with sample restriction, atypical markers, proliferation, weak marker detection, or conflicting evidence.
- **Low:** unresolved or no consistent lineage evidence.

Overall confidence was 64.4% high (78,615 cells), 34.3% moderate (41,891), and 1.3% unresolved (1,570).

![PCA UMAP labeled by cluster](report_figures/report_figures_2026-12-16/umap_pca_clusters_res0.6.png)

![PCA UMAP labeled by major cell type](report_figures/report_figures_2026-12-16/umap_major_cell_type.png)

![PCA UMAP labeled by assignment confidence](report_figures/report_figures_2026-12-16/umap_major_cell_type_confidence.png)

![PCA UMAP split by sample and major cell type](report_figures/report_figures_2026-12-16/umap_major_cell_type_split_sample.png)

### 6.1 Preliminary major cell-type totals

| Major cell type | Clusters | Cells | % |
|---|---|---:|---:|
| Epithelial cells | 3, 8, 9, 14, 16, 17, 20, 24, 26, 37 | 30,401 | 24.9 |
| Macrophages | 0, 5, 11, 33 | 24,768 | 20.3 |
| B cells | 1, 25, 29, 34 | 13,071 | 10.7 |
| T cells | 6, 12, 18, 28, 32 | 12,814 | 10.5 |
| Endothelial cells | 4, 13, 15, 38 | 12,203 | 10.0 |
| Neutrophils | 2, 7 | 11,869 | 9.7 |
| Monocytes | 10 | 3,856 | 3.2 |
| NK cells | 19 | 2,491 | 2.0 |
| Proliferating cells | 21 | 2,397 | 2.0 |
| Fibroblasts | 22 | 2,369 | 1.9 |
| Dendritic cells | 23 | 2,295 | 1.9 |
| Erythroid cells | 27 | 1,410 | 1.2 |
| Unresolved | 30, 31, 39 | 1,570 | 1.3 |
| Platelets/megakaryocytes | 35 | 334 | 0.3 |
| Plasma cells | 36 | 228 | 0.2 |

[Complete 40-cluster evidence table](report_figures/text/analysis_report_2026-12-16.md) · [Cluster-to-major-type mapping](report_figures/results/09_report_2026-12-16/cluster_to_major_cell_type.csv) · [Confidence summary](report_figures/results/09_report_2026-12-16/confidence_summary.csv) · Annotated Seurat object (large Seurat or sequencing object; not included in the public summary package)

### 6.2 Canonical marker expression

![Canonical marker dot plot by major cell type](report_figures/report_figures_2026-12-16/dotplot_canonical_major_cell_type.png)

![Canonical marker dot plot by cluster](report_figures/report_figures_2026-12-16/dotplot_canonical_cluster.png)

The lineage markers separated as expected: T, B, NK, myeloid, neutrophil, epithelial, endothelial, fibroblast, plasma, and erythroid programs. Surfactant genes and broadly expressed immune genes were detected across multiple unrelated major types.

[Canonical dot plot by type PDF](report_figures/results/09_report_2026-12-16/dotplot_canonical_major_cell_type.pdf) · [Canonical dot plot by cluster PDF](report_figures/results/09_report_2026-12-16/dotplot_canonical_cluster.pdf) · [Canonical dot plot data](report_figures/results/09_report_2026-12-16/dotplot_canonical_major_cell_type_data.csv)

### 6.3 Major cell types by sample

![Major cell-type proportions by sample](report_figures/report_figures_2026-12-16/stacked_percent_by_sample.png)

![Major cell-type percentage heatmap](report_figures/report_figures_2026-12-16/heatmap_percent_by_sample.png)

Sample A was 35.7% neutrophils and 35.5% epithelial cells. Sample C was 59.6% epithelial cells. Samples D–H were more macrophage/endothelial rich. These are pooled cell fractions, not sample-level statistical comparisons. Seven clusters were nearly capture-specific. KL and KLN are now represented by four captures each, but genotype values remain unassigned.

[Major-type counts](report_figures/results/09_report_2026-12-16/major_cell_type_counts_by_sample.csv) · [Major-type percentages](report_figures/results/09_report_2026-12-16/major_cell_type_percent_by_sample.csv) · [Long-form counts](report_figures/results/09_report_2026-12-16/major_cell_type_counts_by_sample_long.csv) · [Major-type totals](report_figures/results/09_report_2026-12-16/major_cell_type_totals.csv) · [Stacked counts PDF](report_figures/results/09_report_2026-12-16/stacked_counts_by_sample.pdf) · [Stacked percentages PDF](report_figures/results/09_report_2026-12-16/stacked_percent_by_sample.pdf) · [Heatmap PDF](report_figures/results/09_report_2026-12-16/heatmap_percent_by_sample.pdf)

### 6.4 Uncertain PCA assignments

Important review points included:

- Cluster 2 and 28: neutrophil/T-cell calls in sample A with epithelial/ambient signals.
- Clusters 8, 14, and 16: epithelial calls restricted to one capture.
- Clusters 9, 17, and 20: epithelial support but unusual top markers.
- Cluster 11: macrophage evidence with strong surfactant score.
- Cluster 6: T-cell call with immature/naive-type marker evidence.
- Cluster 25: B-cell evidence with partial B-cell signature detection.
- Clusters 21 and 32: proliferation dominated.
- Cluster 30: unresolved without consistent lineage markers.
- Cluster 31: immature T-like markers including Rag1 and Dntt.
- Cluster 39: small 47-cell B/plasma-like population.

The [PCA preliminary report](report_figures/text/analysis_report_2026-12-16.md) contains the complete 40-cluster evidence and review notes.

## Section 7: Harmony resolution-0.6 preliminary annotation

Harmony resolution 0.6 produced 34 clusters. Preliminary consolidation assigned 86,070 cells (70.5%) to high confidence, 34,553 (28.3%) to moderate confidence, and 1,453 (1.2%) to unresolved clusters.

### 7.1 Harmony major cell-type totals

| Major cell type | Clusters | Cells | % |
|---|---|---:|---:|
| Epithelial cells | 3, 4, 7, 13, 17, 21, 27, 31, 33 | 28,479 | 23.33 |
| Macrophages | 0, 8, 10, 22 | 25,418 | 20.82 |
| B cells | 1, 32 | 13,115 | 10.74 |
| Endothelial cells | 6, 9, 14, 29 | 12,878 | 10.55 |
| T cells | 5, 12, 15 | 12,436 | 10.19 |
| Neutrophils | 2 | 11,684 | 9.57 |
| Monocytes | 11 | 4,026 | 3.30 |
| Proliferating cells | 16, 28 | 3,243 | 2.66 |
| NK cells | 18 | 2,507 | 2.05 |
| Fibroblasts | 19 | 2,300 | 1.88 |
| Dendritic cells | 20 | 2,189 | 1.79 |
| Erythroid cells | 23 | 1,398 | 1.15 |
| Unresolved | 24, 26 | 1,453 | 1.19 |
| Platelets/megakaryocytes | 25 | 717 | 0.59 |
| Plasma cells | 30 | 233 | 0.19 |

![Harmony UMAP by preliminary major cell type](report_figures/report_figures_2026-12-20/figures/harmony/umap_major_cell_type.png)

![Harmony UMAP split by sample](report_figures/report_figures_2026-12-20/figures/harmony/umap_major_cell_type_split_sample.png)

[Harmony major-type UMAP](report_figures/report_figures_2026-12-20/figures/harmony/umap_major_cell_type.png) · [Harmony major-type split UMAP](report_figures/report_figures_2026-12-20/figures/harmony/umap_major_cell_type_split_sample.png)

### 7.2 Harmony marker and representative-gene figures

The marker plots serve different purposes:

- The first plot uses predefined, canonical lineage signatures selected before
  reviewing the Harmony cluster results. These genes are therefore not
  experimentally discovered marker genes from this dataset.
- The next two plots use genes that were discovered from the existing Harmony
  resolution-0.6 cluster-versus-rest differential-expression results and
  supported by the local mouse CellMarker reference. These lists were ranked
  using dataset-derived expression and cluster consistency, not simply copied
  from a canonical marker list.

The 10-gene list is a subset of the 20-gene list. Dot size represents the
percentage of cells expressing each gene, and dot color represents scaled
average normalized RNA expression. Unresolved and proliferating cells remain
visible in the plots but do not receive lineage-marker lists.

![Canonical Harmony major-type marker dot plot](report_figures/report_figures_2026-12-20/figures/harmony/canonical_markers_dotplot_major_cell_type.png)

*Figure: Canonical four-gene lineage signatures, selected in advance rather
than identified by the Harmony differential-expression results.*

![Ten representative CellMarker-supported Harmony markers](report_figures/results/15_harmony_reference_markers_2026-12-23/harmony_reference_supported_top10_dotplot.png)

*Figure: Ten representative genes per biological cell type, selected from
significant positive Harmony cluster markers that have mouse CellMarker
support and ranked using expression specificity and cluster consistency in this
dataset.*

![Twenty representative CellMarker-supported Harmony markers](report_figures/results/15_harmony_reference_markers_2026-12-23/harmony_reference_supported_top20_dotplot.png)

*Figure: Twenty representative genes per biological cell type, selected using
the same dataset-derived CellMarker-supported marker-ranking procedure as the
10-gene figure.*

[10-marker PDF](report_figures/results/15_harmony_reference_markers_2026-12-23/harmony_reference_supported_top10_dotplot.pdf) · [20-marker PDF](report_figures/results/15_harmony_reference_markers_2026-12-23/harmony_reference_supported_top20_dotplot.pdf) · [Top 10 selections](report_figures/results/15_harmony_reference_markers_2026-12-23/selected_markers_top10.csv) · [Top 20 selections](report_figures/results/15_harmony_reference_markers_2026-12-23/selected_markers_top20.csv) · [Selection method](report_figures/results/15_harmony_reference_markers_2026-12-23/README.txt)

## Section 8: Seurat 6 SCT-PCA and SCT-CCA results

At resolution 0.6, SCT-PCA produced 47 clusters and SCT-CCA produced 33 clusters. CCA's independent annotation assigned 18 clusters (71,852 cells; 58.86%) high confidence, 10 clusters (42,036; 34.43%) moderate confidence, and five clusters (8,188; 6.71%) low confidence.

![CCA major-cell-type UMAP](report_figures/report_figures_seurat6_sct_cca_2026-12-20/figures/major_celltypes/umap_major_cell_type.png)

![CCA major-type proportions by sample](report_figures/report_figures_seurat6_sct_cca_2026-12-20/figures/major_celltypes/major_cell_type_stacked_percent_by_sample.png)

### 8.1 CCA cluster mapping

| Cluster | Cells | Major type | Confidence |
|---:|---:|---|---|
| 0 | 12,189 | Macrophages | High |
| 1 | 11,431 | B cells | High |
| 2 | 8,249 | Epithelial cells | Moderate |
| 3 | 6,501 | Epithelial cells | High |
| 4 | 5,632 | Macrophages | Moderate |
| 5 | 5,505 | Endothelial cells | High |
| 6 | 5,014 | Epithelial cells | Moderate |
| 7 | 4,942 | Endothelial cells | Moderate |
| 8 | 4,774 | Macrophages | Moderate |
| 9 | 4,676 | Epithelial cells | High |
| 10 | 4,660 | T cells | High |
| 11 | 4,573 | NK cells | High |
| 12 | 4,458 | Neutrophils | High |
| 13 | 4,315 | T cells | Moderate |
| 14 | 3,904 | Macrophages | High |
| 15 | 3,804 | Monocytes | High |
| 16 | 3,784 | Unresolved | Low |
| 17 | 2,968 | Epithelial cells | Moderate |
| 18 | 2,603 | Endothelial cells | High |
| 19 | 2,407 | Neutrophils | Moderate |
| 20 | 1,998 | Epithelial cells | Moderate |
| 21 | 1,835 | T cells | Low |
| 22 | 1,737 | B cells | Moderate |
| 23 | 1,681 | Dendritic cells | High |
| 24 | 1,585 | Erythroid cells | High |
| 25 | 1,533 | Proliferating cells | Low |
| 26 | 1,433 | Fibroblasts | High |
| 27 | 1,313 | Dendritic cells | High |
| 28 | 1,055 | Macrophages | High |
| 29 | 801 | Fibroblasts | Low |
| 30 | 280 | Platelets/megakaryocytes | High |
| 31 | 235 | Dendritic cells | Low |
| 32 | 201 | Plasma cells | High |

Clusters 16, 21, 25, 29, and 31 were low confidence. Cluster 25 had a clear cycling signal but an unresolved lineage.

[CCA annotation review](report_figures/report_figures_seurat6_sct_cca_2026-12-20/tables/cca_cluster_annotation_review.csv) · [CCA lineage conflict flags](report_figures/report_figures_seurat6_sct_cca_2026-12-20/tables/lineage_conflict_flags.csv)

### 8.2 Major-type composition across methods

| Major type | PCA | Harmony | SCT-CCA |
|---|---:|---:|---:|
| Epithelial cells | 24.90% | 23.33% | 24.09% |
| Macrophages | 20.29% | 20.82% | 22.57% |
| B cells | 10.71% | 10.74% | 10.79% |
| Endothelial cells | 10.00% | 10.55% | 10.69% |
| T cells | 10.50% | 10.19% | 8.86% |
| Neutrophils | 9.72% | 9.57% | 5.62% |
| NK cells | 2.04% | 2.05% | 3.75% |
| Dendritic cells | 1.88% | 1.79% | 2.65% |
| Unresolved | 1.29% | 1.19% | 3.10% |

Broad epithelial, macrophage, B-cell, and endothelial populations were represented across all methods. CCA assigned fewer neutrophils and more NK, dendritic, and unresolved cells. These differences must be interpreted cautiously because CCA annotation was independent and several CCA clusters were ambiguous.

[Method totals](report_figures/report_figures_seurat6_sct_cca_2026-12-20/tables/major_cell_type_totals_by_method.csv) · [Method totals by sample](report_figures/report_figures_seurat6_sct_cca_2026-12-20/tables/major_cell_type_by_sample_and_method.csv)

### 8.3 Resolution-0.6 cluster membership agreement

| Method pair | Adjusted Rand index |
|---|---:|
| PCA vs Harmony | 0.755 |
| PCA vs SCT-PCA | 0.594 |
| PCA vs SCT-CCA | 0.547 |
| Harmony vs SCT-PCA | 0.504 |
| Harmony vs SCT-CCA | 0.590 |
| SCT-PCA vs SCT-CCA | 0.479 |

ARI compares cluster membership and does not measure annotation correctness.

## Section 9: Cross-method annotation agreement

All PCA, Harmony, and SCT-CCA objects retained the same 122,076 unique cell IDs and the same eight sample IDs. Existing annotations and confidence levels were aligned by cell ID. No new clustering or annotation was performed in the agreement analysis.

![Cell-label agreement by method combination](report_figures/results/12_annotation_agreement_2026-12-20/figures/agreement_by_method_combination.png)

### 9.1 Three-method agreement

The upper comparison includes unresolved and proliferating labels. The lower biological-identity comparison excludes 8,011 cells assigned either of those labels by at least one method.

| Scope | All three agree | Exactly two agree | All three disagree |
|---|---:|---:|---:|
| All labels | 100,914 (82.66%) | 20,339 (16.66%) | 823 (0.67%) |
| Biological identities only | 99,034 (86.82%) | 14,666 (12.86%) | 365 (0.32%) |

[Agreement figure PDF](report_figures/results/12_annotation_agreement_2026-12-20/figures/agreement_by_method_combination.pdf) · [Method-combination counts](report_figures/results/12_annotation_agreement_2026-12-20/agreement_by_method_combination.csv) · [Combined per-cell annotations](report_figures/results/12_annotation_agreement_2026-12-20/combined_annotations_per_cell.csv.gz)

### 9.2 Pairwise agreement

| Method pair | All labels | Biological identities only |
|---|---:|---:|
| PCA vs Harmony | 0.934 | 0.945 |
| PCA vs SCT-CCA | 0.819 | 0.861 |
| Harmony vs SCT-CCA | 0.833 | 0.875 |

Values are Cohen's kappa.

![PCA vs Harmony confusion matrix](report_figures/results/12_annotation_agreement_2026-12-20/figures/confusion_pca_vs_harmony.png)

![PCA vs SCT-CCA confusion matrix](report_figures/results/12_annotation_agreement_2026-12-20/figures/confusion_pca_vs_sct_cca.png)

![Harmony vs SCT-CCA confusion matrix](report_figures/results/12_annotation_agreement_2026-12-20/figures/confusion_harmony_vs_sct_cca.png)

[Pairwise confusion matrices](report_figures/results/12_annotation_agreement_2026-12-20/pairwise_confusion_matrices.csv) · [Kappa values](report_figures/results/12_annotation_agreement_2026-12-20/pairwise_cohen_kappa.csv)

### 9.3 T-cell and macrophage overlap

| Major cell type | Union across methods | Unanimous across all three | Discordant cells | Unanimous / union |
|---|---:|---:|---:|---:|
| T cells | 13,526 | 10,068 | 3,458 | 74.4% |
| Macrophages | 31,847 | 21,359 | 10,488 | 67.1% |

T-cell discordance prominently included PCA/Harmony T cells assigned NK cells by SCT-CCA and unresolved states assigned T cells by SCT-CCA. Macrophage discordance included neutrophil calls by PCA/Harmony assigned macrophages by SCT-CCA and epithelial/macrophage mixing patterns.

![Cell-type Jaccard similarity](report_figures/results/12_annotation_agreement_2026-12-20/figures/cell_type_jaccard_heatmap.png)

![Agreement by cell type](report_figures/results/12_annotation_agreement_2026-12-20/figures/agreement_by_cell_type.png)

[Overlap metrics](report_figures/results/12_annotation_agreement_2026-12-20/cell_type_overlap_metrics.csv) · [T-cell/macrophage summary](report_figures/results/12_annotation_agreement_2026-12-20/t_cell_macrophage_summary.csv) · [Discordant patterns](report_figures/results/12_annotation_agreement_2026-12-20/t_cell_macrophage_discordant_patterns.csv) · [Alternative labels](report_figures/results/12_annotation_agreement_2026-12-20/t_cell_macrophage_alternative_labels.csv) · [Agreement by sample](report_figures/results/12_annotation_agreement_2026-12-20/figures/agreement_by_sample.png)

## Section 10: TCR-based T-cell validation

### 10.1 TCR matching and definitions

Eight sample-specific filtered contig annotation files were matched to the 122,076
QC-passed RNA-seq cells using sample ID plus original 10x barcode. This TCR
analysis did not add back RNA-seq cells that failed QC or doublet filtering.
The TCR contig files themselves were already filtered upstream, and the
matched TCR cells were therefore both from the QC-passing RNA-seq set and
from already-filtered TCR contig files.

A cell was TCR-positive if at least one cell-associated contig was productive
and recognized as TRA or TRB. A paired TRA/TRB cell required at least one
productive contig of each chain. The high-confidence flag was not used as an
additional filter.

No productive TRG or TRD contigs were observed in the available files. Therefore, this validation cannot directly evaluate gamma-delta T cells.

[TCR file validation](report_figures/results/13_tcr_validation_2026-12-20/tcr_file_validation.csv) · [Chain summary](report_figures/results/13_tcr_validation_2026-12-20/tcr_chain_summary_by_sample.csv) · [Matched per-cell metadata](report_figures/results/13_tcr_validation_2026-12-20/tcr_matched_annotation_metadata.csv.gz)

### 10.2 Overall recovery and capture

| Method | Annotated T cells | TCR-positive T cells | T-cell recovery | Paired TRA/TRB | Matched TCR-positive cells | TCR-positive capture |
|---|---:|---:|---:|---:|---:|---:|
| PCA | 12,814 | 9,787 | 76.4% | 8,386 | 10,589 | 92.4% |
| Harmony | 12,436 | 9,464 | 76.1% | 8,153 | 10,589 | 89.4% |
| SCT-CCA | 10,810 | 7,979 | 73.8% | 6,631 | 10,589 | 75.4% |

Recovery was defined as productive-TCR evidence among cells labeled T. Capture was defined as annotated-T cells among all 10,589 matched productive-TCR cells.

![TCR recovery and capture by method](report_figures/results/13_tcr_validation_2026-12-20/figures/tcr_recovery_and_capture_by_method.png)

### 10.3 TCR-positive cells not labeled T

| Method | Productive TCR but not labeled T |
|---|---:|
| PCA | 802 |
| Harmony | 1,125 |
| SCT-CCA | 2,610 |

The frequent non-T labels were:

- **PCA:** unresolved 460; epithelial 94; macrophage 55; plasma 50; dendritic 38.
- **Harmony:** unresolved 457; proliferating 364; epithelial 76; macrophage 61; plasma 50.
- **SCT-CCA:** NK 1,943; proliferating 280; dendritic 100; epithelial 78; macrophage 61.

![TCR-positive but not T-labeled UMAPs](report_figures/results/16_tcr_umap_validation_2026-12-23/tcr_positive_not_annotated_t.png)

![T-labeled but TCR-undetected UMAPs](report_figures/results/16_tcr_umap_validation_2026-12-23/annotated_t_without_detectable_tcr.png)

[TCR-positive/non-T UMAP PDF](report_figures/results/16_tcr_umap_validation_2026-12-23/tcr_positive_not_annotated_t.pdf) · [T-labeled/TCR-undetected UMAP PDF](report_figures/results/16_tcr_umap_validation_2026-12-23/annotated_t_without_detectable_tcr.pdf) · [UMAP highlight counts](report_figures/results/16_tcr_umap_validation_2026-12-23/tcr_umap_highlight_counts.csv)

### 10.4 Targeted RNA expression in TCR-supported discrepancies

The targeted comparison used the existing Harmony-object log-normalized RNA layer for all methods. TCR-positive non-T cells were compared with TCR-negative cells from the same cluster and with TCR-supported annotated T cells.

#### Unresolved clusters

![PCA unresolved cluster marker expression](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/pca_unresolved_marker_dotplot.png)

![Harmony unresolved cluster marker expression](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/harmony_unresolved_marker_dotplot.png)

PCA unresolved cluster 31 and Harmony unresolved cluster 26 showed T-cell RNA together with Rag1, Dntt, and immature/developing lymphocyte markers. This supports an immature or developing T-like interpretation but does not establish a specific developmental stage or tissue of origin.

- PCA cluster 31: 330/460 cells had Cd3d or Cd3e plus Rag1 and Dntt.
- Harmony cluster 26: 332/457 had Cd3d or Cd3e plus Rag1 and Dntt.
- TCR-negative cells in those same clusters also showed immature-marker expression.

[PCA unresolved PDF](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/pca_unresolved_marker_dotplot.pdf) · [Harmony unresolved PDF](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/harmony_unresolved_marker_dotplot.pdf)

#### Harmony proliferating clusters

![Harmony proliferating cluster marker expression](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/harmony_proliferating_marker_dotplot.png)

Harmony cluster 28 contained 346 TCR-positive cells: 98% expressed Cd3e and 96% expressed Mki67. This supports a proliferating T-like population. Cluster 16 contained only 18 TCR-positive cells and showed weak, heterogeneous T-marker detection; it could not be confidently resolved.

[Harmony proliferating PDF](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/harmony_proliferating_marker_dotplot.pdf)

#### SCT-CCA NK-labeled cluster

![SCT-CCA NK cluster marker expression](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/sct_cca_nk_marker_dotplot.png)

Among 1,943 TCR-positive cells in SCT-CCA NK cluster 11:

- 97% expressed Cd3e.
- 99% expressed Nkg7.
- 229/1,943 had Cd3d or Cd3e together with Ncr1 or Klrb1c.

This is consistent with cytotoxic T-like cells sharing markers with NK cells. It does not establish NKT identity.

[SCT-CCA NK PDF](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/sct_cca_nk_marker_dotplot.pdf)

[Marker panel](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/marker_panel.csv) · [Expression summaries](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/marker_expression_by_group.csv) · [TCR evidence by group](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/comparison_group_tcr_evidence.csv) · [Sample composition](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/comparison_group_sample_counts.csv) · [Within-cell detection](report_figures/results/17_tcr_expression_investigation_2026-12-23_v2/within_cell_marker_detection.csv)

## Section 11: Integrated interpretation and limitations

1. **PCA, SCT-PCA, Harmony, and SCT-CCA were different analytical representations.** PCA and SCT-PCA were uncorrected embeddings. Harmony and CCA modified low-dimensional neighbor and clustering spaces.
2. **Marker testing used RNA expression.** Marker genes were identified from log-normalized RNA, not integrated latent coordinates.
3. **Cell-type annotations are preliminary.** They are cluster-level or manually consolidated labels, not definitive biological identities.
4. **Method agreement was high for stable identities.** Biological-identity agreement was 86.82% across all three methods after excluding unresolved and proliferating calls.
5. **TCR evidence supported T-lineage hypotheses.** Recovery was 73.8–76.4% across methods, and unresolved, proliferating, and NK-like discrepancies contained plausible T-like RNA profiles.
6. **TCR absence does not prove non-T identity.** TCR detection is affected by library filtering, chain pairing, RNA dropout, barcode matching, and assay sensitivity.
7. **TCR data could not validate gamma-delta cells.** No TRG/TRD contigs were observed.
8. **KL/KLN group assignments are available.** A–D are KL and E–H are KLN. Genotype values remain unassigned, and the capture-level pooled compositions remain descriptive until sample-replicate statistics are performed.
9. **Batch correction may remove biology.** Capture correction can remove capture-associated biological differences in addition to technical effects.
10. **Ambient RNA and doublets remain unresolved.** Surfactant, epithelial, myeloid, and mixed lineage signals may reflect ambient RNA, residual doublets, or low-quality cells.
11. **No inference of malignancy was performed.** Cancer-like CellMarker hits and unusual epithelial markers are screening signals only.
12. **No TCR clonotype, subclustering, CNV, differential-abundance, or group-comparison analysis was completed.**

## Section 12: Source reports and reproducibility

- [14 December 2026 status report](https://github.com/naimafahmi/mouse_multimodal/blob/main/analysis_report_2026-12-14.md)
- [16 December 2026 PCA report](report_figures/text/analysis_report_2026-12-16.md)
- [20 December 2026 Harmony report](report_figures/text/analysis_report_2026-12-20.md)
- [20 December 2026 Seurat 6 SCT/CCA report](report_figures/text/analysis_report_seurat6_sct_cca_2026-12-20.md)
- [20 December 2026 annotation agreement report](report_figures/text/analysis_report_annotation_agreement_2026-12-20.md)
- [20 December 2026 TCR validation report](report_figures/text/analysis_report_tcr_validation_2026-12-20.md)
- [23 December 2026 Harmony missed-T-cell report](report_figures/text/analysis_report_harmony_missed_t_cells_2026-12-23.md)
