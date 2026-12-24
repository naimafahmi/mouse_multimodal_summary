# Seurat 6 SCTransform and CCAIntegration analysis

**Report date:** 20 December 2026
**Scope:** Independent sample-wise SCTransform v2, uncorrected SCT-PCA, CCA integration, clustering, marker testing, major-cell-type annotation, and comparison with the existing PCA and Harmony analyses.

The compact figures and supplementary tables are in [`report_figures_seurat6_sct_cca_2026-12-20/`](report_figures_seurat6_sct_cca_2026-12-20/). Large Seurat objects, raw matrices, and the complete marker table remain in the project results directory and are intentionally excluded from this package.

## 1. Summary

The workflow completed on the same **122,076 QC-passed cells from eight mouse samples** used in the existing PCA and Harmony analyses. QC and doublet detection were not repeated. The Seurat 6 branch retained an uncorrected SCT-PCA analysis and a separate CCA-integrated analysis; no earlier results were overwritten.

At resolution 0.6, CCA produced 33 clusters. The independently reviewed mapping assigns 18 clusters (71,852 cells; 58.86%) high confidence, 10 clusters (42,036 cells; 34.43%) moderate confidence, and five clusters (8,188 cells; 6.71%) low confidence. Cluster 16 is unresolved; cluster 25 is classified as proliferating with its underlying lineage unresolved.

The CCA graph showed more sample mixing than either uncorrected PCA or Harmony by the descriptive neighbor-edge metric used here. However, the CCA same-sample edge fraction remained above its sample-composition expectation, so sample association was reduced, not eliminated. Cell-type proportion differences are exploratory and are not sample-level differential-abundance tests.

## 2. Input and environment

The input was the existing QC-passed, Harmony-annotated Seurat object. The exported raw RNA count matrix and metadata were validated before analysis: 33,696 genes, 122,076 unique cell barcodes, and eight sample IDs. Original barcodes, sample IDs, gene identifiers, and prior annotations were retained. No filtering, normalization, PCA, Harmony, or doublet detection was rerun on this input.

Sample labels correspond to capture IDs as follows:

| Label | Sample ID | Cells |
|---|---:|---:|
| A | 1916 | 19,586 |
| B | 1992 | 16,973 |
| C | 1993 | 13,727 |
| D | 1996 | 12,088 |
| E | 2012 | 13,284 |
| F | 2010 | 13,154 |
| G | 2161 | 16,622 |
| H | 2141 | 16,642 |

These are capture labels, not confirmed experimental groups. Group and genotype fields remain unassigned; no condition-level comparisons were performed.

Seurat 6.0.1 was installed in a separate environment at `tooling/envs/seurat6`; the existing Seurat 5 environment was preserved.

| Package | Version |
|---|---:|
| R | 4.4.3 |
| Seurat | 6.0.1 |
| SeuratObject | 5.4.0 |
| sctransform | 0.4.3 |
| glmGamPoi | 1.18.0 |
| Presto | 1.1.0 |
| UCell | 2.10.1 |
| SingleR | 2.8.0 |

The package-version table and per-stage `sessionInfo()` files are in the report bundle.

## 3. Pilot and normalization

Before full-scale analysis, a pilot used 200 cells from each sample (1,600 cells total) and the top 12,000 detected genes. It completed sample-wise SCTransform v2, selected 3,000 consensus features, calculated 50 PCs, ran CCAIntegration using dimensions 1–30, clustered at resolution 0.6, and performed `FindAllMarkers`. It verified eight sample-specific SCT models, their cell membership, successful CCA anchor integration, and one invocation of Presto's Wilcoxon backend.

For the full dataset, RNA counts were split by sample and SCTransform v2 was run sample-wise with glmGamPoi available. This yielded eight sample models and 3,000 consensus variable features. The uncorrected SCT-PCA workflow calculated 50 PCs; neighbors, clusters, and UMAP used dimensions 1–30. Louvain clustering was run at resolutions 0.2, 0.4, 0.6, 0.8, and 1.0.

The PCA run reported 34 selected features without scaled residuals and proceeded without those features; it still returned 50 PCs. The warning is retained in the original job log.

| Resolution | PCA clusters | Harmony clusters | SCT-PCA clusters | SCT-CCA clusters |
|---:|---:|---:|---:|---:|
| 0.2 | 26 | 21 | 27 | 20 |
| 0.4 | 34 | 25 | 39 | 26 |
| 0.6 | 40 | 34 | 47 | 33 |
| 0.8 | 48 | 38 | 53 | 42 |
| 1.0 | 54 | 43 | 59 | 44 |

The uncorrected SCT-PCA UMAPs and cluster views are included in the report bundle. The complete counts are in [`cluster_counts_by_resolution.csv`](report_figures_seurat6_sct_cca_2026-12-20/tables/cluster_counts_by_resolution.csv).

![Uncorrected SCT-PCA UMAP colored by sample](report_figures_seurat6_sct_cca_2026-12-20/figures/sct_pca/umap_sct_pca_sample.png)

## 4. CCA integration and clustering

CCAIntegration used SCT normalization and dimensions 1–30. Seurat's SCT assay carried eight sample-specific models; these were checked for non-empty, non-overlapping cell membership covering the complete cell set. The saved CCA reduction contains 50 columns; the neighbor graph and UMAP used the requested first 30 dimensions.

The integrated neighbor graph, Louvain clustering at the five resolutions above, and CCA UMAP completed on all 122,076 cells. Resolution 0.6 (33 clusters) was selected for marker testing and annotation. The integrated and joined-RNA objects were saved as local checkpoints.

![CCA UMAP colored by sample](report_figures_seurat6_sct_cca_2026-12-20/figures/cca/umap_cca_sample.png)

![CCA UMAP colored by resolution-0.6 cluster](report_figures_seurat6_sct_cca_2026-12-20/figures/cca/umap_cca_res_0.6.png)

![CCA UMAP split by sample](report_figures_seurat6_sct_cca_2026-12-20/figures/cca/umap_cca_split_sample.png)

## 5. Marker identification

`FindAllMarkers` was run on joined, log-normalized RNA expression, not integrated values, for CCA resolution-0.6 clusters. It used Wilcoxon testing with `only.pos = TRUE`, `min.pct = 0.1`, `logfc.threshold = 0.25`, `return.thresh = Inf`, and no per-identity subsampling (`max.cells.per.ident = Inf`).

The run tested all 122,076 cells in 33 clusters and returned **82,954 marker rows**, of which **67,687** passed Bonferroni adjustment. Runtime was 110.1 seconds for the marker analysis and 2 minutes 56 seconds end-to-end. A trace verified that Seurat invoked `presto::wilcoxauc` once for the accelerated Wilcoxon backend. This is why the marker step was much faster than the earlier Seurat 5 runs; cells were not skipped.

Top markers, validation and runtime metrics, and marker plots are included in the report bundle. The full `find_all_markers.csv` is kept local.

## 6. Independent CCA cluster annotation

The annotation was generated independently from the CCA cluster evidence; it did not reuse the previous PCA or Harmony labels to assign CCA cell types.

Evidence comprised:

1. **CellMarker enrichment:** mouse lung/immune marker sets were tested against significant cluster markers using hypergeometric enrichment with within-cluster Benjamini–Hochberg adjustment. The reference contained 190 retained sets.
2. **UCell:** fourteen canonical signatures were scored on RNA counts and summarized by cluster.
3. **SingleR:** cluster-level predictions were recalculated using the MouseRNAseqData reference and its `label.main` labels.
4. **Canonical expression:** marker detection and a canonical-marker dot plot were reviewed alongside marker genes, enrichment, and the UCell/SingleR results.

The mapping covers all 33 CCA clusters:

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

Clusters 16, 21, 25, 29, and 31 have low-confidence labels. Cluster 16 remains unresolved because evidence conflicts across epithelial and myeloid categories. Cluster 25 has a clear cycling signature, but its underlying lineage is not established. The automated canonical-signature check also flags lineage conflicts for clusters 21, 22, and 29. These flags are prompts for review, not proof of doublets or contamination. Per-cluster review notes and conflict details are in [`cca_cluster_annotation_review.csv`](report_figures_seurat6_sct_cca_2026-12-20/tables/cca_cluster_annotation_review.csv) and [`lineage_conflict_flags.csv`](report_figures_seurat6_sct_cca_2026-12-20/tables/lineage_conflict_flags.csv).

![CCA UMAP colored by major cell type](report_figures_seurat6_sct_cca_2026-12-20/figures/major_celltypes/umap_major_cell_type.png)

![Major cell-type proportions by sample](report_figures_seurat6_sct_cca_2026-12-20/figures/major_celltypes/major_cell_type_stacked_percent_by_sample.png)

## 7. PCA, Harmony, and SCT/CCA comparison

Cell IDs and sample metadata matched exactly across the PCA, Harmony, and SCT/CCA objects. The PCA and Harmony labels below are the existing preliminary mappings; CCA uses its separate mapping. Thus composition differences can reflect both clustering and annotation decisions.

### Cluster membership at resolution 0.6

| Method pair | Adjusted Rand index |
|---|---:|
| PCA vs Harmony | 0.755 |
| PCA vs SCT-PCA | 0.594 |
| PCA vs SCT-CCA | 0.547 |
| Harmony vs SCT-PCA | 0.504 |
| Harmony vs SCT-CCA | 0.590 |
| SCT-PCA vs SCT-CCA | 0.479 |

The pairwise ARI summary and cluster-membership tables are included in the report bundle. These ARIs compare cluster membership, not annotation correctness.

### Sample mixing

Mixing was measured on each method's 20-neighbor graph, restricting edges to cells within the original PCA resolution-0.6 baseline clusters. The expected fraction is based on the observed sample composition within those baseline clusters; this is descriptive, not a significance test.

| Method | Observed same-sample edge fraction | Expected fraction |
|---|---:|---:|
| PCA | 0.550 | 0.336 |
| Harmony | 0.396 | 0.283 |
| SCT-PCA | 0.769 | 0.337 |
| SCT-CCA | 0.349 | 0.269 |

SCT-CCA had the lowest same-sample edge fraction among the four graphs and was closer to its expected fraction than SCT-PCA, consistent with improved sample mixing after CCA. Its observed fraction still exceeded expectation, indicating residual sample association. This metric alone cannot establish that all biological variation was preserved or rule out overcorrection.

### Major cell-type composition

| Major type | PCA (%) | Harmony (%) | SCT-CCA (%) |
|---|---:|---:|---:|
| Epithelial cells | 24.90 | 23.33 | 24.09 |
| Macrophages | 20.29 | 20.82 | 22.57 |
| B cells | 10.71 | 10.74 | 10.79 |
| Endothelial cells | 10.00 | 10.55 | 10.69 |
| T cells | 10.50 | 10.19 | 8.86 |
| Neutrophils | 9.72 | 9.57 | 5.62 |
| NK cells | 2.04 | 2.05 | 3.75 |
| Dendritic cells | 1.88 | 1.79 | 2.65 |
| Unresolved | 1.29 | 1.19 | 3.10 |

Broad epithelial, macrophage, B-cell, and endothelial populations are represented in all three analyses. CCA's independent mapping assigns fewer cells to neutrophils and more to NK, dendritic, and unresolved categories than the previous mappings. These differences need biological review; because the CCA mapping is independent and some clusters are ambiguous, they should not be attributed to integration alone. Full major-type totals and sample-wise counts/proportions are in [`major_cell_type_totals_by_method.csv`](report_figures_seurat6_sct_cca_2026-12-20/tables/major_cell_type_totals_by_method.csv) and [`major_cell_type_by_sample_and_method.csv`](report_figures_seurat6_sct_cca_2026-12-20/tables/major_cell_type_by_sample_and_method.csv).

## 8. Runtime and peak memory

Peak memory is the completed job's Slurm `MaxRSS`, converted to GiB and rounded. Wall time is from Slurm accounting.

| Stage | Wall time | Peak memory |
|---|---:|---:|
| Sample-wise SCT and uncorrected PCA | 25 min 19 sec | 35.5 GiB |
| CCA integration, clustering, and UMAP | 37 min 09 sec | 38.0 GiB |
| CCA marker identification | 2 min 56 sec | 28.4 GiB |
| CellMarker, UCell, and SingleR evidence | 18 min 43 sec | 39.4 GiB |
| Major-cell-type annotation and figures | 11 min 52 sec | 22.4 GiB |
| PCA/Harmony/CCA comparison | 2 min 08 sec | 26.8 GiB |

The analysis and output objects are retained locally under `results/11_seurat6_sct_cca_2026-12-20/`. The report bundle is approximately 7.1 MB and contains no RDS files or full marker table. It contains compact tables, plots, environment versions, and session information.

## 9. Scope and limitations

- The PCA/Harmony/CCA graph-mixing comparison is descriptive and uses the original PCA resolution-0.6 clusters as its baseline.
- Cell-type abundance comparisons are pooled across cells; they are not sample-level statistical tests.
- Capture labels are not confirmed experimental groups, so no condition-level conclusions are made.
- Annotation confidence is deliberately lower for the ambiguous clusters listed above; canonical signatures may flag mixed lineage signals.
- No T-cell subclustering, TCR integration, or scSLIDE analysis was performed.
- Large Seurat objects, raw counts, full per-cell scores, and the complete marker table remain local and are not included in the compact report package.

For the prior PCA/Harmony analysis and its figures, see [`analysis_report_2026-12-20.md`](analysis_report_2026-12-20.md) and [`report_figures_2026-12-20/`](report_figures_2026-12-20/). That report was not modified for this SCT/CCA analysis.
