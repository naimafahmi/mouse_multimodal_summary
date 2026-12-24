# Mouse lung single-cell RNA-seq: Harmony analysis and preliminary annotation

**Report date:** 20 December 2026  
**Scope:** Harmony integration, resolution-0.6 clustering, marker and annotation
evidence, and preliminary consolidation of the Harmony clusters. This report
reuses the existing 122,076-cell analysis; it does not rerun filtering,
normalization, PCA, Harmony, clustering, UMAP, marker testing, or evidence
scoring. Labels are exploratory and not validated cell identities.

All compact files, figures, scripts, and logs for this report are collected in
[`report_figures_2026-12-20/`](report_figures_2026-12-20/). Large Seurat RDS
objects remain in the project results directories and are intentionally not
copied into this package or uploaded.

## 1. Input data and sample labels

The analysis began with eight Cell Ranger filtered mouse GEX matrices using
`refdata-gex-GRCm39-2024-A`. Samples A–H correspond to captures 1916, 1992,
1993, 1996, 2012, 2010, 2161, and 2141. They are capture labels, not confirmed
experimental groups. Group and genotype fields are unassigned, so no
condition-level comparisons are made.

The assay measured gene expression, not ATAC. TCR libraries exist, but TCR
data were not integrated in this analysis.

## 2. Cell filtering and retained data

QC and doublet filtering were performed separately for each capture before
merging:

1. `scuttle::isOutlier` used three MADs on log-transformed RNA counts and
   detected genes for lower cutoffs, and three MADs on mitochondrial
   percentage for an upper cutoff. No upper count or gene cutoff was applied.
2. `scDblFinder` was run per capture on QC-passing cells, using its default
   10x expected-doublet-rate assumptions.
3. Filtered objects were merged with sample-prefixed cell names; original
   barcodes and raw RNA counts were retained.

Sequentially, 0 low-count cells, 41 low-gene cells, 20,229 high-mitochondrial
cells, and 17,726 predicted doublets were removed from the 160,072 input
cells, leaving 122,076. This filtering was not changed or repeated for the
Harmony analysis.

| Sample | ID | Input cells | Retained cells |
|---|---:|---:|---:|
| A | 1916 | 26,315 | 19,586 |
| B | 1992 | 23,305 | 16,973 |
| C | 1993 | 18,211 | 13,727 |
| D | 1996 | 15,765 | 12,088 |
| E | 2012 | 16,926 | 13,284 |
| F | 2010 | 16,941 | 13,154 |
| G | 2161 | 21,288 | 16,622 |
| H | 2141 | 21,321 | 16,642 |
| **Total** | | **160,072** | **122,076** |

Per-sample QC thresholds and retention files are in
[`preprocessing/`](report_figures_2026-12-20/preprocessing/), and the combined
retention table is
[`integration/sample_retention.csv`](report_figures_2026-12-20/integration/sample_retention.csv).

## 3. Normalization, PCA, and Harmony integration

The joint Seurat workflow applied `LogNormalize` with scale factor 10,000,
selected 3,000 variable genes with the VST method, scaled those genes, and
computed 50 principal components. The random seed was `20261214`.

Harmony 2.0.5 was run on PCA dimensions 1–30, using `sample_id` as the
correction variable. It converged after seven iterations. Harmony corrects
the low-dimensional representation; it does not replace the RNA counts or
normalized expression used for marker testing. Correcting by sample can remove
biological as well as technical differences.

Seurat neighbors and clustering were run on both the uncorrected PCA and
Harmony representations, using dimensions 1–30 and resolutions 0.2, 0.4,
0.6, 0.8, and 1.0. UMAPs were computed from the corresponding 30-dimensional
representations. Harmony cluster counts were 21, 25, 34, 38, and 43 at those
resolutions, respectively. Resolution 0.6 (34 clusters) was selected for the
marker/evidence follow-up; this is exploratory, not a final model choice.

The package contains the Harmony UMAP PDFs and sample-by-cluster tables for
all five resolutions in
[`integration/`](report_figures_2026-12-20/integration/). The 0.6 sample and
cluster views are also shown below.

![Harmony UMAP colored by sample](report_figures_2026-12-20/figures/harmony/umap_harmony_sample.png)

![Harmony UMAP colored by resolution-0.6 cluster](report_figures_2026-12-20/figures/harmony/umap_harmony_res_0.6.png)

![Harmony UMAP split by sample](report_figures_2026-12-20/figures/harmony/umap_harmony_split_sample.png)

## 4. Sample-mixing assessment

The batch assessment compared PCA and Harmony neighbor graphs within the
uncorrected PCA resolution-0.6 baseline clusters. It counted within-cluster
neighbor edges connecting cells from the same sample and compared the
observed fraction with a composition-based expectation. This is descriptive,
not a statistical test, and the number of eligible edges differs by graph.

| Graph | Eligible edges | Same-sample edges | Composition expectation |
|---|---:|---:|---:|
| PCA | 2,236,639 | 55.0% | 33.6% |
| Harmony | 1,927,035 | 39.6% | 28.3% |

Harmony shows more sample mixing by this measure, but residual structure can
reflect cell composition, technical effects, rare subtypes, or biological
condition. This metric alone does not establish that Harmony is preferable.
Tables and interpretation are in
[`batch_assessment/`](report_figures_2026-12-20/batch_assessment/).

## 5. Harmony marker testing

Job `25492858` tested each Harmony cluster against the remaining cells with
Seurat 5.3.1 `FindAllMarkers`. Markers were calculated from the original
LogNormalize RNA assay, not from Harmony-corrected expression.

| Setting | Value |
|---|---|
| Test | Wilcoxon rank-sum |
| Direction | Positive markers only |
| Minimum detection | `min.pct = 0.1` |
| Log-fold-change threshold | `logfc.threshold = 0.25` |
| Return threshold | `return.thresh = Inf` |
| Maximum cells per identity | `Inf` (all cells) |
| Seed | `20261214` |
| Presto | Not installed; Seurat base Wilcoxon implementation used |

The output contains **97,438 marker rows** for all 34 clusters; **75,893**
have Bonferroni-adjusted `p_val_adj < 0.05`. Setting the return threshold to
`Inf` retains returned positive markers; it does not mean every returned
marker is significant. The job completed successfully in 8 h 51 min 59 s,
with peak process memory about 55.6 GiB.

The complete marker table, top markers, dot plot, heatmap, and session
information are in [`markers/`](report_figures_2026-12-20/markers/). The
Wilcoxon p-values are cell-level exploratory comparisons, not sample-level
differential-expression tests.

## 6. Cluster annotation evidence

Job `25492859` calculated the following evidence from Harmony cluster labels:

1. **CellMarker enrichment:** significant markers (`p_val_adj < 0.05`) were
   tested against 190 mouse lung/immune gene sets using a hypergeometric test,
   a 33,670-gene-symbol universe, and Benjamini–Hochberg adjustment within
   each cluster. This is exploratory: the whole-gene universe does not fully
   match the expression-dependent marker-testing universe, and larger sets
   can rank highly.
2. **Canonical markers and UCell:** the same 14 four-gene signatures were
   used for canonical-marker plots and UCell scores. Per-cell UCell scores
   were reused from the PCA evidence object only after checking that cell IDs
   and signature definitions matched, then averaged by Harmony cluster. UCell
   scores are expression-based cross-checks, not Harmony-corrected scores.
3. **SingleR:** cluster-level labels were recomputed with
   `celldex::MouseRNAseqData` (SingleR 2.8.0). This normal-tissue reference
   lacks useful lung epithelial, erythroid, platelet, and plasma labels;
   disagreement for those types is not strong contrary evidence.

The evidence job completed successfully in 7 min 36 s, with peak process
memory about 28.2 GiB. CellMarker tables, signatures, UCell means, SingleR
predictions, and the cluster dot plot are in
[`annotation_evidence/`](report_figures_2026-12-20/annotation_evidence/).

Alveolar-II surfactant genes and scores occur in many non-epithelial clusters,
consistent with possible ambient RNA in lung dissociations. The Alveolar-II
score was not used alone to assign epithelial identity; no ambient-RNA
correction was performed.

## 7. Preliminary consolidation of the 34 Harmony clusters

The mapping consolidates the 34 clusters into preliminary major cell types.
It was created after reviewing markers, CellMarker, UCell, SingleR, and sample
composition; it is a manual review, not a trained classifier or validated
cell identity. Confidence is qualitative: *high* indicates broadly
concordant evidence, *moderate* indicates an atypical, mixed, proliferative,
or otherwise review-worthy profile, and *low* means unresolved.

| Cluster | Cells | Largest sample | Preliminary type (confidence) | Selected markers | CellMarker sets* | UCell top | SingleR (Δ) |
|---:|---:|---|---|---|---|---|---|
| 0 | 14,887 | F 21% | Macrophages (high) | Ccn3, Awat1, Wfdc10, Slc39a2 | Immune cell 45/67; Myeloid cell 45/69 | Myeloid 0.55 | Macrophages (0.26) |
| 1 | 13,068 | H 22% | B cells (high) | 2010309G21Rik, Cd79a, Ms4a1, Cd19 | Macrophage 67/188; Monocyte 60/183; B cell 17/21 | B cell 0.63 | B cells (0.13) |
| 2 | 11,684 | A 59% | Neutrophils (high) | Stfa2l1, Asprv1, S100a9, Cstdc4 | Neutrophil 30/42; Immune cell 30/67 | Neutrophil 0.54 | Granulocytes (0.40) |
| 3 | 7,483 | C 49% | Epithelial cells (high) | Upk3bl, Sprr1a, Drd3, S100a14 | Epithelial cell 207/343 | Epithelial 0.92 | Endothelial cells (0.22) |
| 4 | 7,280 | G 21% | Epithelial cells (moderate) | Rimbp2, Sh3rf3, Foxp2, Kctd8 | Epithelial cell 152/343; Brush cell 63/301 | Alveolar II 0.63 | Macrophages (0.07) |
| 5 | 5,571 | B 17% | T cells (moderate) | Dapl1, Slc28a2b, 5830468F06Rik, Lef1 | Monocyte 49/183; T cell 17/29 | Alveolar II 0.44 | T cells (0.06) |
| 6 | 4,884 | F 17% | Endothelial cells (high) | Gja4, Ces2e, Gpihbp1, Plvap | Endothelial cell 147/163 | Endothelial 0.70 | Endothelial cells (0.14) |
| 7 | 4,776 | B 33% | Epithelial cells (moderate) | Atp6v1g3, S100g, Cbr2, Ly6g6c | Epithelial cell 114/343; Type II pneumocyte 20/31 | Alveolar II 0.72 | Macrophages (0.08) |
| 8 | 4,594 | B 23% | Macrophages (moderate) | Cdkn2a, Fabp4, Hebp1, Fabp5 | Plasmacytoid dendritic cell 45/169; Macrophage 44/188 | Alveolar II 0.57 | Macrophages (0.16) |
| 9 | 4,319 | H 25% | Endothelial cells (high) | Kcnh1, Ldb2, Samd12, Adamts9 | Endothelial cell 102/163 | Alveolar II 0.59 | Endothelial cells (0.07) |
| 10 | 4,153 | A 25% | Macrophages (high) | Folr2, Ccl8, Ccl7, Ccl12 | Immune cell 57/67; Macrophage 49/72 | Myeloid 0.75 | Macrophages (0.17) |
| 11 | 4,026 | D 17% | Monocytes (high) | Cd300e, Arhgef37, Tgm3, Adgre4 | Immune cell 56/67; Monocyte 69/183 | Myeloid 0.69 | Monocytes (0.33) |
| 12 | 3,958 | B 21% | T cells (high) | Scart1, Trgv6, Il23r, Il17a | Natural killer cell 45/128; T cell 22/34 | Alveolar II 0.39 | T cells (0.70) |
| 13 | 3,757 | A 52% | Epithelial cells (moderate) | Igkv3-12, Aldh1a3, Cldn2, Npy | Epithelial cell 109/343 | Epithelial 0.57 | Macrophages (0.04) |
| 14 | 3,329 | H 21% | Endothelial cells (high) | Tmeff2, Lmntd1, Rgs6, Gnao1 | Endothelial cell 98/163 | Alveolar II 0.58 | Endothelial cells (0.06) |
| 15 | 2,907 | D 36% | T cells (high) | Gzmk, Ifngas1, Cd160, Ccl5 | T cell 23/29; Natural killer cell 54/128 | T cell 0.48 | T cells (0.18) |
| 16 | 2,854 | G 19% | Proliferating cells (moderate) | Pclaf, Birc5, Ska1, Bub1 | Fibroblast 71/139; Plasmacytoid dendritic cell 68/169 | Myeloid 0.48 | Macrophages (0.18) |
| 17 | 2,642 | G 25% | Epithelial cells (moderate) | Orm3, Fxyd4, Npw, Scgb1c1 | Epithelial cell 238/343; Type II pneumocyte 24/31 | Alveolar II 0.82 | Endothelial cells (0.05) |
| 18 | 2,507 | B 21% | NK cells (high) | Klra8, Ncr1, Cma1, Klrb1a | Natural killer cell 59/128 | NK cell 0.79 | NK cells (0.05) |
| 19 | 2,300 | H 19% | Fibroblasts (high) | Unc5c, Lama2, Gli2, Astn2 | Matrix fibroblast 104/163; Fibroblast 45/139 | Alveolar II 0.51 | Fibroblasts (0.61) |
| 20 | 2,189 | A 20% | Dendritic cells (high) | Il12b, Ccl22, Cd209c, Gpr33 | Plasmacytoid dendritic cell 65/169; Dendritic cell 24/28 | Dendritic 0.58 | Monocytes (0.18) |
| 21 | 1,933 | A 81% | Epithelial cells (moderate) | Aldh1a3, Npy, Hmga2, Cpe | Epithelial cell 92/343 | Epithelial 0.77 | Macrophages (0.04) |
| 22 | 1,784 | H 22% | Macrophages (high) | Fcrls, Aif1, Ccl12, Ms4a7 | Plasmacytoid dendritic cell 55/169; Macrophage 52/188 | Macrophage 0.60 | Macrophages (0.16) |
| 23 | 1,398 | E 33% | Erythroid cells (high) | Apol11b, Hbb-bt, Alas2, Gypa | Erythroid terminal differentiation cell 6/8 | Alveolar II 0.59 | Macrophages (0.11) |
| 24 | 937 | B 26% | Unresolved (low) | Gm13266, Htr2c, Gm5427, Slc39a12 | Immune cell 28/67; Brush cell 63/301 | Alveolar II 0.42 | Macrophages (0.28) |
| 25 | 717 | H 45% | Platelets/megakaryocytes (moderate) | Prg4, Tubb1, Alox15, Gp1ba | Immune cell 27/67; Myeloid cell 27/69 | Myeloid 0.47 | Macrophages (0.06) |
| 26 | 516 | H 46% | Unresolved (low) | Gm32004, BB031773, Insl5, Rag1 | Natural killer cell 29/128; T cell 14/34 | T cell 0.59 | T cells (0.06) |
| 27 | 390 | B 25% | Epithelial cells (high) | Fgg, Fga, Serpina10, Bex4 | Epithelial cell 216/343; Type II pneumocyte 29/31 | Alveolar II 0.95 | Endothelial cells (0.08) |
| 28 | 389 | D 30% | Proliferating cells (moderate) | H2ac10, H1f5, Fbxo5, Mxd3 | Fibroblast 82/139; Monocyte 85/183 | T cell 0.51 | T cells (0.57) |
| 29 | 346 | G 26% | Endothelial cells (high) | Pld5, Gria2, Cdh8, Ptx3 | Endothelial cell 135/163; Fibroblast 74/139 | Endothelial 0.47 | Endothelial cells (0.11) |
| 30 | 233 | D 32% | Plasma cells (high) | Iglv3, Jchain, Prg2, Igkv2-109 | B cell 11/21; Plasma cell 8/12 | Plasma 0.66 | B cells (0.46) |
| 31 | 178 | A 23% | Epithelial cells (high) | Zbbx, Lrriq1, Cfap65, Cfap44 | Epithelial cell 139/343; Ciliated cell 35/37 | Epithelial 0.51 | Epithelial cells (0.14) |
| 32 | 47 | E 36% | B cells (high) | Gm13091, Cacna1i, Crisp3, Trim7 | B cell 25/54; Follicular B cell 8/8 | B cell 0.64 | B cells (0.12) |
| 33 | 40 | C 100% | Epithelial cells (moderate) | Ascl4, Bpifb4, Orm3, Muc5ac | Epithelial cell 169/343; Endothelial cell 59/163; Cancer cell 13/31 | Epithelial 0.83 | Endothelial cells (0.06) |

\* CellMarker entries are overlap/set size. The full ranked enrichment table is
packaged in `annotation_evidence/cellmarker_enrichment.csv`. UCell scores and
SingleR labels are cross-checks, not ground truth.

The mapping assigns 86,070 cells (70.5%) to high-confidence clusters,
34,553 (28.3%) to moderate-confidence clusters, and 1,453 (1.2%) to the two
low-confidence unresolved clusters. The mapping input, output table,
confidence/review notes, marker signature detection, and conflict flags are
in [`annotations/`](report_figures_2026-12-20/annotations/) and
[`major_celltypes/`](report_figures_2026-12-20/major_celltypes/).

### Major cell-type totals

| Major cell type | Clusters | Cells | % of all cells |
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

![Harmony UMAP by preliminary major cell type](report_figures_2026-12-20/figures/harmony/umap_major_cell_type.png)

![Harmony UMAP by major cell type, split by sample](report_figures_2026-12-20/figures/harmony/umap_major_cell_type_split_sample.png)

### Major cell-type marker dot plots

The first plot shows the original four-gene canonical signatures, retained for
comparison. The two new plots use existing Harmony resolution-0.6
cluster-versus-rest DE results and the full local CellMarker mouse reference;
the canonical list was not used to select their genes. Candidates require a
significant positive cluster marker (Bonferroni-adjusted `p < 0.05`) and
matching CellMarker support for the biological cell type.

Within each type, genes are ranked by the equal-weight mean of their percentile
ranks for median supporting-cluster log2 fold change, type-wide detection
percentage, detection specificity versus the most-expressing other annotation
group, and fraction of constituent clusters with significant positive DE.
The 10-gene lists are subsets of the 20-gene lists. Unresolved and proliferating
cells remain visible as rows but are not assigned lineage-marker lists;
proliferation is a cell state. Dot size shows percent expressing and color
shows gene-wise scaled average normalized RNA expression.

The full reference includes tissues and disease states beyond this lung dataset,
so a reference match does not establish specificity here. A missing significant
cluster marker does not establish that the gene is unexpressed in that cluster.
No new DE testing, normalization, clustering, integration, UMAP or cell-type
reassignment was performed.

![Canonical markers grouped by Harmony major cell type](report_figures_2026-12-20/figures/harmony/canonical_markers_dotplot_major_cell_type.png)

*Figure 1. Original four-gene canonical signatures, selected in advance and shown across Harmony major-cell-type annotations.*

![Ten CellMarker-supported markers per Harmony major cell type](results/15_harmony_reference_markers_2026-12-23/harmony_reference_supported_top10_dotplot.png)

*Figure 2. Ten representative markers per biological cell type, selected from significant Harmony cluster DE results with CellMarker support and ranked using dataset-derived expression and cluster consistency.*

![Twenty CellMarker-supported markers per Harmony major cell type](results/15_harmony_reference_markers_2026-12-23/harmony_reference_supported_top20_dotplot.png)

*Figure 3. Twenty representative markers per biological cell type, selected from significant Harmony cluster DE results with CellMarker support and ranked using dataset-derived expression and cluster consistency.*

Download the [10-gene PDF](results/15_harmony_reference_markers_2026-12-23/harmony_reference_supported_top10_dotplot.pdf),
[20-gene PDF](results/15_harmony_reference_markers_2026-12-23/harmony_reference_supported_top20_dotplot.pdf),
[10-gene selections](results/15_harmony_reference_markers_2026-12-23/selected_markers_top10.csv),
[20-gene selections](results/15_harmony_reference_markers_2026-12-23/selected_markers_top20.csv),
and [supporting cluster DE statistics](results/15_harmony_reference_markers_2026-12-23/selected_marker_cluster_de.csv).
The [selection README](results/15_harmony_reference_markers_2026-12-23/README.txt)
documents the reference matching and ranking rules.

### Sample composition

Percent of retained cells within each sample (A–H):

| Major cell type | A | B | C | D | E | F | G | H |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| T cells | 7.2 | 12.7 | 4.1 | 21.3 | 10.3 | 11.9 | 7.4 | 9.4 |
| B cells | 5.8 | 11.2 | 3.0 | 13.9 | 14.9 | 8.7 | 11.6 | 17.7 |
| NK cells | 1.3 | 3.1 | 0.9 | 2.4 | 2.6 | 2.3 | 2.4 | 1.7 |
| Plasma cells | 0.2 | 0.2 | 0.1 | 0.6 | 0.1 | 0.3 | 0.1 | 0.1 |
| Macrophages | 11.0 | 19.1 | 15.7 | 20.6 | 27.7 | 32.0 | 24.0 | 21.0 |
| Monocytes | 1.8 | 2.5 | 2.7 | 5.8 | 4.7 | 2.6 | 3.7 | 3.7 |
| Dendritic cells | 2.2 | 2.2 | 0.9 | 2.0 | 1.5 | 2.4 | 1.6 | 1.4 |
| Neutrophils | 35.0 | 10.9 | 6.3 | 2.5 | 3.6 | 2.4 | 3.6 | 2.5 |
| Epithelial cells | 31.2 | 22.8 | 52.4 | 13.1 | 11.4 | 14.5 | 22.3 | 15.6 |
| Endothelial cells | 1.7 | 9.2 | 8.2 | 11.3 | 11.0 | 14.6 | 15.1 | 15.6 |
| Fibroblasts | 0.7 | 1.9 | 1.7 | 1.9 | 1.7 | 2.1 | 2.6 | 2.7 |
| Erythroid cells | 0.2 | 0.2 | 0.9 | 1.4 | 3.5 | 1.3 | 0.8 | 1.6 |
| Platelets/megakaryocytes | 0.1 | 0.0 | 0.1 | 0.4 | 0.8 | 1.2 | 0.3 | 2.0 |
| Proliferating cells | 1.4 | 2.6 | 2.5 | 2.5 | 3.6 | 2.1 | 3.5 | 3.3 |
| Unresolved | 0.2 | 1.4 | 0.5 | 0.3 | 2.6 | 1.6 | 1.2 | 1.9 |

Sample A is 35.0% neutrophils and 31.2% epithelial cells; sample C is 52.4%
epithelial cells. These are pooled cell fractions, not sample-level
statistical comparisons, and cannot be attributed to genotype or condition
without confirmed group labels.

![Major-cell-type proportions by sample](report_figures_2026-12-20/major_celltypes/major_cell_type_stacked_percent_by_sample.png)

![Major-cell-type percentages by sample](report_figures_2026-12-20/major_celltypes/major_cell_type_heatmap_by_sample.png)

## 8. Review points and limitations

- Clusters 24 and 26 remain unresolved. Cluster 26 has an
  immature-lymphocyte-like profile but no strong mature lineage assignment.
- Cell-cycle genes dominate clusters 16 and 28; cluster 28 also has a T-cell
  signal and needs lineage review.
- Epithelial clusters 4, 7, 17, 21, and 33 have atypical markers or
  cross-check disagreement. Cluster 33 contains only 40 sample-C cells and a
  CellMarker cancer-cell set hit; that hit alone does not establish malignancy.
- Cluster 25 is a 717-cell platelet/megakaryocyte-like population; cluster 32
  is a 47-cell B-cell cluster. Both require caution due to small size.
- Off-lineage signature flags are screening prompts, not proof of
  misclassification; ambient RNA and broadly expressed immune genes can
  contribute.
- No ambient-RNA correction, inferCNV/CNV inference, TCR integration,
  per-cell annotation, group comparison, or sample-level differential model
  has been run. No final manually reviewed annotation has been completed.

## 9. Package contents and reproducibility

The package is organized by analysis step:

| Folder | Contents |
|---|---|
| `figures/harmony/` | Harmony UMAPs, preliminary type UMAPs, canonical dot plots, and sample composition plots |
| `figures/context/` | QC, PCA, and prior baseline figures retained for context |
| `preprocessing/` | Per-capture QC thresholds and retention summaries |
| `integration/` | Harmony cluster composition at all five resolutions, UMAP PDFs, cell retention, gene map, and joint-stage session information |
| `batch_assessment/` | PCA/Harmony sample-mixing results and interpretation |
| `preflight/` | Cell, cluster, sample, and RNA-layer validation |
| `markers/` | Complete Harmony markers, top markers, plots, and session information |
| `annotation_evidence/` | CellMarker, UCell, SingleR, and canonical-signature outputs |
| `major_celltypes/` | Preliminary mapping, cluster/type summaries, sample proportions, plots, and conflict flags |
| `annotations/` | The reviewed-input mapping used for the preliminary consolidation |
| `scripts/` | Copies of the relevant pipeline scripts and Slurm wrappers |
| `logs/` | Harmony marker and evidence job logs |
| `metadata/`, `environment/` | Sample labels and environment specifications |

Harmony jobs `25492858` (markers) and `25492859` (evidence) both completed
with exit code 0. Their logs, runtimes, and peak memory are in `logs/`.
Session information is preserved alongside each result stage.

The approximately 2.2 GB Seurat objects are intentionally excluded from this
package and from GitHub uploads. They remain locally at:

- `results/03_joint_embeddings/joint_pca_harmony.rds`
- `results/06_annotation_evidence/harmony_0.6/joint_with_annotation_evidence.rds`
- `results/08_major_celltypes/harmony_0.6/joint_major_cell_types.rds`

The copied scripts are provided for provenance; they use the original project
root and expect prerequisite files in the original `results/` hierarchy.
They are not runnable from this report package alone. The Harmony mapping and
all compact derived results needed to review this report are included here.
