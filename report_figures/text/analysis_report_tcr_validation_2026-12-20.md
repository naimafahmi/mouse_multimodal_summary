# TCR-based T-cell validation across annotation methods

**Date:** 20 December 2026

**Methods:** PCA, Harmony, and SCT-CCA annotations at resolution 0.6.

## Inputs and matching

The existing per-cell annotation table and eight sample-specific `filtered_contig_annotations.csv` files were used. All 122,076 QC-passed cells were retained. TCR barcodes were matched by the composite of sample ID and original 10x barcode; unmatched TCR barcodes are reported in the file validation table and were not assigned to cells from other samples.

Observed chain types: **TRA, TRB**. Per-sample file correspondence and contig/barcode counts are in [`tcr_file_validation.csv`](results/13_tcr_validation_2026-12-20/tcr_file_validation.csv); productive counts by chain are in [`tcr_chain_summary_by_sample.csv`](results/13_tcr_validation_2026-12-20/tcr_chain_summary_by_sample.csv).

A cell is TCR-positive if at least one `is_cell=true` contig has `productive=true` and a recognized TCR chain. A paired alpha/beta cell has at least one productive TRA and one productive TRB contig. Each cell is counted once for either criterion regardless of extra contigs; the `high_confidence` flag was not used as an additional filter.

## Overall T-cell recovery and capture

Recovery is the percentage of each method's annotated T cells with productive TCR evidence. Capture is the percentage of all matched TCR-positive cells that the method labels as T cells. Paired TRA/TRB counts are shown separately.

| method | annotated_t_cells | t_cells_with_productive_tcr | t_cell_tcr_recovery_percent | t_cells_with_productive_TRA_TRB_pair | t_cell_TRA_TRB_pair_percent | matched_productive_tcr_positive_cells | productive_tcr_positive_cells_annotated_t | tcr_positive_capture_percent | productive_TRG_TRD_pair_cells |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| PCA | 12,814 | 9,787 | 76.4% | 8,386 | 65.4% | 10,589 | 9,787 | 92.4% | 0 |
| Harmony | 12,436 | 9,464 | 76.1% | 8,153 | 65.6% | 10,589 | 9,464 | 89.4% | 0 |
| SCT-CCA | 10,810 | 7,979 | 73.8% | 6,631 | 61.3% | 10,589 | 7,979 | 75.4% | 0 |

![T-cell TCR recovery and annotation capture by method](results/13_tcr_validation_2026-12-20/figures/tcr_recovery_and_capture_by_method.png)

## UMAP views of TCR evidence and T-cell annotations

These views, added on 23 December, use each method's existing UMAP and
resolution-0.6 labels. Orange or blue points are highlighted over all
122,076 QC-passed cells in grey; the panels use different embeddings and
their coordinates are not directly aligned. Productive TCR evidence follows
the definition above; only TRA and TRB contigs were observed.

| Method | Productive TCR, not annotated T | Annotated T, without productive TCR |
| --- | ---: | ---: |
| PCA | 802 | 3,027 |
| Harmony | 1,125 | 2,972 |
| SCT-CCA | 2,610 | 2,831 |

![UMAPs highlighting productive TCR evidence in cells not annotated as T cells](results/16_tcr_umap_validation_2026-12-23/tcr_positive_not_annotated_t.png)

*Figure: Orange highlights cells with productive TCR evidence that the
corresponding method did not label as T cells. This includes unresolved and
proliferating labels; TCR evidence alone does not establish that a label is
incorrect.*

![UMAPs highlighting T-cell annotations without detectable productive TCR](results/16_tcr_umap_validation_2026-12-23/annotated_t_without_detectable_tcr.png)

*Figure: Blue highlights cells labeled as T cells without a detected
productive TCR. None of these highlighted cells had a matched TCR contig.
Lack of detection does not rule out T-cell identity; the available files
cannot directly assess gamma-delta TCR chains.*

Download the [TCR-positive non-T-label UMAPs](results/16_tcr_umap_validation_2026-12-23/tcr_positive_not_annotated_t.pdf),
[T-labeled cells without detected TCR UMAPs](results/16_tcr_umap_validation_2026-12-23/annotated_t_without_detectable_tcr.pdf),
and [highlight counts](results/16_tcr_umap_validation_2026-12-23/tcr_umap_highlight_counts.csv).
No UMAP, clustering, normalization, TCR analysis or annotation was rerun.

## Results by sample

| method | sample_id | annotated_t_cells | t_cell_tcr_recovery_percent | t_cell_TRA_TRB_pair_percent | matched_productive_tcr_positive_cells | tcr_positive_capture_percent |
| --- | --- | --- | --- | --- | --- | --- |
| PCA | 1916 | 1,424 | 74.2% | 63.1% | 1,161 | 91.0% |
| PCA | 1992 | 2,205 | 57.8% | 46.2% | 1,320 | 96.6% |
| PCA | 1993 | 594 | 80.0% | 66.5% | 562 | 84.5% |
| PCA | 1996 | 2,709 | 84.3% | 77.1% | 2,309 | 98.9% |
| PCA | 2010 | 1,598 | 81.7% | 71.4% | 1,377 | 94.8% |
| PCA | 2012 | 1,413 | 81.9% | 67.2% | 1,323 | 87.5% |
| PCA | 2141 | 1,606 | 76.4% | 63.8% | 1,471 | 83.4% |
| PCA | 2161 | 1,265 | 79.6% | 68.7% | 1,066 | 94.5% |
| Harmony | 1916 | 1,403 | 74.3% | 62.9% | 1,161 | 89.8% |
| Harmony | 1992 | 2,161 | 57.4% | 45.8% | 1,320 | 93.9% |
| Harmony | 1993 | 560 | 79.3% | 66.8% | 562 | 79.0% |
| Harmony | 1996 | 2,580 | 84.3% | 77.1% | 2,309 | 94.2% |
| Harmony | 2010 | 1,564 | 81.4% | 71.3% | 1,377 | 92.4% |
| Harmony | 2012 | 1,372 | 81.7% | 68.1% | 1,323 | 84.7% |
| Harmony | 2141 | 1,562 | 76.2% | 65.4% | 1,471 | 80.9% |
| Harmony | 2161 | 1,234 | 79.3% | 68.6% | 1,066 | 91.7% |
| SCT-CCA | 1916 | 1,201 | 70.3% | 58.5% | 1,161 | 72.7% |
| SCT-CCA | 1992 | 1,980 | 53.6% | 42.7% | 1,320 | 80.5% |
| SCT-CCA | 1993 | 523 | 78.0% | 61.4% | 562 | 72.6% |
| SCT-CCA | 1996 | 1,731 | 80.4% | 71.8% | 2,309 | 60.3% |
| SCT-CCA | 2010 | 1,339 | 80.3% | 70.2% | 1,377 | 78.1% |
| SCT-CCA | 2012 | 1,300 | 81.6% | 63.4% | 1,323 | 80.2% |
| SCT-CCA | 2141 | 1,598 | 77.0% | 61.1% | 1,471 | 83.6% |
| SCT-CCA | 2161 | 1,138 | 79.7% | 68.5% | 1,066 | 85.1% |

Detailed sample-level counts, including paired TRA/TRB evidence and denominators, are in [`t_cell_tcr_summary_by_sample.csv`](results/13_tcr_validation_2026-12-20/t_cell_tcr_summary_by_sample.csv).

## Results by cluster and cell type

The cluster table reports TCR-positive cells as a percentage of all cells in each existing cluster, along with T-cell recovery and paired TRA/TRB counts. The heatmap shows any productive-chain and paired TRA/TRB detection by method-specific cluster.

![Productive TCR detection by existing cluster](results/13_tcr_validation_2026-12-20/figures/tcr_detection_by_cluster.png)

Full cluster results are in [`tcr_detection_by_cluster.csv`](results/13_tcr_validation_2026-12-20/tcr_detection_by_cluster.csv).

Among all productive-TCR-positive cells, the most frequent non-T labels by method were:
- **PCA:** Unresolved (460; 4.3%); Epithelial cells (94; 0.9%); Macrophages (55; 0.5%); Plasma cells (50; 0.5%); Dendritic cells (38; 0.4%)
- **Harmony:** Unresolved (457; 4.3%); Proliferating cells (364; 3.4%); Epithelial cells (76; 0.7%); Macrophages (61; 0.6%); Plasma cells (50; 0.5%)
- **SCT-CCA:** NK cells (1,943; 18.3%); Proliferating cells (280; 2.6%); Dendritic cells (100; 0.9%); Epithelial cells (78; 0.7%); Macrophages (61; 0.6%)

The full overall and sample-wise distribution across every annotated cell type is in [`tcr_positive_distribution_by_cell_type.csv`](results/13_tcr_validation_2026-12-20/tcr_positive_distribution_by_cell_type.csv).

## Targeted RNA investigation of TCR-positive non-T labels

The following comparisons use the existing log-normalized RNA layer from the
Harmony object for all three methods, so expression values use the same
source. Groups are defined by each method's existing labels and clusters.
For each affected cluster, TCR-positive cells are compared with cells without
detected productive TCR from that same cluster; the T-cell reference comprises
all TCR-positive cells labeled T by that method, across its T-cell clusters.
In these particular comparison groups, all TCR-negative cells also lack a
matched contig. Dot size shows the percentage of cells with detected RNA;
color shows log1p of the mean normalized expression, on a common scale across
the four plots.

### Unresolved populations: PCA and Harmony

![PCA unresolved cluster marker expression](results/17_tcr_expression_investigation_2026-12-23_v2/pca_unresolved_marker_dotplot.png)

*Figure: PCA unresolved cluster 31, compared with same-cluster TCR-negative
cells and TCR-supported annotated T cells.* [PDF](results/17_tcr_expression_investigation_2026-12-23_v2/pca_unresolved_marker_dotplot.pdf)

![Harmony unresolved cluster marker expression](results/17_tcr_expression_investigation_2026-12-23_v2/harmony_unresolved_marker_dotplot.png)

*Figure: Harmony unresolved cluster 26, with the same comparison design.*
[PDF](results/17_tcr_expression_investigation_2026-12-23_v2/harmony_unresolved_marker_dotplot.pdf)

Both TCR-positive groups show T-cell markers together with **Rag1**, **Dntt**
and **Cd4/Cd8** RNA. In PCA cluster 31, 330/460 cells have detected
Cd3d or Cd3e together with Rag1 and Dntt; 368/460 have both Cd4 and at least
one Cd8 transcript. The corresponding counts in Harmony cluster 26 are
332/457 and 370/457. The TCR-negative cells in those clusters also show
immature-marker expression. These patterns support an **immature or
developing T-like state** as a plausible reason for the unresolved labels,
not a definitive developmental stage or tissue of origin. RNA detection is
not equivalent to protein phenotyping.

### Harmony proliferating populations

![Harmony proliferating cluster marker expression](results/17_tcr_expression_investigation_2026-12-23_v2/harmony_proliferating_marker_dotplot.png)

*Figure: Harmony proliferating clusters 16 and 28, each compared with its own
TCR-negative cells and the TCR-supported T-cell reference.*
[PDF](results/17_tcr_expression_investigation_2026-12-23_v2/harmony_proliferating_marker_dotplot.pdf)

Cluster 28 contains 346 TCR-positive cells; **98%** express Cd3e and **96%**
express Mki67. This supports a **proliferating T-like population**, where the
existing label describes cell state rather than lineage. The 43 TCR-negative
cells in the same cluster also show proliferation and a mixture of T and NK
markers. In contrast, cluster 16 has only 18 TCR-positive cells and weaker,
heterogeneous T-marker detection; its TCR-negative cells show much more
Csf1r. This small group could include diverse biology or technical
discrepancies, and cannot be resolved confidently from these data alone.

### SCT-CCA NK population

![SCT-CCA NK cluster marker expression](results/17_tcr_expression_investigation_2026-12-23_v2/sct_cca_nk_marker_dotplot.png)

*Figure: SCT-CCA NK-labeled cluster 11, compared within the cluster and with
TCR-supported annotated T cells.*
[PDF](results/17_tcr_expression_investigation_2026-12-23_v2/sct_cca_nk_marker_dotplot.pdf)

Among the 1,943 TCR-positive cells, **97%** express Cd3e and **99%** express
Nkg7, consistent with **cytotoxic T-like cells** sharing a cytotoxic program
with NK cells. By contrast, the 2,630 TCR-negative cells show much more Ncr1
(84%) and Klrb1c (89%) and less Cd3e (7%). Some TCR-positive cells also
express NK-associated markers: 229/1,943 have detected Cd3d or Cd3e together
with Ncr1 or Klrb1c. Shared markers and this overlap do not by themselves
establish an NKT-cell identity.

### Evidence and limitations

All TCR-positive cells in these groups have high-confidence contigs, as
expected from the filtered input; this does not establish a false-positive
rate. Paired productive TRA/TRB evidence is present in 213/460 PCA cluster 31,
208/457 Harmony cluster 26, 9/18 Harmony cluster 16, 248/346 Harmony cluster
28, and 1,753/1,943 SCT-CCA cluster 11 TCR-positive cells. Lack of a detected
pair does not prove a chain is biologically absent.

These are descriptive pooled comparisons, not differential-expression tests.
The unresolved populations are concentrated in samples 2012 and 2141, and
group sizes and sample composition differ; the PCA and Harmony populations
also overlap substantially and are not independent observations. Single-cell
RNA dropout, ambient RNA, barcode errors and residual doublets may contribute
to individual discrepancies. For example, Lyz2 is widely detected even in
the T-cell references here and should not be used alone to assign a myeloid
identity. TCR evidence and RNA markers support hypotheses, not a definitive
cause for every label. No annotation was changed.

Download the [marker panel](results/17_tcr_expression_investigation_2026-12-23_v2/marker_panel.csv),
[expression summaries](results/17_tcr_expression_investigation_2026-12-23_v2/marker_expression_by_group.csv),
[group TCR evidence](results/17_tcr_expression_investigation_2026-12-23_v2/comparison_group_tcr_evidence.csv),
[sample counts](results/17_tcr_expression_investigation_2026-12-23_v2/comparison_group_sample_counts.csv),
and [within-cell marker detection](results/17_tcr_expression_investigation_2026-12-23_v2/within_cell_marker_detection.csv).
No normalization, clustering, differential expression or TCR analysis was rerun.

## Interpretation and limitations

No TRG or TRD contigs were present in the eight filtered files. These data therefore cannot directly validate gamma-delta T cells; TCR recovery here is based on alpha/beta evidence and may undercount gamma-delta cells.

TCR-negative cells remain in the matched metadata and in all denominators where appropriate; absence of a detected productive chain is not treated as evidence that a cell is not a T cell. The recovery/capture and targeted RNA comparisons are descriptive: no clonotype analysis, reference mapping, new annotation, clustering, differential-expression testing, or annotation changes were performed.

The full matched per-cell table is [`tcr_matched_annotation_metadata.csv.gz`](results/13_tcr_validation_2026-12-20/tcr_matched_annotation_metadata.csv.gz). It retains all 122,076 cells, original barcodes, existing method labels/clusters/confidence, contig-match status, and per-cell productive-chain flags.
