# Investigation of TCR-positive non-T labels: Harmony

**Date:** 23 December 2026

**Scope:** Existing Harmony resolution-0.6 labels and normalized RNA expression.

## Comparison

This investigation covers all **1,125** cells with productive TCR evidence
that Harmony did not label as T cells, across **24 existing clusters**.
The reference is the 9,464 TCR-positive cells annotated as T cells. For each
affected non-T cluster, the figure also shows cells from that same cluster
without a detected productive TCR. Those comparison cells all lack a matched
TCR contig in the available filtered files.

![Harmony grouped marker expression for TCR-positive non-T cells](results/18_harmony_missed_t_cells_2026-12-23/harmony_missed_t_grouped_dotplot.png)

*Figure: Expanded marker expression in the Harmony T-cell reference and in
TCR-positive and TCR-negative cells from every affected cluster. Unresolved
and proliferating clusters are shown first. Dot size is the percentage of
cells with detected RNA; color is log1p of the mean normalized RNA expression.
Group sizes are shown in the row labels.* [Download the PDF for zooming](results/18_harmony_missed_t_cells_2026-12-23/harmony_missed_t_grouped_dotplot.pdf).

## Interpretation

- **Unresolved cluster 26:** Of 457 TCR-positive cells, 449 have detected
  Cd3d or Cd3e, and 332 have Cd3d or Cd3e together with Rag1 and Dntt in the
  same cell. The 59 TCR-negative cells also show T and immature markers.
  This supports an **immature or developing T-like population** as a
  plausible explanation for the unresolved label, without proving a specific
  developmental stage or tissue of origin.
- **Proliferating cluster 28:** Among 346 TCR-positive cells, 98% express Cd3e
  and 96% express Mki67. The 43 TCR-negative comparison cells also show
  proliferation and some T-cell markers. This is consistent with a
  **proliferating T-like population**: proliferation describes a state, not
  a separate lineage.
- **Proliferating cluster 16:** Only 18 cells have productive TCR evidence;
  11 have detected Cd3d or Cd3e, and the same-cluster TCR-negative group
  shows more myeloid-associated Csf1r and Adgre1. The small, heterogeneous
  TCR-positive group cannot be confidently assigned a single explanation.
- **Other clusters:** The remaining 304 cells span 21 clusters. Some show
  mixed T and alternative-lineage signals. For example, 48/50 TCR-positive
  cells in plasma-labeled cluster 30 have Cd3d or Cd3e together with at least
  one of Cd79a, Mzb1, Jchain or Sdc1; 29/33 in macrophage-labeled cluster 0
  have Cd3d or Cd3e together with at least one of Csf1r, Adgre1 or C1qa.
  In NK-labeled cluster 18, 12/17 have Cd3d or Cd3e together with Ncr1 or
  Klrb1c. These patterns could reflect overlapping cell programs, residual
  doublets, ambient RNA or TCR/barcode association artifacts; they do not
  establish which explanation applies to an individual cell or prove NKT
  identity.

## TCR evidence and limitations

All 1,125 cells have high-confidence contigs in the already-filtered input;
**648/1,125** also have productive TRA and TRB contigs. For clusters 26, 28
and 16, paired counts are **208/457**, **248/346** and **9/18**, respectively.
Paired and high-confidence contigs strengthen the TCR evidence, but do not
prove that the RNA profile and TCR derive from one correctly identified
singlet. A missing pair does not prove that the other chain is biologically
absent.

These are descriptive pooled comparisons, not differential-expression
tests. Groups differ in size and sample composition: for example, 338/457
TCR-positive cells in cluster 26 come from samples 2012 and 2141. Some
alternative-lineage transcripts are detected broadly: Sftpc is detected in
about 90% of the T-cell reference, so detection of that marker alone is not
reliable evidence of epithelial identity in this dataset. Low-level RNA
detection and marker co-detection can reflect technical background as well as
biology. The figure cannot by itself determine the cause of each discrepancy;
TCR non-detection does not rule out T-cell identity.

## Data and methods

The figure uses the existing joined, log-normalized Harmony RNA layer and
the existing per-cell TCR metadata. The T-cell reference is pooled across
annotated T clusters, not matched within each non-T cluster. All cells in each
group are included; no minimum group-size threshold was imposed.

- [Marker panel](results/18_harmony_missed_t_cells_2026-12-23/marker_panel.csv)
- [Marker expression by comparison group](results/18_harmony_missed_t_cells_2026-12-23/marker_expression_by_group.csv)
- [Group sizes and TCR evidence](results/18_harmony_missed_t_cells_2026-12-23/comparison_group_tcr_evidence.csv)
- [Sample composition of comparison groups](results/18_harmony_missed_t_cells_2026-12-23/comparison_group_sample_counts.csv)
- [Within-cell marker detection](results/18_harmony_missed_t_cells_2026-12-23/within_cell_marker_detection.csv)

No previous summary analysis, clustering, differential expression,
normalization or UMAP was rerun, and no existing annotation was changed.
