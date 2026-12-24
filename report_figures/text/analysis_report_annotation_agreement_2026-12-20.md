# Cross-method cell-type annotation agreement

**Date:** 20 December 2026

**Methods:** PCA, Harmony, and SCT-CCA, each at resolution 0.6.

## Input and validation

Existing annotated Seurat objects and their original cluster-to-cell-type mappings were used. The PCA report object, Harmony object, and annotated SCT-CCA object were loaded sequentially; only cell ID, sample ID, cluster, cell-type label, and confidence were retained. No clustering, integration, normalization, marker identification, reference mapping, or new annotation was performed, and no Seurat object was saved.

All methods contained the same 122,076 unique cell IDs and eight sample IDs. Metadata was aligned by unique cell ID, not row order; sample IDs matched for every cell. Confidence levels were retained from the existing per-cell metadata or, where absent in the Harmony object, assigned from its existing cluster-level confidence mapping.

The combined table is [`combined_annotations_per_cell.csv.gz`](results/12_annotation_agreement_2026-12-20/combined_annotations_per_cell.csv.gz). It includes all three cluster IDs, labels, confidence values, and agreement categories.

## Three-method agreement

Literal label agreement treats `Unresolved` and `Proliferating cells` as their own labels. Biological-identity agreement is reported separately and excludes a cell if any method calls it `Unresolved` or `Proliferating cells`.

| scope | agreement | cells | denominator | percent |
| --- | --- | --- | --- | --- |
| All labels | All three agree | 100,914 | 122,076 | 82.66 |
| All labels | Exactly two agree | 20,339 | 122,076 | 16.66 |
| All labels | All three disagree | 823 | 122,076 | 0.67 |
| Biological identities only | All three agree | 99,034 | 114,065 | 86.82 |
| Biological identities only | Exactly two agree | 14,666 | 114,065 | 12.86 |
| Biological identities only | All three disagree | 365 | 114,065 | 0.32 |

![Cell-label agreement by method combination](results/12_annotation_agreement_2026-12-20/figures/agreement_by_method_combination.png)

*Figure: Cell-label agreement across the three methods. Each two-method category
includes only cells for which the third method has a different label. The upper
panel includes all labels; the lower panel excludes cells labeled unresolved or
proliferating by any method. Percentages use the cell count in each panel.*

All 122,076 cells passed the existing QC and doublet-filtering steps. The lower
panel is a stricter comparison, not another QC filter: it excludes 8,011 cells
that at least one method labeled `Unresolved` or `Proliferating cells`. For
example, a cell labeled T cell by PCA, unresolved by Harmony, and T cell by
SCT-CCA appears in the upper panel but not the lower panel. These cells remain
in the full dataset and in the upper panel.

The [figure PDF](results/12_annotation_agreement_2026-12-20/figures/agreement_by_method_combination.pdf)
and [method-combination counts](results/12_annotation_agreement_2026-12-20/agreement_by_method_combination.csv)
are also available. This figure uses the existing per-cell metadata.

Sample-specific counts and percentages, including the identity-only denominator, are in [`sample_wise_agreement.csv`](results/12_annotation_agreement_2026-12-20/sample_wise_agreement.csv).

## Pairwise agreement

| method_a | method_b | scope | cells | cohen_kappa |
| --- | --- | --- | --- | --- |
| PCA | Harmony | All labels | 122,076 | 0.934 |
| PCA | Harmony | Biological identities only | 117,020 | 0.945 |
| PCA | SCT-CCA | All labels | 122,076 | 0.819 |
| PCA | SCT-CCA | Biological identities only | 114,767 | 0.861 |
| Harmony | SCT-CCA | All labels | 122,076 | 0.833 |
| Harmony | SCT-CCA | Biological identities only | 114,389 | 0.875 |

Confusion-matrix counts and row-normalized percentages are in [`pairwise_confusion_matrices.csv`](results/12_annotation_agreement_2026-12-20/pairwise_confusion_matrices.csv).

![PCA versus Harmony confusion matrix](results/12_annotation_agreement_2026-12-20/figures/confusion_pca_vs_harmony.png)
![PCA versus SCT-CCA confusion matrix](results/12_annotation_agreement_2026-12-20/figures/confusion_pca_vs_sct_cca.png)
![Harmony versus SCT-CCA confusion matrix](results/12_annotation_agreement_2026-12-20/figures/confusion_harmony_vs_sct_cca.png)

## Cell-type overlap

Pairwise Jaccards use each method's cell set for a label. The three-way intersection and union, and counts/percentages receiving the label from exactly one, two, or three methods (percent denominator = three-way union), are in [`cell_type_overlap_metrics.csv`](results/12_annotation_agreement_2026-12-20/cell_type_overlap_metrics.csv).

![Cell-type Jaccard similarity](results/12_annotation_agreement_2026-12-20/figures/cell_type_jaccard_heatmap.png)
![Agreement by cell type](results/12_annotation_agreement_2026-12-20/figures/agreement_by_cell_type.png)

### T cells and macrophages

| major_cell_type | cells_called_by_at_least_one_method | unanimously_called_by_all_three | discordant_cells_with_at_least_one_call | percent_unanimous_of_union |
| --- | --- | --- | --- | --- |
| T cells | 13,526 | 10,068 | 3,458 | 74.4% |
| Macrophages | 31,847 | 21,359 | 10,488 | 67.1% |

- **T cells discordant calls:** PCA: T cells / Harmony: T cells / SCT-CCA: NK cells (n=2,094); PCA: Unresolved / Harmony: Unresolved / SCT-CCA: T cells (n=495); PCA: T cells / Harmony: Proliferating cells / SCT-CCA: Proliferating cells (n=322); PCA: T cells / Harmony: T cells / SCT-CCA: Dendritic cells (n=105); PCA: T cells / Harmony: Proliferating cells / SCT-CCA: T cells (n=65)
- **Macrophages discordant calls:** PCA: Neutrophils / Harmony: Neutrophils / SCT-CCA: Macrophages (n=2,902); PCA: Epithelial cells / Harmony: Macrophages / SCT-CCA: Macrophages (n=1,007); PCA: Macrophages / Harmony: Epithelial cells / SCT-CCA: Epithelial cells (n=978); PCA: Epithelial cells / Harmony: Macrophages / SCT-CCA: Epithelial cells (n=966); PCA: Proliferating cells / Harmony: Proliferating cells / SCT-CCA: Macrophages (n=869)
- **T cells alternatives in discordant cells:** B cells, Dendritic cells, Endothelial cells, Epithelial cells, Erythroid cells, Fibroblasts, Macrophages, Monocytes, Neutrophils, NK cells, Plasma cells, Proliferating cells, Unresolved. Counts by method are in `t_cell_macrophage_alternative_labels.csv`.
- **Macrophages alternatives in discordant cells:** B cells, Dendritic cells, Endothelial cells, Epithelial cells, Erythroid cells, Fibroblasts, Monocytes, Neutrophils, NK cells, Plasma cells, Platelets/megakaryocytes, Proliferating cells, T cells, Unresolved. Counts by method are in `t_cell_macrophage_alternative_labels.csv`.

The complete method-specific discordant label patterns are in [`t_cell_macrophage_discordant_patterns.csv`](results/12_annotation_agreement_2026-12-20/t_cell_macrophage_discordant_patterns.csv).

### Unresolved and lineage-unspecified proliferating labels

These categories are kept separate from biological identities; their per-method prevalence and overlap are in [`special_label_summary.csv`](results/12_annotation_agreement_2026-12-20/special_label_summary.csv).

## Sample-wise agreement

![Agreement by sample](results/12_annotation_agreement_2026-12-20/figures/agreement_by_sample.png)

## Additional outputs

- [`overall_agreement.csv`](results/12_annotation_agreement_2026-12-20/overall_agreement.csv)
- [`pairwise_cohen_kappa.csv`](results/12_annotation_agreement_2026-12-20/pairwise_cohen_kappa.csv)
- [`confidence_by_method.csv`](results/12_annotation_agreement_2026-12-20/confidence_by_method.csv)
- [`t_cell_macrophage_summary.csv`](results/12_annotation_agreement_2026-12-20/t_cell_macrophage_summary.csv)
- [`t_cell_macrophage_alternative_labels.csv`](results/12_annotation_agreement_2026-12-20/t_cell_macrophage_alternative_labels.csv)

All figures and tables are newly written under `results/12_annotation_agreement_2026-12-20/`; existing analysis results remain unchanged.
