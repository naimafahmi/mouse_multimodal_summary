Harmony resolution-0.6: reference-supported representative markers.
Reference: the complete local CellMarker3 mouse Parquet file, across tissues, disease states and marker sources.
Reference matching uses cell names, without regard to case. All categories containing precursor or progenitor are excluded.
T cells: names containing "T cell" or "T lymphocyte", excluding natural killer T and NK T.
B cells: names containing "B cell" or "B lymphocyte", excluding T-cell names.
NK cells: "natural killer cell" or "NK cell"; plasma cells: "plasma cell", "plasmablast" or "plasmacyte".
Macrophages: macrophage or Kupffer cell; monocytes: monocyte excluding macrophage, dendritic or granulocyte names.
Dendritic cells: dendritic cell excluding follicular dendritic; neutrophils: neutrophil.
Epithelial cells: epithelial or pneumocyte; endothelial cells: endothelial; fibroblasts: fibroblast.
Erythroid cells: erythroid, erythrocyte or erythroblast, excluding megakaryocyte; platelets/megakaryocytes: platelet or megakaryocyte, excluding erythroid.
Support matches the exact gene symbol, using the reference marker field only when its symbol is missing.
Candidates must be significant (Bonferroni-adjusted p < 0.05) positive existing cluster-versus-rest DE markers in at least one cluster assigned to the biological type.
Fold change: median log2 fold change across significant supporting clusters.
Prevalence: percent of the existing type with nonzero normalized RNA expression.
Specificity: type prevalence minus the highest prevalence in any other existing annotation group.
Consistency: fraction of clusters assigned to the type with significant positive DE support; missing support does not mean absent expression.
Within each type the score is the unweighted mean of the four within-type percentile ranks, with average ranks for ties.
Ties in score are broken by specificity, prevalence, fold change, then gene name.
Unresolved and proliferating cells remain plotted as rows; no lineage marker lists are assigned to either group.
Reference support from other tissues or disease states is not proof of specificity in these lung cells.
The original canonical list was not used for selection. No DE testing, normalization, clustering, integration, UMAP or label changes were performed.
