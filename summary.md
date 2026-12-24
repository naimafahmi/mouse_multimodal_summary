# Guide to the mouse lung tumor single-cell dataset: Batch01

This document describes what was measured, what the files contain, and how to
interpret the initial Cell Ranger results. It is an introduction to the data,
not a completed biological analysis.

## Study overview

- Project: CICPT-5803, Jiang/Yun, mouse lung tumor single-cell sequencing.
- Study description in the submission form: KL and KLN mouse lung tumors, four
  samples per group, collected four months after Cre induction. The available
  manifest does not assign individual sample IDs to KL or KLN; obtain that
  mapping before group comparisons.
- Eight fresh, dissociated tumor samples: 1916, 1992, 1993, 1996, 2012, 2010,
  2161 and 2141.
- Assay: 10x Genomics single-cell 5' v3 gene expression (GEX) and T-cell
  receptor V(D)J profiling. This is RNA + TCR data, not RNA + ATAC.
- Target: 20,000 cells and 50,000 sequencing reads per cell per sample.
- The manifest lists NovaSeq-S4-200, and the processing notes specify
  bcl-convert 4.2.4 and Cell Ranger 10.0.0.

The individual sample-to-group assignments and the definitions of the KL and
KLN models are not given in the available manifest. Do not infer either from
the sample IDs.

## How the assay works

1. A mouse lung tumor is dissociated into a suspension of individual cells.
2. The 10x platform partitions cells into droplets with barcoded beads.
   Molecules captured from a cell receive a **cell barcode**, allowing reads to
   be associated with that cell. Some droplets can contain multiple cells
   (**doublets**), or ambient RNA rather than an intact cell.
3. The 5' gene expression library measures transcripts across genes. A
   **unique molecular identifier (UMI)** labels a captured RNA molecule, so
   reads from the same molecule can be counted once rather than counting every
   sequencing copy.
4. A separate TCR library enriches and sequences T-cell receptor transcripts.
   These sequences can reveal which T cells carry the same receptor, helping
   characterize clonal populations.
5. Sequencing produces FASTQ files. Cell Ranger processes the GEX and TCR
   libraries together, producing a gene-by-cell count matrix and TCR
   annotations. The shared cell barcodes allow the two modalities to be linked
   within a sample.

The modalities answer different questions: **GEX** describes which genes are
expressed in a cell, while **TCR** describes the receptor sequence recovered
from a T cell. A cell can have a GEX profile without a usable TCR sequence:
many cells are not T cells, and TCR recovery is not perfect. Absence of a TCR
call alone does not prove that a cell is not a T cell.

## Terminology

| Term | Meaning |
|---|---|
| Cell barcode | Sequence identifying a droplet/cell within a library. Barcodes can recur across samples; include the sample ID when merging datasets. |
| UMI | Sequence tag used to distinguish captured molecules from repeated sequencing of the same molecule. UMI counts are estimates, not absolute transcript quantities. |
| Gene expression matrix | Rows are genes/features, columns are cell barcodes, and entries are UMI counts. It is normally sparse because most genes are not detected in every cell. |
| FASTQ | Sequencing reads and their base-quality scores, before alignment and counting. R1 and R2 are paired reads; lane identifiers distinguish sequencing lanes. |
| Reference | Genome/transcript or V(D)J sequence collection used for alignment and annotation. The exact reference and version affect results. |
| TCR / V(D)J | T-cell receptor / variable, diversity and joining gene segments that are recombined to form receptor sequences. |
| TRA and TRB | TCR alpha and beta chains. Recovering a productive alpha-beta pair can provide a more informative receptor description than one chain alone. |
| Contig | A receptor sequence assembled from sequencing reads associated with a barcode. |
| Productive | Cell Ranger's annotation that an assembled receptor chain meets its criteria for a potentially functional rearrangement; it does not demonstrate receptor function experimentally. |
| V-J spanning pair | An alpha-beta receptor pair with the required V-to-J spanning sequence, as defined by Cell Ranger. |
| Clonotype | A group of cells with matching receptor sequence characteristics under the pipeline's definition. An expanded clonotype has multiple cells with the same assigned receptor. |
| CDR3 | A highly variable part of the receptor sequence commonly used, together with chain information, to describe and compare TCRs. |
| QC | Quality control: checks on libraries, sequencing and cell calls. A warning identifies something to investigate; it does not by itself prove a sample is unusable. |

## Data location and processing

The source is
`/share/lab_teng/data/sequencing/CICPT-5803-Yun-10x-2026/Batch01`.
It is being copied into `Batch01/` alongside this summary; copy completeness
must be verified separately.

The batch contains a spreadsheet manifest, processing notes, one
`<sample>-Multi.csv` Cell Ranger configuration per sample, eight
`<sample>-Count/` run directories and a sequencing run directory named
`261030_A01882_0656_AH3FMYDSXG-fastq01/`. The latter contains RNA and TCR
FASTQs and demultiplexing reports. Files under `SC_MULTI_CS/` and other run
metadata are pipeline intermediates; most downstream work starts in `outs/`.

### Key output files

The following paths are relative to `<sample>-Count/outs/`; replace `<sample>`
with a sample ID, for example `1916`.

| Path | Contents and use |
|---|---|
| `qc_report.html` | Interactive library-level Cell Ranger QC report. |
| `qc_sample_metrics.csv`, `qc_library_metrics.csv` | Machine-readable sample- and library-level QC measurements. |
| `config.csv` | Copy of the configuration used for the run, including library and reference paths. |
| `filtered_feature_bc_matrix.h5` or `filtered_feature_bc_matrix/` | Filtered gene-by-barcode UMI counts, a standard starting point for GEX analysis. The directory contains `matrix.mtx.gz`, `features.tsv.gz` and `barcodes.tsv.gz`. |
| `raw_feature_bc_matrix.h5` or `raw_feature_bc_matrix/` | Counts for a broader set of barcodes, including background; useful for alternative cell calling or ambient RNA methods. |
| `per_sample_outs/<sample>-Count/web_summary.html` | Sample-level interactive report. |
| `per_sample_outs/<sample>-Count/sample_filtered_feature_bc_matrix.h5` | Per-sample filtered count matrix, also supplied as a Matrix Market directory. |
| `per_sample_outs/<sample>-Count/vdj_t/filtered_contig_annotations.csv` | Filtered per-cell TCR contig annotations, including barcodes and receptor calls; a common starting point for linking TCR to GEX. |
| `per_sample_outs/<sample>-Count/vdj_t/clonotypes.csv` | Cell Ranger's clonotype assignments and frequencies for the sample. |
| `per_sample_outs/<sample>-Count/vdj_t/airr_rearrangement.tsv` | TCR rearrangement annotations in AIRR format, useful with compatible immune-repertoire tools. |
| `per_sample_outs/<sample>-Count/vdj_t/filtered_contig.fasta` | Sequences of filtered receptor contigs. |
| `per_sample_outs/<sample>-Count/sample_alignments.bam` and `.bai` | Aligned reads and their index, for read-level inspection. |
| `vdj_t/all_contig_annotations.csv` | Annotations for the broader set of assembled V(D)J contigs, not just the filtered per-sample calls. |
| `per_sample_outs/<sample>-Count/sample_cloupe.cloupe`, `per_sample_outs/<sample>-Count/vdj_t/vloupe.vloupe` | Files for 10x Loupe Browser and Loupe V(D)J Browser, respectively. |

These are representative output paths inspected in the 1916 run; check the
other sample directories and copy completion before using them. The original
FASTQs are needed if the data must be reprocessed from reads; the filtered
matrices and TCR tables are sufficient starting points for many downstream
analyses.

All eight multi configuration files specify mouse references:

- GEX: `refdata-gex-GRCm39-2024-A`.
- V(D)J: `refdata-cellranger-vdj-GRCm38-alts-ensembl-7.0.0`.

The manifest instead lists human GRCh38 references, and the December 1 email
asks the core to confirm whether that is a typo. The configuration files
indicate mouse references were specified for the runs, but the discrepancy
still needs confirmation with the core. The GEX and V(D)J references use
different mouse genome builds.

The manifest also lists project ID CICPT-5136, whereas the email subject and
batch directory identify CICPT-5803. Confirm the correct identifier with the
core.

## Cell Ranger results: gene expression

The following values come from each sample's `outs/qc_sample_metrics.csv`
and `outs/qc_library_metrics.csv`. Percentages are rounded to one decimal
place. The target was 20,000 cells and 50,000 reads per cell; the actual
values differ by sample.

| Sample | GEX cells | Confidently mapped reads in cells | Median UMIs/cell | Median genes/cell | Total genes detected | Mean GEX reads/cell |
|---|---:|---:|---:|---:|---:|---:|
| 1916 | 26,315 | 76.7% | 4,202 | 1,758 | 27,703 | 41,468 |
| 1992 | 23,305 | 71.7% | 3,682 | 1,781 | 27,061 | 29,609 |
| 1993 | 18,211 | 84.2% | 6,357 | 2,436 | 27,246 | 46,991 |
| 1996 | 15,765 | 87.6% | 5,837 | 2,309 | 27,469 | 48,210 |
| 2012 | 16,926 | 86.4% | 5,080 | 2,103 | 26,728 | 51,651 |
| 2010 | 16,941 | 86.9% | 5,133 | 2,089 | 26,866 | 45,813 |
| 2161 | 21,288 | 84.5% | 4,671 | 2,053 | 27,339 | 41,179 |
| 2141 | 21,321 | 86.7% | 5,291 | 2,230 | 27,792 | 59,819 |

- **GEX cells** are barcodes called as cells by Cell Ranger, not necessarily
  cells retained after downstream filtering.
- **Confidently mapped reads in cells** is Cell Ranger's mapping/cell
  association metric. Examine it alongside the full mapping and sequencing
  metrics in the QC report rather than treating it as a standalone quality score.
- **Median UMIs and genes per cell** describe typical detected molecular and
  gene complexity. They depend on cell type, sequencing depth and sample
  quality, so lower values are not automatically evidence of a bad sample.
- **Total genes detected** is the number detected across the sample, not the
  number detected in an individual cell.
- **Mean reads per cell** is a library-level average, not the number of unique
  molecules or a guarantee of equal depth for every cell.

For example, sample 1992 has fewer mean GEX reads per cell than the target,
while 1993 has the highest median genes per cell in this table. Neither fact
alone establishes whether a sample should be excluded.

## Cell Ranger results: TCR / V(D)J

| Sample | V(D)J cells | Cells with productive V-J pair | Productive pair / V(D)J cells | V(D)J reads in cells | Median TRA UMIs/cell | Median TRB UMIs/cell | Mean V(D)J reads/cell | Paired clonotype diversity |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1916 | 1,394 | 1,146 | 82.2% | 20.5% | 5 | 13 | 121,417 | 487.3 |
| 1992 | 1,692 | 1,293 | 76.4% | 31.1% | 4 | 12 | 80,901 | 394.4 |
| 1993 | 639 | 489 | 76.5% | 10.7% | 5 | 14 | 223,186 | 479.8 |
| 1996 | 2,749 | 2,487 | 90.5% | 50.2% | 8 | 18 | 69,140 | 32.4 |
| 2012 | 1,473 | 1,133 | 76.9% | 20.5% | 5 | 18 | 113,499 | 1,057.9 |
| 2010 | 1,582 | 1,344 | 85.0% | 22.5% | 6 | 18 | 86,381 | 658.6 |
| 2161 | 1,269 | 1,064 | 83.8% | 17.4% | 5 | 17 | 120,129 | 983.7 |
| 2141 | 1,781 | 1,358 | 76.2% | 31.9% | 5 | 17 | 145,284 | 1,136.5 |

- **V(D)J cells** are barcodes called as cells in the TCR analysis. They have
  a different definition from GEX cells, so the two counts are not
  interchangeable.
- **Productive pair** is the reported count or percentage of V(D)J cells with
  a productive V-J spanning TRA/TRB pair; it is not the percentage of all GEX
  cells.
- **V(D)J reads in cells** is the fraction of TCR-library reads associated with
  V(D)J cell barcodes, not the fraction of all cells that are T cells.
- **TRA/TRB UMIs** summarize molecular support for the respective receptor
  chains. **Paired clonotype diversity** is a Cell Ranger repertoire diversity
  metric; it is not simply the number of clonotypes. Interpret it with the
  clonotype frequency distribution and comparable sampling.

For example, 1993 has 639 V(D)J cells and 10.7% of V(D)J reads in cells,
despite a high mean V(D)J read count per called cell. High sequencing depth
alone therefore does not guarantee many TCR cell calls. The core reported six
V(D)J QC errors and two warnings across the eight samples. Low T-cell
abundance or low TCR expression can contribute, but the cause and implications
for each sample require examination of its report.

These are upstream Cell Ranger metrics, not final cell counts after downstream
filtering. For complete metrics and sample-specific warnings, consult the
individual QC reports.

## Suggested starting workflow

1. Verify the copy is complete, review each `qc_report.html` and
   `web_summary.html`, and resolve the metadata questions below.
2. Load each filtered GEX matrix into an analysis framework such as Seurat or
   Scanpy. Retain the original UMI counts and record sample IDs.
3. Inspect per-cell QC, including genes, UMIs, mitochondrial fraction and
   potential doublets; choose thresholds in context rather than assuming a
   single universal cutoff. Consider ambient RNA and tissue dissociation effects.
4. Normalize and explore the data, identify cell populations using appropriate
   mouse markers, and assess sample and batch effects. Cell clusters need
   biological validation.
5. Match filtered TCR contigs to GEX cells using both sample ID and the
   compatible barcode. Check how many barcodes match; not every GEX cell will
   have a TCR call. Clonotype labels are sample-local, so compare receptor
   sequences and chain definitions rather than assuming identical labels across
   samples identify the same clone.
6. Once sample-to-group assignments are confirmed, compare KL and KLN using
   the biological samples as replicates. Cells from the same mouse are not
   independent biological replicates; sample-aware or pseudobulk analyses can
   help avoid treating them as such.

Further reading: [10x V(D)J troubleshooting](https://kb.10xgenomics.com/s/article/4863509310093-Web-summary-metrics-for-V-D-J-Troubleshooting).

## Outstanding questions

1. Confirm the KL/KLN model definitions, sample-to-group assignments, and the
   relationship between the reported six-mouse collection and the eight samples.
2. Confirm the actual reference versions and correct project ID with the core.
3. Review each V(D)J QC report and determine whether any warnings affect the
   intended analysis.
