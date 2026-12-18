# sra2dge

**sra2dge** is an R Shiny application for differential gene expression (DGE)
analysis with **DESeq2**. It starts from a gene-level **count matrix** — either
downloaded from a GEO series (the default example is
[GSE231693](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231693), an
SRA RNA-seq study) or uploaded locally — aligns it with its sample metadata,
runs every pairwise group comparison, and produces volcano/MA plots plus
downloadable result tables.

> Scope note: the app does **not** download raw FASTQ files or align reads.
> Upstream quantification (e.g. the HTSeqGenie/GRCh38 alignment recorded in
> the GEO metadata for GSE231693) has already been done; `sra2dge` takes the
> resulting count matrix from there to DEGs. Older placeholder text mentioning
> FastQC/Salmon/Snakemake has been removed — none of those tools are used
> by the current code.

## Table of Contents

- [Workflow at a glance](#workflow-at-a-glance)
- [Example results (`figures/`)](#example-results-figures)
  - [IPF vs Normal](#ipf-vs-normal)
  - [SSc-ILD vs Normal](#ssc-ild-vs-normal)
  - [IPF vs SSc-ILD](#ipf-vs-ssc-ild)
  - [Raw app export at default thresholds (IPF vs Normal)](#raw-app-export-at-default-thresholds-ipf-vs-normal)
  - [Reading the figures](#reading-the-figures)
- [Example dataset: GSE231693](#example-dataset-gse231693)
- [How it works](#how-it-works)
  - [Defaults worth knowing](#defaults-worth-knowing)
- [Technologies](#technologies)
- [Setup](#setup)
  - [Prerequisites](#prerequisites)
  - [Installation](#installation)
  - [Option 1: Direct launch](#option-1-direct-launch)
  - [Option 2: From inside RStudio](#option-2-from-inside-rstudio)
  - [Run the application](#run-the-application)
- [Project structure](#project-structure)
- [Outputs](#outputs)
- [Status](#status)
- [Credits](#credits)

## Workflow at a glance

The app is a guided four-tab pipeline (`ui.R` / `server.R` / `global.R`):

1. **Setup & Data Import** — pick an output folder (auto-creates `data/`,
   `figures/`, `results/` inside it), then supply counts and metadata.
   Each can independently come from a GEO accession or a local
   `.csv/.tsv/.txt` upload, so the two sources can be mixed.
2. **Data Overview** — dataset KPIs (dimensions, total/mean read depth,
   sparsity), sample-alignment checks that must pass before analysis, and a
   counts preview.
3. **DESeq2 Analysis** — choose any metadata column as the grouping
   variable, choose the reference (control) level, set the low-count filter,
   and run.
4. **Results & Visuals** — pick a contrast, adjust the adjusted-p-value and
   fold-change cutoffs, inspect the volcano/MA plots and results table, then
   save figures/results to disk or download the significant DEGs.

## Example results (`figures/`)

All figures below were generated from **GSE231693** (60 lung samples:
20 idiopathic pulmonary fibrosis, 20 systemic sclerosis, 20 normal;
see [Example dataset](#example-dataset-gse231693)). Each volcano annotates
**35,632 variables** — the number of genes retained after the low-count
filter during the DESeq2 run.

| # | File | Contrast (title in plot) | Type | Cutoffs shown |
|---|------|--------------------------|------|---------------|
| 1 | `figures/IPF_vs_Normal_Volcano.png` | IPF vs Normal | Volcano (`EnhancedVolcano`) | \|log₂FC\| ≥ 2, adj. p ≲ 0.001 |
| 2 | `figures/IPF_vs_Normal_MA.png` | IPF vs Normal | MA (`DESeq2::plotMA`) | DESeq2 default highlighting |
| 3 | `figures/SSc_vs_Normal_Volcano.png` | SSc-ILD vs Normal | Volcano | \|log₂FC\| ≥ 2, adj. p ≲ 0.001 |
| 4 | `figures/SSc_vs_Normal_MA.png` | SSc-ILD vs Normal | MA | DESeq2 default highlighting |
| 5 | `figures/IPF_vs_SSc_Volcano.png` | IPF vs SSc-ILD | Volcano | \|log₂FC\| ≥ 2, adj. p ≲ 0.001 |
| 6 | `figures/IPF_vs_SSc_MA.png` | IPF vs SSc-ILD | MA | DESeq2 default highlighting |
| 7 | `figures/IPF_vs_Normal_Volcano_raw-default-thresholds.png` | disease state: idiopathic pulmonary fibrosis vs … (clipped) | Volcano, raw app export | \|log₂FC\| ≥ 1, adj. p < 0.05 (app defaults) |

The six curated figures (#1–#6) use stricter cutoffs than the app defaults:
the dashed lines sit at |log₂FC| ≈ 2 and −log₁₀(adj. p) ≈ 3. Figure #7 is kept
for provenance — it is the unedited export produced by the app's
"Save Figures & Results" button at the default thresholds (renamed from its
auto-generated filename, whose `:` characters are invalid on Windows and whose
long title overflowed the plot canvas; see [Outputs](#outputs)).

### IPF vs Normal

<table>
<tr>
<td width="50%"><img src="figures/IPF_vs_Normal_Volcano.png" alt="Volcano plot of IPF vs Normal: many genes pass both the fold-change and adjusted p-value cutoffs in both directions"></td>
<td width="50%"><img src="figures/IPF_vs_Normal_MA.png" alt="MA plot of IPF vs Normal: log fold change versus mean of normalized counts"></td>
</tr>
<tr>
<td align="center"><b>Volcano</b> — IPF vs Normal</td>
<td align="center"><b>MA</b> — IPF vs Normal</td>
</tr>
</table>

### SSc-ILD vs Normal

SSc-ILD = systemic sclerosis-associated interstitial lung disease (the
`systemic sclerosis` group in the GEO metadata).

<table>
<tr>
<td width="50%"><img src="figures/SSc_vs_Normal_Volcano.png" alt="Volcano plot of SSc-ILD vs Normal: many genes pass both cutoffs in both directions"></td>
<td width="50%"><img src="figures/SSc_vs_Normal_MA.png" alt="MA plot of SSc-ILD vs Normal: log fold change versus mean of normalized counts"></td>
</tr>
<tr>
<td align="center"><b>Volcano</b> — SSc-ILD vs Normal</td>
<td align="center"><b>MA</b> — SSc-ILD vs Normal</td>
</tr>
</table>

### IPF vs SSc-ILD

<table>
<tr>
<td width="50%"><img src="figures/IPF_vs_SSc_Volcano.png" alt="Volcano plot of IPF vs SSc-ILD: almost all genes are non-significant, with only a handful passing both cutoffs"></td>
<td width="50%"><img src="figures/IPF_vs_SSc_MA.png" alt="MA plot of IPF vs SSc-ILD: log fold change versus mean of normalized counts, mostly near zero"></td>
</tr>
<tr>
<td align="center"><b>Volcano</b> — IPF vs SSc-ILD</td>
<td align="center"><b>MA</b> — IPF vs SSc-ILD</td>
</tr>
</table>

### Raw app export at default thresholds (IPF vs Normal)

![Raw EnhancedVolcano export at the app defaults (adjusted p < 0.05, |log2FC| ≥ 1); the long factor-level title is clipped by the canvas](figures/IPF_vs_Normal_Volcano_raw-default-thresholds.png)

### Reading the figures

- **Volcano plots** (`EnhancedVolcano`): x = log₂ fold change, y = −log₁₀
  adjusted p-value. Red = passes **both** cutoffs; blue = p-value only;
  green = fold-change only; grey = not significant. Gene labels are Ensembl
  IDs (`ENSG…`) — with thousands of DEGs they overlap heavily; use the
  results table for the exact list.
- **MA plots** (`DESeq2::plotMA`): x = mean of normalized counts, y = log
  fold change (app caps the y-axis at ±5). Blue points are highlighted by
  DESeq2 as significant.
- **Key pattern:** both disease groups differ strongly from Normal (dense
  red clouds in both directions), whereas IPF vs SSc-ILD has almost no genes
  passing the stringent cutoffs — at these thresholds the two disease
  profiles are far more similar to each other than either is to Normal.
- At the app's default cutoffs (adj. p < 0.05, |log₂FC| ≥ 1) the saved
  IPF-vs-Normal run in `results/` contains **4,068 DEGs** (2,896 up, 1,172
  down) out of 35,632 tested genes.

## Example dataset: GSE231693

| Property | Value |
|----------|-------|
| Series | [GSE231693](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE231693) (default accession in the app) |
| Organism / tissue | *Homo sapiens* / lung |
| Samples | 60 total — 20 idiopathic pulmonary fibrosis (IPF), 20 systemic sclerosis (SSc / SSc-ILD), 20 normal |
| Library | total RNA, cDNA, RNA-Seq (`Illumina HiSeq 4000`, platform GPL20301) |
| Counts matrix | 58,302 genes × 60 samples in the copy under `data/`; 35,632 genes retained after the low-count filter |
| Upstream processing (per GEO metadata) | Reads filtered and aligned with HTSeqGenie against GRCh38; supplementary TSV count matrices |

A ready-made copy of the counts and metadata is in `data/`
(`GSE231693_counts.csv`, `GSE231693_metadata.csv`), so the app can also be
run fully offline by choosing "Upload Local File" for both inputs.

## How it works

1. **Setup & data import.** A native folder picker (Windows Explorer /
   macOS Finder / Linux zenity, kdialog, or `tcltk`) selects the project
   folder — outputs never overwrite the repo itself unless you point it
   there. Counts from GEO are fetched with `GEOquery::getGEOSuppFiles`
   (the supplementary file whose name contains "count" is preferred);
   metadata come from `GEOquery::getGEO`. Loaded matrices are auto-saved
   into the chosen `data/` folder.
2. **Sample re-alignment.** Count-matrix columns are matched to metadata
   rows ignoring case and non-alphanumerics (dots/hyphens in IDs are the
   usual culprits), trying row names first, then the `title`,
   `geo_accession`, `description`, `sample_id` and `Sample_Name` columns.
   Loaded data are only accepted downstream when every count sample exists
   in the metadata **and** the order is identical.
3. **DESeq2 model.** The chosen metadata column becomes the `condition`
   factor (relevelled to the chosen reference) with design `~ condition`.
   Non-integer counts are rounded with a warning, and genes with row sum
   below the filter (default: 10) are dropped. If a group has no replicates,
   the app falls back to an exploratory no-replicate fit (`~ 1` +
   gene-estimate dispersions) and warns accordingly.
4. **Contrasts & results.** All pairwise contrasts of the factor levels are
   generated automatically. For the selected contrast the app shows DEG
   counts (total/up/down at the current cutoffs), an `EnhancedVolcano` plot,
   a DESeq2 MA plot, and a sortable/searchable `DT` table sorted by adj. p.
5. **Saving.** "Save Figures & Results to Output Folders" writes
   `DESeq2_ALL_<contrast>.csv` and `DESeq2_SIG_<contrast>.csv` to `results/`
   and 300-dpi PNGs (`Volcano_<contrast>.png`, `MA_<contrast>.png`) to
   `figures/`; the significant table can also be downloaded directly as CSV.

### Defaults worth knowing

| Setting | Default |
|---------|---------|
| Low-count filter (min. read sum) | 10 |
| Adjusted p-value cutoff | 0.05 |
| \|log₂FC\| cutoff | 1 |
| MA plot y-axis limits | ±5 |
| Max upload size | 100 MB (`shiny.maxRequestSize`) |

## Technologies

Actual dependencies, as installed by `global.R` (CRAN + Bioconductor via
`BiocManager`; missing packages are auto-installed on first run):

- **R / Bioconductor:** `DESeq2` (differential expression), `GEOquery`
  (GEO download), `EnhancedVolcano` (volcano plots)
- **Shiny:** `shiny`, `shinydashboard` (UI), `DT` (interactive tables)
- **Data handling / plotting:** `tidyverse`, `data.table`, `pheatmap`
  (loaded in `global.R`; the current UI does not render heatmaps)

## Setup

### Prerequisites

- R (4.x, current release recommended) with Bioconductor available
- RStudio (optional, but the easiest way to run the app)
- Nothing else: SRA Toolkit/FastQC/aligners are **not** needed, because
  input starts from a count matrix

### Installation

```bash
git clone https://github.com/t-fahim/sra2dge.git
cd sra2dge
```

On first launch `global.R` automatically installs any missing packages
(listed under [Technologies](#technologies)) — this can take a few minutes.

### Option 1: Direct launch

Double-click `sra2dge.Rproj` to open the project in RStudio with the
working directory at the project root.

### Option 2: From inside RStudio

1. Open **RStudio**.
2. **File → Open Project…**, select `sra2dge.Rproj`, click **Open**.

### Run the application

This is a multi-file Shiny app (`global.R` + `ui.R` + `server.R`; there is
no single `app.R`):

- **Run App button:** open `ui.R` in RStudio and click **Run App**, or
- **Keyboard shortcut:** `Ctrl + Shift + Enter` (Windows/Linux) or
  `Cmd + Shift + Enter` (macOS), or
- **Console:**

  ```r
  shiny::runApp("path/to/sra2dge")
  ```

## Project structure

```
sra2dge/
├── global.R            # package auto-install/load, folder-picker & project-folder helpers
├── ui.R                # shinydashboard layout: 4 tabs, styling, inputs
├── server.R            # data loading/re-alignment, DESeq2 runs, plots, saving/downloading
├── sra2dge.Rproj
├── data/               # example GSE231693 counts + metadata (.csv); app saves loaded data here
├── figures/            # volcano/MA PNGs shown above (300 dpi)
├── results/            # DESeq2_ALL_*.csv / DESeq2_SIG_*.csv from saved runs
└── README.md
```

## Outputs

| Location | Contents |
|----------|----------|
| `<chosen>/data/` | Auto-saved loaded matrices, e.g. `GSE231693_counts.csv`, `GSE231693_metadata.csv` (or `uploaded_counts.csv` / `uploaded_metadata.csv`) |
| `<chosen>/results/` | `DESeq2_ALL_<contrast>.csv` (all tested genes) and `DESeq2_SIG_<contrast>.csv` (passing the current cutoffs) |
| `<chosen>/figures/` | `Volcano_<contrast>.png` and `MA_<contrast>.png` at 300 dpi |

Contrast names in file names are sanitized to `[A-Za-z0-9_]` (spaces and
characters such as `:` from labels like `disease state: …` become `_`) —
the raw figure #7 above predates that cleanup.

## Status

**In progress.** The four-tab pipeline (import → overview → DESeq2 →
results) is functional against the GSE231693 example, including GEO
download, file upload, automatic sample re-alignment, all-pairwise
contrasts, plots, and saving/downloading.

Known limitations:

- Input must be a ready-made gene-count matrix; quality control, trimming,
  alignment and quantification happen upstream of the app.
- The DESeq2 design is a single grouping variable (`~ condition`) — no
  covariate/batch adjustment in the current UI.
- Volcano plots label every cutoff-passing gene by Ensembl ID, which is
  crowded when DEG counts are large (see the figures above).
- Saving to disk requires choosing an output folder first; in-browser CSV
  download of significant DEGs works without one.

## Credits

- DESeq2, GEOquery and EnhancedVolcano (Bioconductor) and the
  `shiny`/`shinydashboard`/`tidyverse`/`DT`/`data.table` ecosystems (CRAN)
- The investigators of GEO series GSE231693, whose public lung RNA-seq
  counts/metadata (IPF, systemic sclerosis, normal) are the example dataset
  used throughout this README
