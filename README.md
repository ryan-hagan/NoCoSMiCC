<div align="center">

# 🧬 NoCoSMiCC
### Non-Coding Somatic Mutations in Colorectal Cancer

[![Python](https://img.shields.io/badge/Python-3.8%2B-blue.svg)](https://www.python.org/)
[![R](https://img.shields.io/badge/R-ArchR%20%7C%20Bioconductor-276DC3.svg)](https://www.r-project.org/)
[![bioRxiv](https://img.shields.io/badge/bioRxiv-10.64898%2F2026.12.01.770521-b31b1b.svg)](https://www.biorxiv.org/content/10.64898/2026.12.01.770521v2)
[![Genomics](https://img.shields.io/badge/Field-Cancer%20Genomics-purple.svg)]()

*Identifying candidate non-coding driver mutations in colorectal cancer using 5,224 whole genomes and colon epithelial-specific regulatory elements*

[Preprint](https://www.biorxiv.org/content/10.64898/2026.12.01.770521v2) · [CERA explorer](https://cera-explorer.shinyapps.io/cera)

</div>

---

## 🔬 Overview

NoCoSMiCC aims to identify non-coding somatic driver mutations in colorectal cancer (CRC) by integrating multi-modal regulatory genomics data with large-scale whole genome sequencing. This repository outlines the pipeline to generate candidate colon epithelial cis-regulatory elements (cCREs) and facilitates their annotation with evolutionary sequence conservation and synteny.

**What does NoCoSMiCC involve?**
- :dart: Tissue-specific regulatory element identification from scATAC-seq and histone/TF ChIP-seq
- :link: Integration of data from ENCODE and HuBMAP
- :world_map: Generation of a candidate cis-regulatory element map in colon epithelial cells (80,294 cCREs from >95,000 epithelial cells)
- :bar_chart: Evolutionary sequence conservation across 240 mammals (Zoonomia) and synteny analysis across human, mouse and dog
- :jigsaw: TF motif disruption and chromatin contacts
- :mag: Analysis of somatic mutations in 5,224 CRC whole genomes across five independent cohorts

The annotated cCREs can be explored interactively in the **Colon Epithelial Regulatory Atlas (CERA)**: https://cera-explorer.shinyapps.io/cera

## 📝 Citation

If you use NoCoSMiCC or CERA in your research, please cite:

> Hagan R, Furney SJ. A colon epithelial regulatory atlas reveals candidate non-coding somatic drivers across 5224 colorectal cancer genomes. *bioRxiv* (2026). doi:[10.64898/2026.12.01.770521](https://www.biorxiv.org/content/10.64898/2026.12.01.770521v2)

## 📁 Repository structure

```
Files/                          Sample identifiers and supporting files
Scripts/
├── cCRE_pipeline/
│   ├── Single_cell/            Colon epithelial cCRE pipeline (scATAC-seq anchored)
│   └── Bulk/                   Bulk-derived colon cCREs (DNase/ATAC), used for comparison
├── CRC_subtype_classification/ MSS/MSI/POL classification and KRAS/BRAF annotation
└── DriverPower/                Background mutation rate models and driver inference
```

## Data access

**Genome build:** hg38

The following data types are used to generate colon epithelial cCREs:
- scATAC-seq
- H3K4me3 ChIP-seq
- H3K27ac ChIP-seq
- CTCF ChIP-seq

Fragment files for the scATAC-seq data are available from ENCODE and HuBMAP. The sample identifiers used in this study are listed in [`Files/encode-scATAC-samples.txt`](Files/encode-scATAC-samples.txt) and [`Files/hubmap-scATAC-samples.txt`](Files/hubmap-scATAC-samples.txt). Downloaded fragment files should be placed in the `data/scATAC` directory.

**ENCODE:** https://www.encodeproject.org/

**HuBMAP:** available from Dryad, doi:[10.5061/dryad.0zpc8672f](https://doi.org/10.5061/dryad.0zpc8672f).

Somatic mutation data were obtained from Genomics England, Hartwig Medical Foundation, ICGC, Mutographs and Nunes *et al.* under the access procedures for each cohort; see the Data Availability section of the preprint.

## Running the colon epithelial cCRE pipeline

All scripts are in [`Scripts/cCRE_pipeline/Single_cell/`](Scripts/cCRE_pipeline/Single_cell/).

### Step 0: Generate consensus epithelial peaks from scATAC-seq data
Fragment files are processed in ArchR (cells with TSS enrichment < 5 and doublets removed), epithelial cells are integrated across ENCODE and HuBMAP with Harmony, and pseudo-bulk peaks are called per epithelial cell type with MACS2 to create a consensus peak set. Sample-level bigWig files are also generated.

```bash
Rscript Scripts/cCRE_pipeline/Single_cell/0_ArchR_Analysis.R
```

### Step 1: Process single-cell chromatin accessible regions (CARs)
Consensus epithelial peaks are filtered and saved as chromatin accessible regions (CARs), and average scATAC signal over each region is computed across samples with `bigWigAverageOverBed`.

```bash
bash Scripts/cCRE_pipeline/Single_cell/1_process_sc_CARs.sh
```

### Step 2: Create representative CARs (rCARs)
Regions with average signal below the 10th percentile are removed, along with peaks on excluded chromosomes (chrM). The remaining regions are sorted and assigned unique identifiers.

```bash
bash Scripts/cCRE_pipeline/Single_cell/2_create_rCARs.sh
```

### Step 3: Calculate signal z-scores
Average signal over rCARs is retrieved for scATAC-seq and colon H3K4me3 (×9), H3K27ac (×9) and CTCF (×12) ChIP-seq from ENCODE, and z-score normalised within each sample.

```bash
bash Scripts/cCRE_pipeline/Single_cell/3_calculate_signal_zscores.sh
```

### Step 4: Determine maximum z-scores
The maximum z-score for each rCAR is computed across all samples of each assay type.

```bash
bash Scripts/cCRE_pipeline/Single_cell/4_determine_maxZ.sh
```

### Step 5: Classify and resize cCREs
Elements are classified using a z-score threshold of 1.28 for each assay and their distance to gene transcription start sites (TSSs; GENCODE v47):

| Class | Definition |
|---|---|
| PLS (promoter-like signature) | Within 200 bp of a TSS, H3K4me3 z > 1.28 |
| pELS (proximal enhancer-like signature) | H3K27ac z > 1.28, 200–2,000 bp from a TSS |
| dELS (distal enhancer-like signature) | H3K27ac z > 1.28, > 2,000 bp from a TSS |
| CA-H3K4me3 | H3K4me3 z > 1.28, > 200 bp from a TSS |
| CA-CTCF | CTCF z > 1.28, without high H3K4me3 or H3K27ac |
| CA (chromatin accessible only) | Accessibility z > 1.28, without high histone or CTCF signal |

Each element is then centred on its peak summit and resized to a fixed 501 bp window.

```bash
bash Scripts/cCRE_pipeline/Single_cell/5_classify_cCREs.sh
```

![cCRE_example](https://github.com/user-attachments/assets/706e6311-5911-46e1-9806-06c08f92b7e6)

### Output

The final cCRE map (`cCRE_resource_master_table.tsv`) contains 80,294 candidate cis-regulatory elements, each 501 bp, with the following columns:

| Column | Description |
|---|---|
| `chrom`, `start`, `end` | Genomic coordinates (hg38, 0-based BED) |
| `cCRE_ID` | Unique identifier (`ColoncCRE#`) |
| `cCRE_class` | ENCODE-style classification (CA, CA-CTCF, CA-H3K4me3, dELS, pELS, PLS) |
| `synteny_status` | Syntenic / Not Syntenic (human, mouse, dog; see Synteny) |
| `zoonomia_group` | Conservation group G1–G3, or NA (see Evolutionary sequence conservation) |

### Bulk-derived cCREs (comparison)

For comparison with the single-cell map, the same pipeline was run using bulk colon chromatin accessibility data from ENCODE (DNase ×6, ATAC ×9), generating 120,021 bulk-derived cCREs. Scripts are in [`Scripts/cCRE_pipeline/Bulk/`](Scripts/cCRE_pipeline/Bulk/).

## Additional analyses

### Synteny

Syntenic regions between the human (hg38), mouse (mm39) and dog (canFam6) genomes were identified with the [GENESPACE](https://github.com/jtlovell/GENESPACE) R package (v1.3.1) using default parameters. Syntenic block coordinates were extracted from the GENESPACE output, and blocks conserved in both the human–mouse and human–dog comparisons were identified with `subsetByOverlaps` (GenomicRanges). cCREs overlapping these shared blocks were classified as syntenic (304 blocks spanning 2,729.8 Mb and containing 76,882 cCREs).

### Evolutionary sequence conservation

**Cross-species liftOver.** cCREs were lifted from hg38 to mm39 and canFam6 with UCSC liftOver using reciprocal best chain files (`hg38.mm39.rbest.chain.gz`, `hg38.canFam6.rbest.chain.gz`) at two minimum sequence identity thresholds (`minMatch = 0.5` and `minMatch = 0.9`).

**phyloP.** Average Zoonomia 241-way phyloP scores (human plus 240 mammals) were computed for each cCRE with `bigWigAverageOverBed`, using the bigWig from the [UCSC Cactus alignments repository](https://cglgenomics.ucsc.edu/data/cactus/).

**Zoonomia groups.** The 240-species Cactus alignment (HAL) was processed with `halLiftover --noDupes` to compute, for each cCRE, the fraction of bases lifted to each other mammalian genome. Following the Zoonomia approach, N1 is the number of genomes aligning ≥90% of a cCRE's bases and N2 is the number aligning ≤10%:

| Group | Definition |
|---|---|
| G1 (highly conserved) | N1 ≥ 120 and N2 ≤ 25 |
| G2 (actively evolving) | 20 ≤ N1 ≤ 50 and N2 ≤ 120 |
| G3 (primate-specific) | N1 ≤ 50 and N2 ≥ 180 |

cCREs meeting none of these criteria are labelled NA.

### GO enrichment

GO enrichment of cCREs by conservation group was performed with rGREAT (v2.14.0) using all cCREs as the background ([`Scripts/cCRE_pipeline/rGREAT_Analysis.R`](Scripts/cCRE_pipeline/rGREAT_Analysis.R)).
