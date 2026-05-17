# IsoMerge

**Multi-sample long-read transcriptome merge, annotation, and expression quantification.**

IsoMerge builds a unified transcriptome annotation from hundreds to thousands of long-read RNA-seq samples (PacBio, ONT). It merges per-sample GTF files using seed-based clustering with intron chain fingerprinting, collapses expression to merged transcript IDs, and provides tissue-specific annotation extraction.

## Why IsoMerge?

- **Novel isoform discovery** — identifies and merges novel transcripts that no single sample can detect alone
- **Reliability-aware** — distinguishes CapTrap (reliable 5' end) from standard long-read data
- **Annotation correction** — suggests improved TSS/TES coordinates for known transcripts based on multi-sample evidence
- **Scalable** — hybrid architecture handles 555 mouse samples in 40 min / 48 GB; designed for 1,500+ human samples
- **Tissue-specific** — generates per-tissue annotations with detection frequency (pct_detected)

## Installation

```r
# From GitHub
remotes::install_github("hmutpw/IsoMerge")
```

### Dependencies
- R >= 4.0.0
- [data.table](https://cran.r-project.org/package=data.table)
- [Matrix](https://cran.r-project.org/package=Matrix)
- [gffcompare](https://ccb.jhu.edu/software/stringtie/gffcompare.shtml) (external, for `gtf_compare()`)

## Pipeline Overview

```
  Per-sample GTFs                 IsoEM counts
  (IsoQuant/StringTie/FLAIR)      (per-sample)
         |                              |
         v                              v
   gtf_merge()  ──────────────>  exp_merge()
         |                              |
         v                              v
   merged.gtf                    EM_counts_long.tsv
   id_tracking.tsv               EM_TPM_long.tsv
   id_map_long.tsv               matrix/
         |
         v
   gtf_compare()  ──── vs GENCODE/RefSeq ────>  query_map.tsv
         |                                       annotated.gtf
         v
   gtf_filter()   ──── expression + class code ──>  keep_ids
         |
         v
   gtf_extract()  ──── keep_ids + merged GTF ──>  filtered.gtf
```

## Quick Start

### Case 1: Basic merge + expression (minimal pipeline)

```r
library(IsoMerge)

# Step 1: Merge per-sample GTFs into unified transcriptome
result <- gtf_merge(
  gtf_list     = "gtf_list.tsv",       # sample_id <TAB> gtf_path <TAB> reliability
  out_dir      = "output/merge/",
  genome_version = "mm39",
  threads      = 8L
)
show(result)
# IsoMerge Result
#   Genome:      mm39
#   Samples:     555
#   Transcripts: 1452981
#   Known:       155401
#   Novel:       1297580

# Step 2: Collapse expression to merged transcript IDs
expr <- exp_merge(
  count_list   = "count_list.tsv",     # sample_id <TAB> counts_path
  id_map_long  = result@id_map_file,   # from step 1
  out_dir      = "output/expression/",
  threads      = 8L
)
```

### Case 2: Full pipeline with GENCODE comparison + filtering

```r
# Step 3: Compare merged GTF against GENCODE
comp <- gtf_compare(
  query   = result@gtf_file,           # merged.gtf from step 1
  target  = "gencode.vM36.gtf",        # GENCODE reference
  out_dir = "output/comparison/",
  gffcompare = "/path/to/gffcompare"
)
show(comp)
# Compare Result
#   Query:     1452981
#   Target:    278582
#   Recovered: 204757 (73.5%)

# Step 4: Filter transcripts (known >= 1 sample, novel >= 2 samples)
filt <- gtf_filter(
  tracking   = result@tracking_file,
  expression = expr@counts_file,
  query_map  = comp@query_map_file,    # adds class_code filtering
  min_samples = 2L
)
show(filt)
# Filter Result
#   Input:      1452981
#   Kept:       574094 (39.5%)

# Step 5: Extract filtered GTF with annotations
gtf_extract(
  merged_gtf = comp@annotated_gtf,     # GTF with class_code + gene_name
  keep_ids   = filt@keep_ids,           # filtered transcript IDs
  expression = expr@counts_file,
  out_dir    = "output/filtered/"
)
```

### Case 3: Tissue-specific annotation

```r
# Build tissue database from sample metadata
tissue_db("sample_metadata.tsv", "output/tissue_db/")

# Filter for brain samples only
brain_samples <- "ENCBS004AHE,ENCBS007ZPS,ENCBS062SUO,..."
filt_brain <- gtf_filter(
  tracking   = result@tracking_file,
  expression = expr@counts_file,
  min_samples = 2L,
  samples    = brain_samples            # recalculates n_samples within brain
)

# Extract brain-specific GTF with pct_detected
gtf_extract(
  merged_gtf = comp@annotated_gtf,
  keep_ids   = filt_brain@keep_ids,
  expression = expr@counts_file,
  out_dir    = "output/brain_annotation/"
)
# → filtered.gtf has pct_detected = % of brain samples expressing each transcript
```

### Case 4: Custom filtering (user's own rules)

```r
# Read the tracking table
library(data.table)
track <- fread(result@tracking_file)
qmap  <- fread(comp@query_map_file)

# Merge tracking with class codes
track <- merge(track, qmap[, .(query_id, class_code)],
               by.x = "final_id", by.y = "query_id", all.x = TRUE)

# Apply custom filters
my_ids <- track[
  n_samples >= 5 &                        # seen in >= 5 samples
  n_exons >= 2 &                          # multi-exon only
  class_code %in% c("=", "j", "k", "c")  # known + novel splice variants
]$final_id

# Extract with custom IDs
gtf_extract(comp@annotated_gtf, my_ids, expr@counts_file, "output/custom/")
```

### Case 5: Compare two GTF files (not against GENCODE)

```r
# Compare IsoMerge output vs StringTie-merge output
comp <- gtf_compare(
  query   = "isomerge_merged.gtf",
  target  = "stringtie_merged.gtf",
  out_dir = "output/vs_stringtie/",
  bidirectional = TRUE       # compare both directions
)
# → query_map.tsv: IsoMerge → StringTie mapping
# → reverse_map.tsv: StringTie → IsoMerge mapping
```

## Input File Formats

### GTF list (`gtf_list.tsv`)
```
# 3-column TSV (tab-separated, no header)
# sample_id    gtf_path    tss_reliable,tes_reliable
ENCBS004AHE    /path/to/sample1.gtf    0,1
SAMEA116317054 /path/to/captrap.gtf    1,1
```
- Column 1: Unique sample identifier
- Column 2: Full path to per-sample GTF file (IsoQuant/StringTie/FLAIR output)
- Column 3 (optional): TSS/TES reliability flags
  - `0,1` (default) — standard PacBio/ONT polyA RNA-seq
  - `1,1` — CapTrap-Seq, polyA+5'CAP, FLAM-seq (both ends reliable)
  - `0,0` — ncRNA-seq, RIP-seq (neither end reliable)

### Count list (`count_list.tsv`)
```
# 2-column TSV (no header)
# sample_id    counts_path
ENCBS004AHE    /path/to/IsoEM_results/counts.tsv
```

## Output Files

### From `gtf_merge()`
| File | Description |
|---|---|
| `mm39.merged.gtf` | Unified transcriptome GTF |
| `mm39.id_tracking.tsv` | One row per merged transcript |
| `mm39.id_map_long.tsv` | Sample x transcript mapping (sparse long format) |
| `mm39.exact_map.tsv` | Pre-merge fingerprint → final_id mapping |
| `mm39.merge_stats.txt` | Run summary and parameters |

### From `exp_merge()`
| File | Description |
|---|---|
| `EM_counts_long.tsv` | Long format: final_id, sample, em_count, tpm, ... |
| `EM_TPM_long.tsv` | Long format: final_id, sample, tpm |
| `matrix/counts.mtx` | Sparse MatrixMarket (em_count) |
| `matrix/tpm.mtx` | Sparse MatrixMarket (TPM) |
| `matrix/features.tsv` | Row names (transcript IDs) |
| `matrix/samples.tsv` | Column names (sample IDs) |

### From `gtf_compare()`
| File | Description |
|---|---|
| `query_map.tsv` | query_id → class_code + gene_name + transcript_type + TSL |
| `target_map.tsv` | target_id → recovery status + matched query IDs |
| `annotated.gtf` | Query GTF with class_code + GENCODE annotations added |
| `comparison_stats.tsv` | Sensitivity, precision, class code distribution |

### GTF Attributes
```
# Known transcript (FSM)
transcript_id "ENSMUST00000159265.2"; gene_id "ENSMUSG00000051951.6";
n_samples 11; match_type "exact"; annotation_status "exact";

# Novel isoform of known gene
transcript_id "Tx_mm39_chr1_4"; gene_id "ENSMUSG00000104017.2";
n_samples 5; match_type "fuzzy"; annotation_status "novel";

# Novel transcript in novel gene (overlap-clustered)
transcript_id "Tx_mm39_chr1_1"; gene_id "Gene_mm39_chr1_241";
n_samples 2; match_type "exact"; annotation_status "novel";
```

## Key Parameters

### Merge Parameters
| Parameter | Default | Description |
|---|---|---|
| `min_diff_tss` | 100 bp | Multi-exon TSS seed distance |
| `min_diff_tes` | 20 bp | Multi-exon TES seed distance |
| `merge_tss` | 500 bp | Multi-exon TSS absorb range |
| `merge_tes` | 200 bp | Multi-exon TES absorb range |
| `mono_min_diff_tss` | 200 bp | Mono-exon TSS seed distance |
| `mono_min_diff_tes` | 20 bp | Mono-exon TES seed distance |
| `correct_annotation` | TRUE | Use data-corrected coordinates for annotated transcripts |

### Recommended Presets
```r
# Standard PacBio/ONT (default)
result <- gtf_merge(gtf_list, out_dir, genome_version = "mm39")

# CapTrap / CAGE+long-read (tighter TSS tolerance)
result <- gtf_merge(gtf_list, out_dir, genome_version = "mm39",
                     min_diff_tss = 50, merge_tss = 200)

# Degraded samples (FFPE, single-cell) — wider tolerance
result <- gtf_merge(gtf_list, out_dir, genome_version = "mm39",
                     min_diff_tss = 150, min_diff_tes = 50,
                     merge_tss = 800, merge_tes = 300)
```

## Algorithm

IsoMerge uses a **seed-based clustering** approach:

1. **Intron chain fingerprinting** — each transcript is represented by its sorted intron coordinates (`end1+1 - start2-1 | ...`)
2. **Exact merge** — transcripts with identical fingerprints (same intron chain + TSS + TES) are merged
3. **Structure grouping** — transcripts with the same intron chain but different TSS/TES are grouped
4. **Seed selection** — annotated transcripts and high-n_samples transcripts become seeds
5. **Seed clustering** — seeds must be >= 2 * min_diff apart; two annotated seeds always both kept
6. **Non-seed absorption** — remaining transcripts absorbed into nearest seed within merge range
7. **Representative coordinates** — for each cluster, pick best TSS/TES based on sample reliability

## Performance

| Dataset | Samples | Transcripts | Runtime | Memory |
|---|---|---|---|---|
| Mouse (test) | 10 | 72,549 | 4 min | 2 GB |
| Mouse (full) | 555 | 1,452,981 | 40 min | 48 GB |
| Human (est.) | 1,500 | ~10M | ~2 hours | ~64 GB |

## Pre-built Annotation Databases

| Database | Samples | Transcripts | Download |
|---|---|---|---|
| Mouse mm39 (555 samples) | 555 PacBio | 1,452,981 (574K filtered) | Coming soon |
| Human hg38 (1,500 samples) | 1,500 PacBio | TBD | Coming soon |

## Citation

If you use IsoMerge in your research, please cite:

> Tan P, Au KF. IsoMerge: Multi-sample long-read transcriptome merge and annotation. (2026)

## License

MIT
