# AAV
Discovery and exploration of AAV directed mutagenesis libraries


# AAV

Cross-referencing a designed AAV capsid 7-mer peptide-display library against
sequences recovered from mouse tissue (DNA and cDNA readouts).

## Setup

```bash
conda create -n aav python=3.11 pandas jupyter matplotlib -y
conda activate aav
```

On an HPC cluster, purge modules first to avoid a conflicting system pandas/numpy:

```bash
module purge
conda activate aav
```

## Data (not tracked in git)

Place these in the repo root; they are git-ignored:

- `P240701-1024ebx-aa.txt` — designed library. Whitespace-delimited:
  `seq` (21-nt insert), `count`, `seq-translate` (7-mer peptide).
- `nt_sequence_counts.csv.baseline` — nt-level recovered counts per sample.
  Columns include `target_region` (21-nt insert), `sample_name`, `count`.
- `aa_sequence_counts.csv.baseline` — aa-level recovered counts
  (`full_capsid_aa_sequence`, `sample_name`, `count`).

Sample names encode experiment/sample/readout, e.g. `BE2Sample1cDNA`.

## Usage

### 1. Cross-reference library vs recovered sequences

```bash
python scripts/crosscheck_mutations.py \
    --library P240701-1024ebx-aa.txt \
    --samples nt_sequence_counts.csv.baseline \
    --outdir results/
```

Outputs to `results/`:

| File | Contents |
|------|----------|
| `shared_by_sample.csv` | Every (sample, sequence) pair found in both files |
| `summary_per_sample.csv` | Per-sample match rates and diversity |
| `aggregate_shared_ranked_DNA.csv` | Shared variants ranked by reads (DNA) |
| `aggregate_shared_ranked_cDNA.csv` | Shared variants ranked by reads (cDNA) |
| `dna_cdna_ratio_by_variant.csv` | Per-variant cDNA:DNA ratio |
| `unmatched_top_samples.csv` | Top recovered sequences absent from library (QC) |

### 2. Composition / motif enrichment (cDNA vs library background)

```bash
# read-count-weighted
python scripts/motif_enrichment.py \
    --library P240701-1024ebx-aa.txt \
    --cdna aa_sequence_counts.csv.baseline

# unweighted (each unique variant counted once)
python scripts/motif_enrichment.py \
    --library P240701-1024ebx-aa.txt \
    --cdna aa_sequence_counts.csv.baseline \
    --unweighted
```

## Notebook

`notebooks/findings.ipynb` documents the analysis, tables, and plots.

```bash
conda activate aav
jupyter notebook notebooks/findings.ipynb
```

## Repo layout

```
.
├── scripts/
│   ├── crosscheck_mutations.py
│   └── motif_enrichment.py
├── notebooks/
│   └── findings.ipynb
├── results/                     # generated (git-ignored)
├── *.txt / *.baseline           # data (git-ignored)
└── README.md
```

## Findings (BE2 Sample 1 — single experiment, not yet replicated)

| Observation | Detail |
|-------------|--------|
| DNA vs cDNA diversity | ~37k unique variants (DNA) vs ~1.7k (cDNA) at equal depth |
| Library match rate | 97.7% of DNA reads, 98.4% of cDNA reads matched the library |
| Aromatic depletion (cDNA) | Trp ~0.4x, Phe ~0.5x, Tyr ~0.5x vs library |
| Enriched residues (cDNA) | Lys ~1.6x, Asn ~1.4x, Cys ~1.4x, Thr/Pro up |
| Hydrophobic content | ~44% (library) → ~36% (cDNA) |
| Signal robustness | Holds in both weighted and unweighted runs |

> Results cover BE2 Sample 1 only. BE1/BE3/BE5 not yet analyzed.
