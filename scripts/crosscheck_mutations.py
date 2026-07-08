#!/usr/bin/env python3
"""
crosscheck_mutations.py

Cross-references the designed AAV vector library (all 21-nt insertion
sequences + translated 7-mer peptide + library abundance) against the
sequences actually recovered from heart/mouse tissue samples.

Inputs
------
--library   Path to P240701-1024ebx-aa.txt
            Whitespace-delimited, header: seq count seq-translate
--samples   Path to nt_sequence_counts.csv.baseline
            CSV, header: run_dir_name,sample_number,target_region,
                         target_region_length,sample_name,count

Outputs (written to --outdir, default: results/)
--------------------------------------------------
1. shared_by_sample.csv
   Every (sample, sequence) pair that was found in BOTH files, with:
   nt_seq, aa_seq, sample_name, sample_count, library_count,
   pct_of_sample_reads

2. summary_per_sample.csv
   One row per sample: total reads, matched (shared) reads,
   pct matched, number of unique matched variants

3. aggregate_shared_ranked.csv
   Sequences found in the library AND in at least one sample,
   summed across all samples, ranked by total recovered read count.
   This is your "most common shared mutations" table.

4. unmatched_top_samples.csv
   Top recovered sequences per sample that do NOT appear in the
   library at all (useful QC — could be contamination, sequencing
   error, or off-target recombination).

Usage
-----
python crosscheck_mutations.py \
    --library P240701-1024ebx-aa.txt \
    --samples nt_sequence_counts.csv.baseline \
    --outdir results/
"""

import argparse
import sys
from pathlib import Path

import pandas as pd


def load_library(path: str) -> pd.DataFrame:
    print(f"[1/5] Loading library file: {path}", file=sys.stderr)
    # Whitespace-delimited, has header row: seq count seq-translate
    df = pd.read_csv(path, sep=r"\s+", engine="python")
    df.columns = [c.strip().lower() for c in df.columns]
    rename_map = {}
    for c in df.columns:
        if c in ("seq", "target_region"):
            rename_map[c] = "nt_seq"
        elif c == "count":
            rename_map[c] = "library_count"
        elif "translate" in c:
            rename_map[c] = "aa_seq"
    df = df.rename(columns=rename_map)
    df["nt_seq"] = df["nt_seq"].str.strip().str.upper()
    print(f"      {len(df):,} library variants loaded "
          f"({df['nt_seq'].nunique():,} unique sequences)", file=sys.stderr)
    return df[["nt_seq", "library_count", "aa_seq"]]


def load_samples(path: str) -> pd.DataFrame:
    print(f"[2/5] Loading sample sequencing file: {path}", file=sys.stderr)
    df = pd.read_csv(path)
    df.columns = [c.strip().lower() for c in df.columns]
    df = df.rename(columns={"target_region": "nt_seq", "count": "sample_count"})
    df["nt_seq"] = df["nt_seq"].str.strip().str.upper()
    n_samples = df["sample_name"].nunique()
    print(f"      {len(df):,} rows across {n_samples} sample(s): "
          f"{sorted(df['sample_name'].unique())}", file=sys.stderr)
    return df[["sample_name", "nt_seq", "sample_count"]]


def crosscheck(lib_df: pd.DataFrame, sample_df: pd.DataFrame):
    print("[3/5] Cross-referencing sequences...", file=sys.stderr)

    # Dedup library by sequence (keep first; sequences should be unique,
    # but just in case the designed library has duplicate rows)
    lib_dedup = lib_df.drop_duplicates(subset="nt_seq")

    merged = sample_df.merge(lib_dedup, on="nt_seq", how="left", indicator=True)

    shared = merged[merged["_merge"] == "both"].drop(columns="_merge").copy()
    unmatched = merged[merged["_merge"] == "left_only"].drop(
        columns=["_merge", "library_count", "aa_seq"]
    ).copy()

    # % of that sample's total reads represented by this variant
    sample_totals = sample_df.groupby("sample_name")["sample_count"].sum()
    shared["pct_of_sample_reads"] = shared.apply(
        lambda r: 100 * r["sample_count"] / sample_totals[r["sample_name"]], axis=1
    )
    unmatched["pct_of_sample_reads"] = unmatched.apply(
        lambda r: 100 * r["sample_count"] / sample_totals[r["sample_name"]], axis=1
    )

    shared = shared.sort_values(
        ["sample_name", "sample_count"], ascending=[True, False]
    )
    unmatched = unmatched.sort_values(
        ["sample_name", "sample_count"], ascending=[True, False]
    )

    print(f"      {len(shared):,} sample rows matched the library "
          f"({len(shared)/len(merged)*100:.1f}% of all sample rows)", file=sys.stderr)

    return shared, unmatched, sample_totals


def summarize_per_sample(shared: pd.DataFrame, sample_df: pd.DataFrame,
                          sample_totals: pd.Series) -> pd.DataFrame:
    print("[4/5] Building per-sample summary...", file=sys.stderr)
    total_reads = sample_totals.rename("total_reads")
    matched_reads = shared.groupby("sample_name")["sample_count"].sum().rename("matched_reads")
    n_unique_variants = sample_df.groupby("sample_name")["nt_seq"].nunique().rename("unique_variants_total")
    n_matched_variants = shared.groupby("sample_name")["nt_seq"].nunique().rename("unique_variants_matched")

    summary = pd.concat(
        [total_reads, matched_reads, n_unique_variants, n_matched_variants], axis=1
    ).fillna(0)
    summary["pct_reads_matched"] = 100 * summary["matched_reads"] / summary["total_reads"]
    summary["pct_variants_matched"] = 100 * summary["unique_variants_matched"] / summary["unique_variants_total"]
    return summary.reset_index()


def aggregate_ranked(shared: pd.DataFrame) -> pd.DataFrame:
    print("[5/5] Aggregating shared variants across all samples...", file=sys.stderr)
    agg = (
        shared.groupby(["nt_seq", "aa_seq", "library_count"], as_index=False)
        .agg(
            total_recovered_reads=("sample_count", "sum"),
            n_samples_found_in=("sample_name", "nunique"),
            sample_names=("sample_name", lambda s: ";".join(sorted(set(s)))),
        )
        .sort_values("total_recovered_reads", ascending=False)
    )
    return agg


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--library", required=True, help="Path to P240701-1024ebx-aa.txt")
    ap.add_argument("--samples", required=True, help="Path to nt_sequence_counts.csv.baseline")
    ap.add_argument("--outdir", default="results", help="Output directory")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    lib_df = load_library(args.library)
    sample_df = load_samples(args.samples)

    shared, unmatched, sample_totals = crosscheck(lib_df, sample_df)
    summary = summarize_per_sample(shared, sample_df, sample_totals)
    agg = aggregate_ranked(shared)

    shared.to_csv(outdir / "shared_by_sample.csv", index=False)
    summary.to_csv(outdir / "summary_per_sample.csv", index=False)
    agg.to_csv(outdir / "aggregate_shared_ranked.csv", index=False)
    unmatched.groupby("sample_name").head(50).to_csv(
        outdir / "unmatched_top_samples.csv", index=False
    )

    print("\nDone. Files written to:", outdir.resolve(), file=sys.stderr)
    print("\n=== Per-sample summary ===", file=sys.stderr)
    print(summary.to_string(index=False), file=sys.stderr)
    print("\n=== Top 10 most common shared mutations overall ===", file=sys.stderr)
    print(agg.head(10).to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
#!/usr/bin/env python3
"""
crosscheck_mutations.py

Cross-references the designed AAV vector library (all 21-nt insertion
sequences + translated 7-mer peptide + library abundance) against the
sequences actually recovered from heart/mouse tissue samples.

Distinguishes DNA samples (total AAV vector genomes present in tissue —
biodistribution) from cDNA samples (reverse-transcribed from mRNA —
only genomes that were actively transcribed, i.e. functional
transduction). Where a matched DNA/cDNA pair exists for the same
animal/replicate, computes a per-variant cDNA:DNA ratio as a proxy for
transcriptional efficiency of that capsid variant.

Inputs
------
--library   Path to P240701-1024ebx-aa.txt
            Whitespace-delimited, header: seq count seq-translate
--samples   Path to nt_sequence_counts.csv.baseline
            CSV, header: run_dir_name,sample_number,target_region,
                         target_region_length,sample_name,count

Outputs (written to --outdir, default: results/)
--------------------------------------------------
1. shared_by_sample.csv
   Every (sample, sequence) pair found in BOTH files, tagged with
   sample_type (DNA/cDNA) and base_sample (animal/replicate ID).

2. summary_per_sample.csv
   One row per sample: total reads, matched (shared) reads,
   pct matched, number of unique matched variants.

3. aggregate_shared_ranked_DNA.csv / aggregate_shared_ranked_cDNA.csv
   Most common shared mutations, ranked separately by sample type.
   These answer different biological questions and should not be
   pooled: DNA = "got into the tissue", cDNA = "actively transcribed".

4. dna_cdna_ratio_by_variant.csv
   For each base_sample (e.g. "BE2Sample1") that has both a DNA and
   cDNA sample, per-variant DNA count, cDNA count, and cDNA:DNA ratio.
   High ratio = transcribed efficiently relative to how much genome
   made it into the tissue. Low ratio despite high DNA count = present
   but poorly transcribed (flag for follow-up).

5. unmatched_top_samples.csv
   Top recovered sequences per sample not found in the library at all
   (QC — possible contamination / sequencing error / off-target).

Usage
-----
python crosscheck_mutations.py \
    --library P240701-1024ebx-aa.txt \
    --samples nt_sequence_counts.csv.baseline \
    --outdir results/
"""

import argparse
import re
import sys
from pathlib import Path

import pandas as pd


def load_library(path: str) -> pd.DataFrame:
    print(f"[1/6] Loading library file: {path}", file=sys.stderr)
    df = pd.read_csv(path, sep=r"\s+", engine="python")
    df.columns = [c.strip().lower() for c in df.columns]
    rename_map = {}
    for c in df.columns:
        if c in ("seq", "target_region"):
            rename_map[c] = "nt_seq"
        elif c == "count":
            rename_map[c] = "library_count"
        elif "translate" in c:
            rename_map[c] = "aa_seq"
    df = df.rename(columns=rename_map)
    df["nt_seq"] = df["nt_seq"].str.strip().str.upper()
    print(f"      {len(df):,} library variants loaded "
          f"({df['nt_seq'].nunique():,} unique sequences)", file=sys.stderr)
    return df[["nt_seq", "library_count", "aa_seq"]]


def classify_sample(name: str):
    """
    Split a sample name like 'BE2Sample1cDNA' or 'BE2Sample1DNA' into
    (base_sample, sample_type). sample_type is 'cDNA' or 'DNA'.
    Falls back to 'unknown' type if neither pattern matches.
    """
    m = re.match(r"^(.*?)(cDNA|CDNA)$", name)
    if m:
        return m.group(1), "cDNA"
    m = re.match(r"^(.*?)(DNA)$", name)
    if m:
        return m.group(1), "DNA"
    return name, "unknown"


def load_samples(path: str) -> pd.DataFrame:
    print(f"[2/6] Loading sample sequencing file: {path}", file=sys.stderr)
    df = pd.read_csv(path)
    df.columns = [c.strip().lower() for c in df.columns]
    df = df.rename(columns={"target_region": "nt_seq", "count": "sample_count"})
    df["nt_seq"] = df["nt_seq"].str.strip().str.upper()

    classified = df["sample_name"].apply(classify_sample)
    df["base_sample"] = classified.apply(lambda t: t[0])
    df["sample_type"] = classified.apply(lambda t: t[1])

    n_samples = df["sample_name"].nunique()
    print(f"      {len(df):,} rows across {n_samples} sample(s)", file=sys.stderr)
    for sn in sorted(df["sample_name"].unique()):
        base, typ = classify_sample(sn)
        print(f"        - {sn}  ->  base_sample={base}, sample_type={typ}",
              file=sys.stderr)
    return df[["sample_name", "base_sample", "sample_type", "nt_seq", "sample_count"]]


def crosscheck(lib_df: pd.DataFrame, sample_df: pd.DataFrame):
    print("[3/6] Cross-referencing sequences...", file=sys.stderr)

    lib_dedup = lib_df.drop_duplicates(subset="nt_seq")
    merged = sample_df.merge(lib_dedup, on="nt_seq", how="left", indicator=True)

    shared = merged[merged["_merge"] == "both"].drop(columns="_merge").copy()
    unmatched = merged[merged["_merge"] == "left_only"].drop(
        columns=["_merge", "library_count", "aa_seq"]
    ).copy()

    sample_totals = sample_df.groupby("sample_name")["sample_count"].sum()
    shared["pct_of_sample_reads"] = shared.apply(
        lambda r: 100 * r["sample_count"] / sample_totals[r["sample_name"]], axis=1
    )
    unmatched["pct_of_sample_reads"] = unmatched.apply(
        lambda r: 100 * r["sample_count"] / sample_totals[r["sample_name"]], axis=1
    )

    shared = shared.sort_values(["sample_name", "sample_count"], ascending=[True, False])
    unmatched = unmatched.sort_values(["sample_name", "sample_count"], ascending=[True, False])

    print(f"      {len(shared):,} sample rows matched the library "
          f"({len(shared)/len(merged)*100:.1f}% of all sample rows)", file=sys.stderr)

    return shared, unmatched, sample_totals


def summarize_per_sample(shared: pd.DataFrame, sample_df: pd.DataFrame,
                          sample_totals: pd.Series) -> pd.DataFrame:
    print("[4/6] Building per-sample summary...", file=sys.stderr)
    total_reads = sample_totals.rename("total_reads")
    matched_reads = shared.groupby("sample_name")["sample_count"].sum().rename("matched_reads")
    n_unique_variants = sample_df.groupby("sample_name")["nt_seq"].nunique().rename("unique_variants_total")
    n_matched_variants = shared.groupby("sample_name")["nt_seq"].nunique().rename("unique_variants_matched")

    summary = pd.concat(
        [total_reads, matched_reads, n_unique_variants, n_matched_variants], axis=1
    ).fillna(0)
    summary["pct_reads_matched"] = 100 * summary["matched_reads"] / summary["total_reads"]
    summary["pct_variants_matched"] = 100 * summary["unique_variants_matched"] / summary["unique_variants_total"]

    # attach base_sample / sample_type for readability
    lookup = sample_df.drop_duplicates("sample_name").set_index("sample_name")[
        ["base_sample", "sample_type"]
    ]
    summary = summary.join(lookup)
    return summary.reset_index()


def aggregate_ranked(shared: pd.DataFrame, sample_type: str) -> pd.DataFrame:
    subset = shared[shared["sample_type"] == sample_type]
    if subset.empty:
        return pd.DataFrame()
    agg = (
        subset.groupby(["nt_seq", "aa_seq", "library_count"], as_index=False)
        .agg(
            total_recovered_reads=("sample_count", "sum"),
            n_samples_found_in=("sample_name", "nunique"),
            sample_names=("sample_name", lambda s: ";".join(sorted(set(s)))),
        )
        .sort_values("total_recovered_reads", ascending=False)
    )
    return agg


def dna_cdna_ratio(shared: pd.DataFrame) -> pd.DataFrame:
    """
    For each base_sample with both a DNA and cDNA readout, compute
    per-variant DNA count, cDNA count, and cDNA:DNA ratio.
    """
    print("[5/6] Computing per-variant cDNA:DNA ratios...", file=sys.stderr)
    dna = shared[shared["sample_type"] == "DNA"][
        ["base_sample", "nt_seq", "aa_seq", "library_count", "sample_count"]
    ].rename(columns={"sample_count": "dna_count"})
    cdna = shared[shared["sample_type"] == "cDNA"][
        ["base_sample", "nt_seq", "sample_count"]
    ].rename(columns={"sample_count": "cdna_count"})

    if dna.empty or cdna.empty:
        print("      No matched DNA/cDNA pair found — skipping ratio table.",
              file=sys.stderr)
        return pd.DataFrame()

    merged = dna.merge(cdna, on=["base_sample", "nt_seq"], how="outer")
    merged["dna_count"] = merged["dna_count"].fillna(0)
    merged["cdna_count"] = merged["cdna_count"].fillna(0)

    # avoid div-by-zero: variants with DNA=0 but cDNA>0 get ratio = inf (flag separately)
    merged["cdna_to_dna_ratio"] = merged.apply(
        lambda r: (r["cdna_count"] / r["dna_count"]) if r["dna_count"] > 0 else float("inf"),
        axis=1,
    )
    merged = merged.sort_values("cdna_to_dna_ratio", ascending=False)
    return merged


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--library", required=True)
    ap.add_argument("--samples", required=True)
    ap.add_argument("--outdir", default="results")
    args = ap.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    lib_df = load_library(args.library)
    sample_df = load_samples(args.samples)

    shared, unmatched, sample_totals = crosscheck(lib_df, sample_df)
    summary = summarize_per_sample(shared, sample_df, sample_totals)

    agg_dna = aggregate_ranked(shared, "DNA")
    agg_cdna = aggregate_ranked(shared, "cDNA")
    ratio_df = dna_cdna_ratio(shared)

    print("[6/6] Writing output files...", file=sys.stderr)
    shared.to_csv(outdir / "shared_by_sample.csv", index=False)
    summary.to_csv(outdir / "summary_per_sample.csv", index=False)
    if not agg_dna.empty:
        agg_dna.to_csv(outdir / "aggregate_shared_ranked_DNA.csv", index=False)
    if not agg_cdna.empty:
        agg_cdna.to_csv(outdir / "aggregate_shared_ranked_cDNA.csv", index=False)
    if not ratio_df.empty:
        ratio_df.to_csv(outdir / "dna_cdna_ratio_by_variant.csv", index=False)
    unmatched.groupby("sample_name").head(50).to_csv(
        outdir / "unmatched_top_samples.csv", index=False
    )

    print("\nDone. Files written to:", outdir.resolve(), file=sys.stderr)
    print("\n=== Per-sample summary ===", file=sys.stderr)
    print(summary.to_string(index=False), file=sys.stderr)

    if not agg_dna.empty:
        print("\n=== Top 10 most common shared mutations (DNA / biodistribution) ===",
              file=sys.stderr)
        print(agg_dna.head(10).to_string(index=False), file=sys.stderr)

    if not agg_cdna.empty:
        print("\n=== Top 10 most common shared mutations (cDNA / functional transduction) ===",
              file=sys.stderr)
        print(agg_cdna.head(10).to_string(index=False), file=sys.stderr)

    if not ratio_df.empty:
        print("\n=== Top 10 variants by cDNA:DNA ratio (best transcriptional efficiency) ===",
              file=sys.stderr)
        print(ratio_df.head(10).to_string(index=False), file=sys.stderr)


if __name__ == "__main__":
    main()
