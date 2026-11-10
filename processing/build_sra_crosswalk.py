#!/usr/bin/env python3
"""Extend the Stordalen local sample ID -> SRA run crosswalk with further sheets.

Starts from an existing crosswalk (columns as stordalen_mire_sra_accession_check.tsv) and adds runs
for local sample IDs it does not already resolve, from:
  - the temporal-paper reads table (SampleID__, run, library_strategy, sequencing_model): metaG
    (WGS) runs only. NOTE these are the JGI NovaSeq runs only; a sample also sequenced on
    HiSeq/NextSeq (concatenated read sets, e.g. Chen_v1) will be missing its other runs.
Existing rows are never changed. Stdlib only. Also writes the local sample IDs of --genome-metadata
that remain unresolved (and not in --unsubmitted) to --unresolved-output.
"""

import argparse
import csv
import sys

FIELDS = ["local_sample_id", "resolution_method", "matched_via", "run_accession", "sample_accession",
          "secondary_sample_accession", "ena_sample_title", "bioproject_or_library", "n_genomes_affected"]


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def add_temporal_paper_runs(rows, reads_rows):
    have = {r["local_sample_id"] for r in rows if r["run_accession"]}
    added = []
    for r in reads_rows:
        sample = r["SampleID__"]
        if r["library_strategy"] != "WGS" or sample in have:
            continue
        added.append({
            "local_sample_id": sample, "resolution_method": "temporal_paper_reads_table",
            "matched_via": sample, "run_accession": r["run"], "sample_accession": r["biosample"],
            "secondary_sample_accession": "", "ena_sample_title": r["experiment_title"],
            "bioproject_or_library": r["bioproject"], "n_genomes_affected": "",
        })
    return added


def unresolved_samples(genome_metadata, resolved, unsubmitted):
    counts = {}
    for r in read_tsv(genome_metadata):
        for s in r["SampleIDs__"].split(","):
            s = s.strip()
            if s not in resolved and s not in unsubmitted and not (s[:3] in ("SRR", "ERR", "DRR")):
                counts[s] = counts.get(s, 0) + 1
    return sorted(counts.items())


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--crosswalk", required=True)
    p.add_argument("--temporal-paper-reads", required=True)
    p.add_argument("--genome-metadata", required=True)
    p.add_argument("--unsubmitted", required=True)
    p.add_argument("--output", required=True)
    p.add_argument("--unresolved-output", required=True)
    a = p.parse_args()

    rows = read_tsv(a.crosswalk)
    rows += add_temporal_paper_runs(rows, read_tsv(a.temporal_paper_reads))
    with open(a.output, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)

    resolved = {r["local_sample_id"] for r in rows if r["run_accession"]}
    unsub = {r["SampleID"] for r in read_tsv(a.unsubmitted)}
    unres = unresolved_samples(a.genome_metadata, resolved, unsub)
    with open(a.unresolved_output, "w") as f:
        f.write("sample\tn_genome_links\n")
        f.writelines(f"{s}\t{n}\n" for s, n in unres)
    print(f"{len(resolved)} samples resolved; {len(unres)} unresolved -> {a.unresolved_output}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
