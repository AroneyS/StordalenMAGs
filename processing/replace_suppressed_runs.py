#!/usr/bin/env python3
"""Swap suppressed ENA runs for their replacements in genome manifests.

Webin-CLI rejects a RUN_REF that ENA has suppressed ("Unknown run SRR9178091 or the run cannot be
referenced by your submission account"). For the runs listed in ``--replacements`` (columns
``suppressed_run``, ``replacement_run``, ``reason``), NCBI SRA reports the same BioSample and study
under a newer run accession that is public on ENA, so the replacement is referenced instead. Each
listed run is replaced in the RUN_REF line and in the DESCRIPTION's run list; nothing else in the
manifest changes, and the registered MAG samples (which reference the BioSample) stay valid.

Manifests without a listed run are left alone, so re-running is safe.
"""

import argparse
import csv
import glob
import os
import re
import sys


def read_replacements(path):
    with open(path, newline="") as f:
        return {row["suppressed_run"]: row["replacement_run"] for row in csv.DictReader(f, delimiter="\t")}


def replace_runs(manifest_path, replacements, pattern):
    with open(manifest_path) as f:
        lines = f.readlines()
    changed = False
    for i, line in enumerate(lines):
        if line.startswith("RUN_REF\t") or line.startswith("DESCRIPTION\t"):
            new = pattern.sub(lambda m: replacements[m.group(0)], line)
            if new != line:
                lines[i] = new
                changed = True
    if changed:
        with open(manifest_path, "w") as f:
            f.writelines(lines)
    return changed


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest-dir", required=True)
    parser.add_argument("--replacements", default="ena_submission/replaced_runs.tsv")
    args = parser.parse_args()

    replacements = read_replacements(args.replacements)
    # whole accessions only, so SRR123 doesn't match inside SRR1234
    pattern = re.compile(r"\b(" + "|".join(map(re.escape, replacements)) + r")\b")

    manifest_paths = sorted(glob.glob(os.path.join(args.manifest_dir, "*", "manifests", "*.manifest")))
    changed = [p for p in manifest_paths if replace_runs(p, replacements, pattern)]
    for p in changed:
        print(f"Replaced suppressed run(s) in {p}", file=sys.stderr)
    print(f"Replaced suppressed runs in {len(changed)}/{len(manifest_paths)} manifest(s) under {args.manifest_dir}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
