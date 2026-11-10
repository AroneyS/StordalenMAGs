#!/usr/bin/env python3
"""Add a CHROMOSOME_LIST to genome manifests whose FASTA holds a single sequence.

Webin-CLI rejects a single-sequence FASTA submitted as contigs ("Invalid number of sequences : 1,
Minimum number of sequences for CONTIG is: 2"). ENA accepts such assemblies at chromosome level,
which needs a gzipped chromosome list naming the sequence. This writes
``<ASSEMBLYNAME>.chromosome_list.txt.gz`` beside the manifest, with one line
``<sequence name>\\t1\\tChromosome`` (topology is unknown, so no Circular-/Linear- prefix), and adds
a ``CHROMOSOME_LIST`` line using the same repository-relative path convention as the FASTA line (see
fix_manifest_fasta_paths.py).

It also removes ``TPA\ttrue`` from those manifests: Webin-CLI 9.0.3 rejects every TPA assembly at
chromosome level ("Description line must not start with "TPA:"", even with a bare FASTA header),
while the same manifest without TPA validates. The DESCRIPTION line still records that the MAG is
derived from third-party runs.

FASTA paths in the manifests are relative to --repo-root, the directory the PowerShell submission
scripts cd into (the parent of Emerge_MAGs_v4). Manifests that already have a CHROMOSOME_LIST
only have TPA removed if still present, so re-running is safe.
"""

import argparse
import glob
import gzip
import os
import sys


def read_field(lines, key):
    for line in lines:
        if line.startswith(f"{key}\t"):
            return line[len(key) + 1:].rstrip("\n")
    return None


def sequence_names(fasta_path, limit=2):
    """Return up to `limit` sequence names, stopping early so large FASTAs aren't read in full."""
    names = []
    opener = gzip.open if fasta_path.endswith(".gz") else open
    with opener(fasta_path, "rt") as f:
        for line in f:
            if line.startswith(">"):
                names.append(line[1:].split()[0])
                if len(names) >= limit:
                    break
    return names


def drop_tpa(lines):
    kept = [line for line in lines if not (line.startswith("TPA\t") and line.split("\t", 1)[1].strip().lower() == "true")]
    return kept, len(kept) != len(lines)


def add_chromosome_list(manifest_path, repo_root):
    with open(manifest_path) as f:
        lines = f.readlines()
    if read_field(lines, "CHROMOSOME_LIST") is not None:
        # manifests given a chromosome list before TPA was also dropped
        lines, changed = drop_tpa(lines)
        if changed:
            with open(manifest_path, "w") as f:
                f.writelines(lines)
        return changed

    fasta = read_field(lines, "FASTA")
    if fasta is None:
        print(f"Warning: no FASTA line in {manifest_path}", file=sys.stderr)
        return False
    names = sequence_names(os.path.join(repo_root, fasta))
    if len(names) != 1:
        return False

    name = read_field(lines, "ASSEMBLYNAME") or os.path.splitext(os.path.basename(manifest_path))[0]
    list_path = os.path.join(os.path.dirname(manifest_path), f"{name}.chromosome_list.txt.gz")
    with gzip.open(list_path, "wt") as f:
        f.write(f"{names[0]}\t1\tChromosome\n")

    relative = os.path.relpath(os.path.abspath(list_path), os.path.abspath(repo_root)).replace(os.sep, "/")
    lines, _ = drop_tpa(lines)
    lines.append(f"CHROMOSOME_LIST\t{relative}\n")
    with open(manifest_path, "w") as f:
        f.writelines(lines)
    return True


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--manifest-dir", required=True)
    parser.add_argument("--repo-root", default="..",
                        help="Directory the manifest FASTA paths are relative to (default: ..)")
    args = parser.parse_args()

    manifest_paths = sorted(glob.glob(os.path.join(args.manifest_dir, "**", "*.manifest"), recursive=True))
    added = [p for p in manifest_paths if add_chromosome_list(p, args.repo_root)]
    for p in added:
        print(f"Added CHROMOSOME_LIST (and removed TPA) in {p}", file=sys.stderr)
    print(f"Updated {len(added)}/{len(manifest_paths)} single-sequence manifest(s) under {args.manifest_dir}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
