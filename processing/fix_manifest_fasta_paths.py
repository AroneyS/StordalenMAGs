#!/usr/bin/env python3
"""Rewrite the FASTA line of uploader .manifest files to a repository-relative path.

The Linux-side uploaders resolve paths through symlinks, producing paths that are not meaningful on
the Windows rVDI. A marker such as ``Emerge_MAGs_v4/`` is retained along with everything after
it, so the generated PowerShell scripts can resolve the path from the mapped repository root.
"""

import argparse
import glob
import os
import sys


def fix_manifest(path, markers):
    with open(path) as f:
        lines = f.readlines()

    changed = False
    for i, line in enumerate(lines):
        if not line.startswith("FASTA\t"):
            continue
        value = line[len("FASTA\t"):].rstrip("\n")
        for marker in markers:
            idx = value.find(marker)
            if idx != -1:
                lines[i] = f"FASTA\t{value[idx:]}\n"
                changed = True
                break
        else:
            print(f"Warning: no marker found in FASTA path for {path}: {value}", file=sys.stderr)

    if changed:
        with open(path, "w") as f:
            f.writelines(lines)
    return changed


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest-dir", required=True)
    parser.add_argument("--marker", action="append", required=True,
                         help="Prefix marking the start of the repository-relative path. Repeatable.")
    args = parser.parse_args()

    manifest_paths = glob.glob(os.path.join(args.manifest_dir, "**", "*.manifest"), recursive=True)
    n_changed = sum(fix_manifest(p, args.marker) for p in manifest_paths)
    print(f"Rewrote FASTA path in {n_changed}/{len(manifest_paths)} manifest(s) under {args.manifest_dir}", file=sys.stderr)


if __name__ == "__main__":
    main()
