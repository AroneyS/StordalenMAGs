#!/usr/bin/env python3
"""Generate PowerShell scripts of webin-cli validate/submit commands for every prepared manifest.

Nothing in ena_submission.smk actually calls webin-cli -- ENA submission is a deliberate manual
step, run from rVDI where webin-cli/Java is available and the network path to ENA is reliable.
This script discovers every .manifest file the pipeline produced and emits the matching
`java -jar webin-cli.jar ... -validate` / `-submit` pair.

These scripts are not run automatically -- copy the output directory to rVDI (or open it there
directly over the same mapped drive) and run each one yourself once you're satisfied with
-validate output.
"""

import argparse
import glob
import os


HEADER_TEMPLATE = '''cd {repo_root}
Set-ExecutionPolicy -Scope Process -ExecutionPolicy Bypass
. "$HOME\\.env.ps1"

# {n} manifest(s), generated in {mode} mode

'''

COMMAND_TEMPLATE = '''# {label}
$manifestPath = "{manifest}"
$submittedMarker = "$manifestPath.submitted"
$genomeReceipt = Join-Path (Split-Path $manifestPath -Parent) ("genome\\" + [IO.Path]::GetFileNameWithoutExtension($manifestPath) + "\\submit\\receipt.xml")
if ((Test-Path $submittedMarker) -or (Test-Path $genomeReceipt)) {{
    Write-Host "SKIPPING ALREADY SUBMITTED: {label}"
}} else {{
    java -jar {webin_cli_jar} `
        -context={context} -manifest="$manifestPath" `
        -userName="$env:ENA_WEBIN" -passwordEnv=ENA_WEBIN_PASSWORD `
        -validate{test_flag}
    if ($LASTEXITCODE -ne 0) {{ Write-Host "VALIDATE FAILED: {label}"; exit 1 }}

    java -jar {webin_cli_jar} `
        -context={context} -manifest="$manifestPath" `
        -userName="$env:ENA_WEBIN" -passwordEnv=ENA_WEBIN_PASSWORD `
        -submit{test_flag}
    if ($LASTEXITCODE -ne 0) {{ Write-Host "SUBMIT FAILED: {label}"; exit 1 }}

    New-Item -ItemType File -Force -Path $submittedMarker | Out-Null
}}

'''


def to_windows_relpath(path):
    return path.replace("/", "\\")


def collect_assembly_manifests(manifest_dir, repo_relative_prefix):
    entries = []
    for path in sorted(glob.glob(os.path.join(manifest_dir, "*.manifest"))):
        rel = f"{repo_relative_prefix}/{os.path.basename(path)}"
        entries.append((os.path.basename(path), to_windows_relpath(rel)))
    return entries


def find_manifests(chunk_dir):
    """All .manifest files under chunk_dir, skipping webin-cli's per-genome output trees
    (manifests/genome/<name>/...), which hold thousands of directories once uploads start."""
    found = []
    for dirpath, dirnames, filenames in os.walk(chunk_dir):
        if os.path.basename(dirpath) == "manifests":
            dirnames[:] = [d for d in dirnames if d != "genome"]
        found.extend(os.path.join(dirpath, f) for f in filenames if f.endswith(".manifest"))
    return sorted(found)


def collect_genome_manifests_by_chunk(manifest_root, repo_relative_prefix, only=None):
    """{chunk_name: [(label, windows_relpath), ...]} for each immediate subdirectory of manifest_root
    (or just the chunk names in `only`)."""
    chunks = {}
    for chunk_name in sorted(only if only is not None else os.listdir(manifest_root)):
        chunk_dir = os.path.join(manifest_root, chunk_name)
        if not os.path.isdir(chunk_dir):
            continue
        entries = []
        for path in find_manifests(chunk_dir):
            rel_to_root = os.path.relpath(path, manifest_root)
            rel = f"{repo_relative_prefix}/{rel_to_root}"
            entries.append((os.path.basename(path), to_windows_relpath(rel)))
        chunks[chunk_name] = entries
    return chunks


def group_chunks(chunks, chunks_per_script):
    """Yield (first_chunk, last_chunk, entries) in manifest order."""
    chunk_items = list(chunks.items())
    for start in range(0, len(chunk_items), chunks_per_script):
        group = chunk_items[start:start + chunks_per_script]
        entries = [entry for _, chunk_entries in group for entry in chunk_entries]
        yield group[0][0], group[-1][0], entries


def select_named_chunks(chunks, chunk_names):
    """Return (first, last, entries) for exactly the named chunks, in the order given.

    Snakemake resolves a chunk set to its chunks from genome_chunk_order.txt and passes them in, so
    each set's script covers that set's chunks only. Selecting by position among whichever manifest
    directories exist (select_chunk_set) gave later sets the wrong, overlapping chunks.
    """
    missing = [name for name in chunk_names if not chunks.get(name)]
    if missing:
        raise ValueError(f"no manifests found for chunk(s): {', '.join(missing)}")
    entries = [entry for name in chunk_names for entry in chunks[name]]
    return chunk_names[0], chunk_names[-1], entries


def select_chunk_set(chunks, chunk_set):
    """Return one requested numeric chunk set, such as ``0000_0009``."""
    try:
        first, last = (int(value) for value in chunk_set.split("_", 1))
    except ValueError as error:
        raise ValueError("chunk set must have the form NNNN_NNNN") from error
    chunk_items = list(chunks.items())
    if first < 0 or last < first or last >= len(chunk_items):
        raise ValueError(f"chunk set {chunk_set} is outside the available chunks")
    selected = chunk_items[first:last + 1]
    entries = [entry for _, chunk_entries in selected for entry in chunk_entries]
    return selected[0][0], selected[-1][0], entries


def write_script(path, entries, webin_cli_jar, repo_root, mode, live):
    test_flag = "" if live else " -test"
    with open(path, "w", newline="\r\n") as f:
        f.write(HEADER_TEMPLATE.format(repo_root=repo_root, n=len(entries), mode=mode))
        for label, manifest in entries:
            f.write(COMMAND_TEMPLATE.format(
                label=label, webin_cli_jar=webin_cli_jar, context="genome",
                manifest=manifest, test_flag=test_flag,
            ))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly-manifest-dir", required=True)
    parser.add_argument("--assembly-repo-relative", required=True)
    parser.add_argument("--genome-manifest-root", required=True)
    parser.add_argument("--genome-repo-relative", required=True)
    parser.add_argument("--webin-cli-jar", default=r"C:\Users\aroneys\Downloads\webin-cli-11.0.0.jar",
                         help="Edit this if your webin-cli jar lives/named differently.")
    parser.add_argument("--repo-root-windows", default=r"W:\microbiome\binchicken")
    parser.add_argument("--chunks-per-script", type=int, default=10,
                        help="Number of genome chunks per PowerShell script (default: 10).")
    parser.add_argument("--assemblies-only", action="store_true",
                        help="Write only submit_assemblies.ps1.")
    parser.add_argument("--genome-chunk-set",
                        help="Write only one genome script, using a set such as 0000_0009.")
    parser.add_argument("--genome-chunks", nargs="+",
                        help="With --genome-chunk-set: the chunk manifest directories (or names) in "
                             "that set, in order. Without it, the set is taken by position among the "
                             "existing manifest directories, which is only correct once all exist.")
    parser.add_argument("--live", action="store_true", help="Omit -test (submit to ENA production).")
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args()

    if args.chunks_per_script < 1:
        parser.error("--chunks-per-script must be at least 1")

    os.makedirs(args.output_dir, exist_ok=True)
    mode = "LIVE" if args.live else "TEST"

    if args.assemblies_only and args.genome_chunk_set:
        parser.error("--assemblies-only and --genome-chunk-set cannot be combined")

    if not args.genome_chunk_set:
        assembly_manifests = collect_assembly_manifests(args.assembly_manifest_dir, args.assembly_repo_relative)
        assembly_script = os.path.join(args.output_dir, "submit_assemblies.ps1")
        write_script(assembly_script, assembly_manifests, args.webin_cli_jar, args.repo_root_windows, mode, args.live)
        print(f"Wrote {len(assembly_manifests)} assembly manifest command(s) to {assembly_script}")
        # NOTE: assembly-uploader's manifests use the "genome" webin-cli context too.

    if args.assemblies_only:
        return

    chunk_names = [os.path.basename(os.path.normpath(c)) for c in args.genome_chunks or []]
    genome_chunks = collect_genome_manifests_by_chunk(
        args.genome_manifest_root, args.genome_repo_relative, only=chunk_names or None
    )
    if args.genome_chunk_set:
        if chunk_names:
            first_chunk, last_chunk, entries = select_named_chunks(genome_chunks, chunk_names)
        else:
            first_chunk, last_chunk, entries = select_chunk_set(genome_chunks, args.genome_chunk_set)
        chunk_script = os.path.join(
            args.output_dir, f"submit_genomes_{args.genome_chunk_set}.ps1"
        )
        write_script(chunk_script, entries, args.webin_cli_jar, args.repo_root_windows, mode, args.live)
        print(
            f"Wrote {len(entries)} genome manifest command(s) for chunks "
            f"{first_chunk}..{last_chunk} to {chunk_script}"
        )
        return

    for first_chunk, last_chunk, entries in group_chunks(genome_chunks, args.chunks_per_script):
        chunk_script = os.path.join(
            args.output_dir, f"submit_genomes_{first_chunk}_{last_chunk}.ps1"
        )
        write_script(chunk_script, entries, args.webin_cli_jar, args.repo_root_windows, mode, args.live)
        print(
            f"Wrote {len(entries)} genome manifest command(s) for chunks "
            f"{first_chunk}..{last_chunk} to {chunk_script}"
        )


if __name__ == "__main__":
    main()
