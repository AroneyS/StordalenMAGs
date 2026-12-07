"""
ENA genome (MAG) submission pipeline for Emerge_MAGs_v4 (prokaryote MAGs, genome submission only).

Adapted from DeepOceanGenomes/processing/ena_submission.smk (CheckM2 + GTDB, GTDB -> NCBI majority
vote) and DeepOceanEukaryotes/processing/ena_submission.smk (Stordalen local sample IDs resolved to
SRA runs; genomes using unsubmitted samples skipped). Reads are already on SRA (metaG only), so no
assembly submission. webin-cli is never run here: manifests and PowerShell scripts are generated for
the rVDI.

Run from the Emerge_MAGs_v4 root:

pixi run snakemake \
  --snakefile processing/ena_submission.smk \
  --cores 16 --local-cores 1 --retries 3 \
  --rerun-triggers mtime --profile aqua

Before running:
  - ena_submission/unresolved_samples.tsv must be empty (extend
    ena_submission/stordalen_mire_sra_accession_check.tsv; processing/build_sra_crosswalk.py).
  - Set ENA_GENOME_PROJECT (placeholder now) and fill genome_sets.tsv / software_versions.tsv.
  - Keep ENA_TEST_MODE = True until a test submission has been validated.
"""

import os
import polars as pl

GENOME_METADATA = "genome_metadata.tsv"
GENOME_SETS = "genome_sets.tsv"
SOFTWARE_VERSIONS = "software_versions.tsv"

# NCBI lineages use GTDB R232: GTDB-Tk R232 was run on the 7,402 species representatives (upstream
# gtdbtk_r232.*.summary.tsv); other genomes inherit their 95% ANI representative's lineage.
GTDB_ARC_METADATA = "/work/microbiome/db/gtdb/gtdb_release232/ar53_metadata_r232.tsv.gz"
GTDB_BAC_METADATA = "/work/microbiome/db/gtdb/gtdb_release232/bac120_metadata_r232.tsv.gz"
GTDBTK_R232_ARC = "gtdbtk_r232.ar53.summary.tsv"
GTDBTK_R232_BAC = "gtdbtk_r232.bac120.summary.tsv"
# Genomes already in Emerge_MAGs_v2 (reads and genomes published earlier): not submitted again
EXCLUDE_GENOMES = "ena_submission/emerge_mags_v2_genomes.tsv"

# Shared sample-level inputs from the Bin Chicken SRA sample pool (as in the DeepOcean pipelines)
SAMPLE_METADATA_DIR = "/work/microbiome/msingle/mess/198_R226_renew_mach2/processing_20250409/metadata_chunks"
SAMPLE_PARSED_METADATA = "/work/microbiome/msingle/mess/198_R226_renew_mach2/processing_20250409/parsed_metadata.tsv"
MANUAL_GROUPINGS = "/work/microbiome/ibis/deep_ocean/inputs/manual_groupings.tsv"
MANUAL_METADATA = "/work/microbiome/ibis/deep_ocean/inputs/manual_metadata.tsv"
MANUAL_TAXONOMY = "/work/microbiome/ibis/deep_ocean/inputs/manual_taxonomy.tsv"
MANUAL_SAMPLE_TAXONOMY = "/work/microbiome/ibis/deep_ocean/inputs/manual_sample_taxonomy.tsv"
NCBI_TAXONOMY_INPUT = "/work/microbiome/ibis/deep_ocean/inputs/ncbi_taxonomy.tsv"

# Stordalen: local_sample_id -> run_accession, run -> environment, and samples with no public reads
# (AdditionalAutochamber SHR samples, assumed unsubmitted; genomes using them are skipped).
SRA_ACCESSION_CHECK = "ena_submission/stordalen_mire_sra_accession_check.tsv"
STORDALEN_METADATA = "ena_submission/stordalen_mire_metadata.tsv"
UNSUBMITTED_SAMPLES = "ena_submission/stordalen_mire_not_yet_uploaded.tsv"

ENA_GENOME_PROJECT = "PRJEB131579"
ENA_CENTRE_NAME = "CMR"
GENOME_CHUNK_SIZE = 1000
# False: all genomes not in Emerge_MAGs_v2 (143,278 before skips); True: only 95% ANI representatives
REPRESENTATIVES_ONLY = False

# Keep True (test server) until a test submission has been validated, then flip to False and re-run
# genome_upload_manifests/generate_genome_submission_scripts.
ENA_TEST_MODE = True

# rVDI paths: Emerge_MAGs_v4 resolves to /work/microbiome/abisko/groopm/60_Emerge_MAGs_v4
REPO_NAME = "60_Emerge_MAGs_v4"
RVDI_REPO_ROOT_WINDOWS = r"W:\microbiome\abisko\groopm"
WEBIN_CLI_JAR = r"C:\Users\aroneys\Downloads\webin-cli-11.0.0.jar"


def get_mem_mb(wildcards, threads):
    mem = 8 * 1000 * threads
    if mem == 512000:
        return 500000
    elif mem == 256000:
        return 250000
    else:
        return mem


rule all:
    input:
        "ena_submission/done/genome_manifests_done",

#---------------------------------------------------------------------------------------------------
### Prepare ENA metadata
#---------------------------------------------------------------------------------------------------
rule gtdbtk_r232_classify_dir:
    """Lay out the upstream R232 summaries as the classify directory the majority vote expects.

    Representatives with no R232 species call (empty s__, i.e. novel species) are dropped:
    gtdb_to_ncbi_majority_vote.py raises KeyError 's__' on them. prepare_ena_metadata.py falls
    back to their full R232 GTDB lineage instead.
    """
    input:
        arc = GTDBTK_R232_ARC,
        bac = GTDBTK_R232_BAC,
    output:
        arc = "ena_submission/gtdbtk_classify/classify/gtdbtk.ar53.summary.tsv",
        bac = "ena_submission/gtdbtk_classify/classify/gtdbtk.bac120.summary.tsv",
    threads: 1
    localrule: True
    shell:
        r"""awk -F'\t' 'NR==1 || $2 !~ /;s__$/' {input.arc} > {output.arc} && """
        r"""awk -F'\t' 'NR==1 || $2 !~ /;s__$/' {input.bac} > {output.bac}"""

rule gtdb_to_ncbi_majority_vote:
    input:
        arc = "ena_submission/gtdbtk_classify/classify/gtdbtk.ar53.summary.tsv",
        bac = "ena_submission/gtdbtk_classify/classify/gtdbtk.bac120.summary.tsv",
        ar53_meta = GTDB_ARC_METADATA,
        bac120_meta = GTDB_BAC_METADATA,
    params:
        classify_dir = "ena_submission/gtdbtk_classify",
    output:
        "ena_submission/majority_vote_taxonomy.tsv",
    threads: 1
    resources:
        mem_mb = get_mem_mb,
        runtime = "4h",
    log:
        "ena_submission/logs/majority_vote_taxonomy.log",
    shell:
        "pixi run -e gtdbtk "
        "gtdb_to_ncbi_majority_vote.py "
        "--gtdbtk_output_dir {params.classify_dir} "
        "--ar53_metadata_file {input.ar53_meta} "
        "--bac120_metadata_file {input.bac120_meta} "
        "--output_file {output} "
        "&> {log}"

rule prepare_genome_uploader_metadata:
    input:
        meta = GENOME_METADATA,
        genome_sets = GENOME_SETS,
        software_versions = SOFTWARE_VERSIONS,
        majority_vote = "ena_submission/majority_vote_taxonomy.tsv",
        gtdbtk_arc = GTDBTK_R232_ARC,
        gtdbtk_bac = GTDBTK_R232_BAC,
        manual_groupings = MANUAL_GROUPINGS,
        manual_metadata = MANUAL_METADATA,
        manual_taxonomy = MANUAL_TAXONOMY,
        manual_sample_taxonomy = MANUAL_SAMPLE_TAXONOMY,
        ncbi_taxonomy = NCBI_TAXONOMY_INPUT,
        sra_accession_check = SRA_ACCESSION_CHECK,
        extra_metadata = STORDALEN_METADATA,
        unsubmitted = UNSUBMITTED_SAMPLES,
        exclude = EXCLUDE_GENOMES,
    params:
        script = "processing/prepare_ena_metadata.py",
        metadata_dir = SAMPLE_METADATA_DIR,
        parsed_metadata = SAMPLE_PARSED_METADATA,
        reps_flag = "--representatives-only" if REPRESENTATIVES_ONLY else "",
        # side reports, deliberately not rule outputs: snakemake would delete them if the script
        # exits on unresolved samples, which is exactly when they are needed
        skipped = "ena_submission/skipped_genomes.tsv",
        unresolved = "ena_submission/unresolved_samples.tsv",
    output:
        "ena_submission/genome_uploader_metadata.tsv",
    threads: 4
    resources:
        mem_mb = get_mem_mb,
        runtime = "4h",
    log:
        "ena_submission/logs/prepare_genome_uploader_metadata.log",
    shell:
        "pixi run python {params.script} "
        "--genome-metadata {input.meta} "
        "--genome-sets {input.genome_sets} "
        "--software-versions {input.software_versions} "
        "--majority-vote {input.majority_vote} "
        "--gtdbtk-r232 {input.gtdbtk_arc} {input.gtdbtk_bac} "
        "--manual-groupings {input.manual_groupings} "
        "--manual-metadata {input.manual_metadata} "
        "--manual-taxonomy {input.manual_taxonomy} "
        "--manual-sample-taxonomy {input.manual_sample_taxonomy} "
        "--ncbi-taxonomy {input.ncbi_taxonomy} "
        "--sra-accession-check {input.sra_accession_check} "
        "--extra-metadata {input.extra_metadata} "
        "--unsubmitted-samples {input.unsubmitted} "
        "--exclude-genomes {input.exclude} "
        "--metadata-dir {params.metadata_dir} "
        "--parsed-metadata {params.parsed_metadata} "
        "--genome-root . "
        "{params.reps_flag} "
        "--skipped-output {params.skipped} "
        "--unresolved-output {params.unresolved} "
        "--output {output} "
        "&> {log}"

#---------------------------------------------------------------------------------------------------
### Genome (MAG) submission, chunked to <=1000 genomes per genome_upload call
#---------------------------------------------------------------------------------------------------
checkpoint split_genome_chunks:
    input:
        "ena_submission/genome_uploader_metadata.tsv",
    output:
        directory("ena_submission/genome_chunks"),
    params:
        chunk_size = GENOME_CHUNK_SIZE,
    threads: 1
    localrule: True
    log:
        "ena_submission/logs/split_genome_chunks.log",
    run:
        df = pl.read_csv(input[0], separator="\t")
        os.makedirs(output[0], exist_ok=True)
        n_chunks = max(1, -(-df.height // params.chunk_size))
        for i in range(n_chunks):
            chunk = df.slice(i * params.chunk_size, params.chunk_size)
            chunk.write_csv(os.path.join(output[0], f"chunk_{i:04d}.tsv"), separator="\t")
        with open(log[0], "w") as f:
            f.write(f"Split {df.height} genomes into {n_chunks} chunk(s) of <= {params.chunk_size}\n")

def get_genome_chunks(wildcards):
    chunk_dir = checkpoints.split_genome_chunks.get(**wildcards).output[0]
    chunks, = glob_wildcards(os.path.join(chunk_dir, "{chunk}.tsv"))
    return sorted(chunks)

rule genome_upload_manifests:
    """Create genome manifest files for one chunk of <=1000 genomes, for rVDI upload using genome-uploader."""
    input:
        "ena_submission/genome_chunks/{chunk}.tsv",
    output:
        directory("ena_submission/genome_manifests/{chunk}"),
    params:
        project = ENA_GENOME_PROJECT,
        centre_name = ENA_CENTRE_NAME,
        live_flag = "" if ENA_TEST_MODE else "--live",
        marker = REPO_NAME + "/",
    threads: 1
    localrule: True
    log:
        "ena_submission/logs/genome_upload_manifests_{chunk}.log",
    shell:
        "pixi run -e genome-uploader "
        "genome_upload "
        "-u {params.project} "
        "--genome_info {input} "
        "--mags --centre_name {params.centre_name} "
        "--out {output} "
        "--tpa "
        "{params.live_flag} "
        "&> {log} "
        "&& pixi run python processing/fix_manifest_fasta_paths.py "
        "--manifest-dir {output} "
        "--marker {params.marker} "
        "&>> {log} "
        "&& pixi run python processing/add_chromosome_lists.py "
        "--manifest-dir {output} "
        "&>> {log} "
        "&& pixi run python processing/replace_suppressed_runs.py "
        "--manifest-dir {output} "
        "&>> {log}"

rule all_genome_manifests:
    input:
        lambda wildcards: expand(
            "ena_submission/genome_manifests/{chunk}", chunk=get_genome_chunks(wildcards)
        ),
    output:
        touch("ena_submission/done/genome_manifests_done"),
    localrule: True

#---------------------------------------------------------------------------------------------------
### Manual submission scripts -- webin-cli itself is never run from this pipeline
#---------------------------------------------------------------------------------------------------
rule generate_genome_submission_scripts:
    """Build PowerShell webin-cli validate/submit scripts, 10 genome chunks per script.

    --assembly-manifest-dir/--assembly-repo-relative are required by the generator but there is no
    assembly submission here; they point at a directory that need not exist (an empty
    submit_assemblies.ps1 results).
    """
    input:
        "ena_submission/done/genome_manifests_done",
    output:
        directory("ena_submission/submission_scripts"),
    params:
        script = "processing/generate_submission_powershell.py",
        repo_root_windows = RVDI_REPO_ROOT_WINDOWS,
        webin_cli_jar = WEBIN_CLI_JAR,
        live_flag = "" if ENA_TEST_MODE else "--live",
        repo_name = REPO_NAME,
    threads: 1
    localrule: True
    log:
        "ena_submission/logs/generate_genome_submission_scripts.log",
    shell:
        "pixi run python {params.script} "
        "--assembly-manifest-dir ena_submission/no_assemblies "
        "--assembly-repo-relative {params.repo_name}/ena_submission/no_assemblies "
        "--genome-manifest-root ena_submission/genome_manifests "
        "--genome-repo-relative {params.repo_name}/ena_submission/genome_manifests "
        "--repo-root-windows \"{params.repo_root_windows}\" "
        "--webin-cli-jar \"{params.webin_cli_jar}\" "
        "{params.live_flag} "
        "--chunks-per-script 10 "
        "--output-dir {output} "
        "&> {log}"
