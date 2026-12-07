"""
Taxonomy naming of the Emerge_MAGs_v4 species reps that are novel against GlobDB, in one
tree per domain with GlobDB r232 and NEST (DeepOceanGenomes new species). Follows
DeepOceanGenomes/processing/taxonomy_naming.smk.

Genomes: all GlobDB r232 genomes, all NEST species reps, and the 95%-ANI v4 reps without a
>= 95% ANI GlobDB hit (skani screen, project 25 `v4-globdb-naming`). Everything is
re-identified and re-aligned with the current GTDB-Tk and GTDB R232 (the existing GlobDB/NEST
alignments are GTDB-Tk 2.6.1 / R226). Rooting and decoration use GTDB R232 + GlobDB names +
NEST names (DeepOceanGenomes name_clades), so the only unnamed genomes, and so the only ones
named here, are the novel v4 reps. Clade and phylogenetic-diversity summaries are for v4 only.

Run from the Emerge_MAGs_v4 directory (outputs in taxonomy_naming/):

  pixi run snakemake \
    --snakefile processing/taxonomy_naming.smk \
    --cores 64 --local-cores 12 --retries 7 \
    --rerun-triggers mtime --profile aqua

Before running, once (needs internet, e.g. from the login node):
  pixi install -e fasttree && pixi run -e fasttree build   # only if processing/bin/FastTreeMP-checkpoint is missing
"""

import os
import polars as pl

BASE_DIR = os.getcwd()
V4_METADATA = "genome_metadata.tsv"
V4_CLASSIFICATION = ["gtdbtk_r232.ar53.summary.tsv", "gtdbtk_r232.bac120.summary.tsv"]
# skani search of the v4 reps vs GlobDB r232 (project 25 check v4-globdb-naming; not adopted)
GLOBDB_HITS = "/work/microbiome/abisko/aroneys/projects/25-Emerge-Ibis/results/checks/v4-globdb-naming/20261116/skani_full/best_hits.tsv"

NEST_REPS = "/work/microbiome/binchicken/DeepOceanGenomes/novel_species_representatives.tsv"
NEST_METADATA = "/work/microbiome/binchicken/DeepOceanGenomes/genome_metadata.tsv"
NEST_TAX = "/work/microbiome/binchicken/DeepOceanGenomes/taxonomy_naming/{domain}/name_clades/genome_taxonomy.tsv"
GLOBDB_FASTA_PATHS = "/work/microbiome/ibis/public_genomes/globdb_r232/genome_fasta_paths_v4.tsv"
GLOBDB_DOMAINS = "/work/microbiome/ibis/public_genomes/globdb_r232/globdb_r232_domains_v4.tsv"
GLOBDB_TAX = "/work/microbiome/ibis/public_genomes/results/globdb_processing/20260513/{domain}/name_clades/genome_taxonomy.tsv"
GTDB_TAX = {
    "archaea": "/work/microbiome/msingle/mess/214_R232_renew/ar53_taxonomy_r232.tsv",
    "bacteria": "/work/microbiome/msingle/mess/214_R232_renew/bac120_taxonomy_r232.tsv",
}
GTDB_RED = {
    "archaea": [0.2859284763413424, 0.42852344844350987, 0.5692329378979698, 0.758762614031466, 0.9250910192387802],
    "bacteria": [0.3399759686386926, 0.4764466993167481, 0.6467334973890564, 0.7972969419385083, 0.9438360803986985],
}
MARKER = {"archaea": "ar53", "bacteria": "bac120"}
DOMAINS = ["archaea", "bacteria"]

################
### Functions ###
################
def get_mem_mb(wildcards, threads):
    mem = 8 * 1000 * threads
    if mem == 512000:
        return 500000
    elif mem == 256000:
        return 250000
    else:
        return mem

####################
### Global rules ###
####################
rule all:
    input:
        expand("taxonomy_naming/{domain}/name_clades", domain=DOMAINS),
        "taxonomy_naming/clade_summary.tsv",
        expand("taxonomy_naming/{domain}/phylogenetic_analysis/phylogenetic_growth_summary.tsv", domain=DOMAINS),
        "taxonomy_naming/versions.tsv",

rule genome_batch:
    input:
        v4_metadata = V4_METADATA,
        v4_classification = V4_CLASSIFICATION,
        hits = GLOBDB_HITS,
        globdb_paths = GLOBDB_FASTA_PATHS,
        globdb_domains = GLOBDB_DOMAINS,
        nest_reps = NEST_REPS,
        nest_metadata = NEST_METADATA,
    output:
        "taxonomy_naming/{domain}/genome_batch.tsv",
    threads: 1
    localrule: True
    params:
        script = "processing/taxonomy_naming_inputs.py",
        base_dir = BASE_DIR,
    log:
        "taxonomy_naming/{domain}/logs/genome_batch.log"
    shell:
        "pixi run python {params.script} --v4-metadata {input.v4_metadata} "
        "--globdb-hits {input.hits} --base-dir {params.base_dir} --output {output} "
        "batch --domain {wildcards.domain} --v4-classification {input.v4_classification} "
        "--globdb-fasta-paths {input.globdb_paths} --globdb-domains {input.globdb_domains} "
        "--nest-reps {input.nest_reps} --nest-metadata {input.nest_metadata} &> {log}"

rule name_clades_metadata:
    input:
        v4_metadata = V4_METADATA,
        hits = GLOBDB_HITS,
    output:
        "taxonomy_naming/name_clades_metadata.tsv",
    threads: 1
    localrule: True
    params:
        script = "processing/taxonomy_naming_inputs.py",
        base_dir = BASE_DIR,
    log:
        "taxonomy_naming/logs/name_clades_metadata.log"
    shell:
        "pixi run python {params.script} --v4-metadata {input.v4_metadata} "
        "--globdb-hits {input.hits} --base-dir {params.base_dir} --output {output} "
        "metadata &> {log}"

rule gtdbtk_identify:
    input:
        genomes = "taxonomy_naming/{domain}/genome_batch.tsv",
    output:
        directory("taxonomy_naming/{domain}/gtdbtk_identify"),
    threads: 64
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    benchmark:
        "taxonomy_naming/{domain}/gtdbtk_identify/benchmark.txt"
    log:
        "taxonomy_naming/{domain}/logs/gtdbtk_identify.log"
    shell:
        "pixi run --frozen -e gtdbtk gtdbtk identify "
        "--batchfile {input} --out_dir {output} --cpus {threads} &> {log}"

rule gtdbtk_align:
    input:
        identify = "taxonomy_naming/{domain}/gtdbtk_identify",
    output:
        directory("taxonomy_naming/{domain}/gtdbtk_align"),
    threads: 64
    resources:
        mem_mb = lambda wildcards, threads: get_mem_mb(wildcards, threads) if wildcards.domain == "archaea" else 768000,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    benchmark:
        "taxonomy_naming/{domain}/gtdbtk_align/benchmark.txt"
    log:
        "taxonomy_naming/{domain}/logs/gtdbtk_align.log"
    shell:
        "pixi run --frozen -e gtdbtk gtdbtk align --skip_gtdb_refs "
        "--identify_dir {input.identify} --out_dir {output} --cpus {threads} &> {log}"

rule gtdbtk_infer:
    input:
        align = "taxonomy_naming/{domain}/gtdbtk_align",
    output:
        directory("taxonomy_naming/{domain}/gtdbtk_infer"),
    threads: 32
    resources:
        mem_mb = lambda wildcards, threads: get_mem_mb(wildcards, threads) * 2,
        runtime = lambda wildcards, attempt: 48*60*attempt,
        checkpoint_flag = lambda wildcards, attempt: "-checkpoint" if attempt == 1 else "-restart",
    benchmark:
        "taxonomy_naming/{domain}/gtdbtk_infer/benchmark.txt"
    params:
        msa = lambda wildcards: f"gtdbtk.{MARKER[wildcards.domain]}.user_msa.fasta.gz",
        work = "taxonomy_naming/{domain}/gtdbtk_infer_work",
        fasttree = "processing/bin/FastTreeMP-checkpoint",
    log:
        "taxonomy_naming/{domain}/logs/gtdbtk_infer.log"
    shell:
        "mkdir -p {params.work} && "
        "if [ ! -f {params.work}/msa.fasta ]; then "
        "  zcat {input.align}/align/{params.msa} > {params.work}/msa.fasta.tmp && "
        "  mv {params.work}/msa.fasta.tmp {params.work}/msa.fasta; "
        "fi && "
        "OMP_NUM_THREADS={threads} {params.fasttree} -wag "
        "-log {params.work}/gtdbtk.tree.log "
        "{resources.checkpoint_flag} {params.work}/fasttree.ckpt "
        "{params.work}/msa.fasta "
        "> {params.work}/gtdbtk.unrooted.tree 2> {log} && "
        "mkdir -p {output} && "
        "cp {params.work}/gtdbtk.unrooted.tree {output}/gtdbtk.unrooted.tree"

rule preprocess_taxonomy:
    # GTDB R232 + GlobDB names + NEST names: only novel v4 reps are left unnamed
    output:
        "taxonomy_naming/{domain}/gtdb_taxonomy.tsv",
    threads: 1
    localrule: True
    params:
        gtdb = lambda wildcards: GTDB_TAX[wildcards.domain],
        globdb = lambda wildcards: GLOBDB_TAX.format(domain=wildcards.domain),
        nest = lambda wildcards: NEST_TAX.format(domain=wildcards.domain),
    run:
        (
            pl.concat([
                pl.read_csv(params.gtdb, separator="\t", has_header=False, new_columns=["genome", "taxonomy"])
                    .with_columns(pl.col("genome").str.extract(r"(GC[AF]_\d+)")),
                pl.read_csv(params.globdb, separator="\t"),
                pl.read_csv(params.nest, separator="\t"),
            ])
            .unique(subset="genome", keep="first")
            .write_csv(output[0], separator="\t", include_header=False)
        )

rule gtdbtk_root:
    input:
        infer = "taxonomy_naming/{domain}/gtdbtk_infer",
        tax = "taxonomy_naming/{domain}/gtdb_taxonomy.tsv",
    output:
        directory("taxonomy_naming/{domain}/gtdbtk_root"),
    threads: 8
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    params:
        outgroup = lambda wildcards: "p__Altiarchaeota" if wildcards.domain == "archaea" else "p__Fusobacteriota",
    benchmark:
        "taxonomy_naming/{domain}/gtdbtk_root/benchmark.txt"
    log:
        "taxonomy_naming/{domain}/logs/gtdbtk_root.log"
    shell:
        "pixi run --frozen -e gtdbtk gtdbtk root "
        "--input_tree {input.infer}/gtdbtk.unrooted.tree --outgroup_taxon {params.outgroup} "
        "--custom_taxonomy_file {input.tax} --output_tree {output}/gtdbtk.rooted.tree &> {log}"

rule gtdbtk_decorate:
    input:
        root = "taxonomy_naming/{domain}/gtdbtk_root",
        tax = "taxonomy_naming/{domain}/gtdb_taxonomy.tsv",
    output:
        directory("taxonomy_naming/{domain}/gtdbtk_decorate"),
    threads: 1
    resources:
        mem_mb = lambda wildcards, attempt: 8 * 1000 * 16,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    benchmark:
        "taxonomy_naming/{domain}/gtdbtk_decorate/benchmark.txt"
    log:
        "taxonomy_naming/{domain}/logs/gtdbtk_decorate.log"
    shell:
        "pixi run --frozen -e gtdbtk gtdbtk decorate "
        "--input_tree {input.root}/gtdbtk.rooted.tree --custom_taxonomy_file {input.tax} "
        "--output_tree {output}/gtdbtk.decorated.tree &> {log}"

rule phylorank_red:
    input:
        tree = "taxonomy_naming/{domain}/gtdbtk_decorate",
        tax = "taxonomy_naming/{domain}/gtdb_taxonomy.tsv",
    output:
        directory("taxonomy_naming/{domain}/phylorank"),
    threads: 64
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    benchmark:
        "taxonomy_naming/{domain}/phylorank/benchmark.txt"
    log:
        "taxonomy_naming/{domain}/logs/phylorank.log"
    shell:
        "pixi run --frozen -e phylorank phylorank outliers "
        "{input.tree}/gtdbtk.decorated.tree {input.tax} {output} &> {log}"

rule tree2tbl:
    input:
        dir = "taxonomy_naming/{domain}/phylorank",
        tax = "taxonomy_naming/{domain}/gtdb_taxonomy.tsv",
    output:
        "taxonomy_naming/{domain}/phylorank_tree.tsv",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    params:
        red_cutoffs = lambda wildcards: ",".join(str(i) for i in GTDB_RED[wildcards.domain]),
        script = "processing/tree2tbl.R",
    log:
        "taxonomy_naming/{domain}/logs/tree2tbl.log"
    shell:
        "pixi run --frozen -e r-treedataverse Rscript {params.script} "
        "--tree {input.dir}/gtdbtk.decorated.red_decorated.tree --tax {input.tax} "
        "--red-cutoffs {params.red_cutoffs} --output-tree {output} &> {log}"

rule name_clades:
    input:
        tree = "taxonomy_naming/{domain}/phylorank_tree.tsv",
        tax = "taxonomy_naming/{domain}/gtdb_taxonomy.tsv",
        metadata = "taxonomy_naming/name_clades_metadata.tsv",
    output:
        directory("taxonomy_naming/{domain}/name_clades"),
    threads: 32
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    params:
        script = "processing/name_clades.py",
        red_cutoffs = lambda wildcards: " ".join(str(r) for r in GTDB_RED[wildcards.domain]),
        domain = lambda wildcards: "d__Archaea" if wildcards.domain == "archaea" else "d__Bacteria",
    benchmark:
        "taxonomy_naming/{domain}/name_clades/benchmark.txt"
    log:
        "taxonomy_naming/{domain}/logs/name_clades.log"
    shell:
        "pixi run --frozen -e name-clades python {params.script} "
        "--tree-df {input.tree} --metadata {input.metadata} --gtdb {input.tax} "
        "--domain {params.domain} --red-cutoffs {params.red_cutoffs} --output {output} &> {log}"

rule clade_summary:
    # Named clades per rank (all are v4 reps: GTDB, GlobDB and NEST are already named)
    input:
        expand("taxonomy_naming/{domain}/name_clades", domain=DOMAINS),
    output:
        "taxonomy_naming/clade_summary.tsv",
    threads: 1
    localrule: True
    run:
        names = {"p": "phyla", "c": "classes", "o": "orders", "f": "families", "g": "genera", "s": "species"}
        clades = pl.concat([
            pl.read_csv(os.path.join(d, "node_names.tsv"), separator="\t")
                .with_columns(domain = pl.lit(d.split("/")[1]), rank = pl.col("clade").str.head(1))
            for d in input
        ])
        counts = clades.group_by("domain", "rank").len()
        (
            pl.DataFrame({"domain": [d for d in DOMAINS for _ in names], "rank": list(names) * len(DOMAINS)})
            .join(counts, on=["domain", "rank"], how="left")
            .with_columns(pl.col("len").fill_null(0), rank = pl.col("rank").replace(names))
            .pivot(on="rank", values="len", index="domain")
            .select("domain", *names.values())
            .write_csv(output[0], separator="\t")
        )

#################################
### Phylogenetic diversity gain ###
#################################
rule leaves:
    input:
        "taxonomy_naming/{domain}/gtdbtk_infer",
    output:
        temp("taxonomy_naming/{domain}/phylogenetic_analysis/leaves.txt"),
    threads: 1
    localrule: True
    shell:
        "grep -oE '[(,][^(),:]+:' {input}/gtdbtk.unrooted.tree | sed -E 's/^.//; s/:$//' | sort -u > {output}"

rule new_genomes:
    # novel v4 reps in the tree
    input:
        leaves = "taxonomy_naming/{domain}/phylogenetic_analysis/leaves.txt",
        meta = "taxonomy_naming/name_clades_metadata.tsv",
    output:
        "taxonomy_naming/{domain}/phylogenetic_analysis/new_genomes.tsv",
    threads: 1
    localrule: True
    shell:
        "tail -n +2 {input.meta} | cut -f1 | sort -u | comm -12 - {input.leaves} > {output}"

rule phylogenetic_diversity_clades:
    # In Taxa = novel v4 reps; Out Taxa = GlobDB + NEST + GTDB genomes in the tree
    input:
        tree = "taxonomy_naming/{domain}/gtdbtk_decorate",
        taxa = "taxonomy_naming/{domain}/phylogenetic_analysis/new_genomes.tsv",
    output:
        "taxonomy_naming/{domain}/phylogenetic_analysis/phylogenetic_diversity_clades.tsv",
    threads: 12
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    log:
        "taxonomy_naming/{domain}/logs/phylogenetic_diversity_clades.log"
    shell:
        "pixi run --frozen -e genometreetk genometreetk pd_clade "
        "{input.tree}/gtdbtk.decorated.tree {input.taxa} {output} &> {log}"

rule phylogenetic_growth_summary:
    input:
        "taxonomy_naming/{domain}/phylogenetic_analysis/phylogenetic_diversity_clades.tsv",
    output:
        "taxonomy_naming/{domain}/phylogenetic_analysis/phylogenetic_growth_summary.tsv",
    threads: 1
    localrule: True
    run:
        (
            pl.read_csv(input[0], separator="\t")
            .filter(pl.col("Clade").str.contains("d__|p__"))
            .select(
                clade = pl.when(pl.col("Clade").str.contains("d__"))
                    .then(pl.col("Clade").str.extract(r"(d__[^;]+)"))
                    .otherwise(pl.col("Clade").str.extract(r"(p__[^;]+)")),
                prior = pl.col("Out Taxa"),
                new = pl.col("In Taxa"),
                pg = pl.col("In Percent PG").round(1),
                sg = (pl.col("In Taxa") / pl.col("Out Taxa") * 100).round(1),
            )
            .sort(pl.col("clade").str.extract(r"^(.)"), "pg", descending=[False, True])
            .write_csv(output[0], separator="\t")
        )

rule versions:
    output:
        "taxonomy_naming/versions.tsv",
    threads: 1
    localrule: True
    shell:
        "( printf 'item\\tversion\\n'; "
        "printf 'gtdbtk\\t%s\\n' \"$(pixi run --frozen -e gtdbtk gtdbtk --version 2>&1 | grep -i 'gtdbtk: version')\"; "
        "printf 'gtdb_release\\t%s\\n' \"$(pixi run --frozen -e gtdbtk printenv GTDBTK_DATA_PATH)\"; "
        "printf 'FastTreeMP-checkpoint\\t%s\\n' \"$(processing/bin/FastTreeMP-checkpoint 2>&1 | head -1)\"; "
        "printf 'phylorank\\t%s\\n' \"$(pixi list --frozen -e phylorank --explicit 2>&1 | grep -i -m1 phylorank)\" ) > {output}"
