"""
Processing of Emerge MAGs

conda env create -f processing/emerge_mags.yml

snakemake \
  --snakefile processing/processing.smk \
  --software-deployment-method conda --cores 64
"""

import os
import polars as pl

METAPACKAGE = "/work/microbiome/db/singlem/S4.3.0.GTDB_r220.metapackage_20240523.smpkg.zb"
GTDBTK_MASH = "/work/microbiome/db/gtdb/gtdb_release220/mashdb.msh"
CHECKM2DB = "/work/microbiome/db/CheckM2_database"

#################################
### Load genomes and metadata ###
#################################
genomes = (
    pl.DataFrame(
        [os.path.join(r, f) for r,d,fs in os.walk(".") for f in fs if "genomes" in r],
        schema={"genome_path": str}
        )
    .filter(pl.col("genome_path").str.contains(r"\.fai$").not_())
    .with_columns(
        type = pl.col("genome_path").str.extract(r"\./([^/]+)/"),
        magset = pl.col("genome_path").str.extract(r"([^/]+)/genomes/"),
        genome = pl.col("genome_path").str.extract(r"genomes/([^/]+)\.[^\.]+$"),
        )
)

type_magsets = (
    genomes
    .unique(["type", "magset"])
    .select(type_magset = pl.concat_str(pl.col("type"), pl.lit("/"), pl.col("magset")))
    .sort("type_magset")
    .get_column("type_magset")
    .to_list()
)

provenance = (
    genomes
    .select("type", "magset")
    .unique()
    .with_columns(
        provenance_path = pl.concat_str(pl.col("type"), pl.lit("/"), pl.col("magset"), pl.lit("/provenance.tsv"))
        )
)
queries = []
for type_, magset, path in provenance.iter_rows():
    queries.append(
        pl.scan_csv(path, separator="\t")
        .with_columns(
            type = pl.lit(type_),
            magset = pl.lit(magset)
        )
    )
provenance = pl.concat(queries).collect()

if genomes.unique("genome").height != genomes.height:
    print(f"Some genome names are duplicated: {genomes.group_by('genome').count().filter(pl.col('count') > 1).get_column('genome').to_list()}")
    raise ValueError("Some genome names are duplicated")

missing_provenance = genomes.join(provenance, on="genome", how="anti")
if missing_provenance.height > 0:
    print(f"Some genomes are missing provenance information: {missing_provenance.get_column('genome').to_list()}")

    missing_provenance_paths = (
        missing_provenance
        .select(provenance_path = pl.concat_str(pl.col("type"), pl.lit("/"), pl.col("magset"), pl.lit("/provenance.tsv")))
        .unique()
        .get_column('provenance_path')
        .to_list()
    )
    raise ValueError(f"Some genomes are missing provenance information from: {missing_provenance_paths}")

####################
### Load samples ###
####################
# Symlink Emerge_reads into the mapping directory
samples = (
    pl.DataFrame(
        [os.path.join(r, f) for r,d,fs in os.walk("mapping/Emerge_reads") for f in fs if f.endswith("1.fq.gz")],
        schema={"forward_path": str}
        )
    .with_columns(
        reverse_path = pl.col("forward_path").str.replace(r"1\.fq\.gz$", "2.fq.gz"),
        SampleID__ = pl.col("forward_path").str.extract(r"([^/]+)\.1\.fq\.gz"),
        )
)

#################
### Functions ###
#################
def get_mem_mb(wildcards, threads):
    mem = 8 * 1000 * threads
    if mem == 512000:
        return 500000
    elif mem == 256000:
        return 250000
    else:
        return mem

def get_genomes(wildcards):
    return (
        genomes
        .filter(pl.col("type") == wildcards.type)
        .filter(pl.col("magset") == wildcards.magset)
        .sort("genome")
        .get_column("genome")
        .to_list()
    )

def get_genome_paths(wildcards):
    return (
        genomes
        .filter(pl.col("type") == wildcards.type)
        .filter(pl.col("magset") == wildcards.magset)
        .sort("genome")
        .get_column("genome_path")
        .to_list()
    )

def get_transcript_paths(wildcards):
    return (
        genomes
        .filter(pl.col("type") == wildcards.type)
        .filter(pl.col("magset") == wildcards.magset)
        .with_columns(transcript_path = pl.col("genome_path").str.replace("/genomes/", "/transcripts/"))
        .sort("genome")
        .get_column("transcript_path")
        .to_list()
    )

def get_genome_path(wildcards):
    return (
        genomes
        .filter(pl.col("genome") == wildcards.genome)
        .with_columns(genome_path = pl.col("genome_path").str.replace(r"^\./", ""))
        .get_column("genome_path")
        .to_list()[0]
    )

def get_protein_path(wildcards):
    return (
        genomes
        .filter(pl.col("genome") == wildcards.genome)
        .with_columns(protein_path = pl.col("genome_path").str.replace(r"^\./", "").str.replace("/genomes/", "/proteins/").str.replace(r"\.fna$", ".faa"))
        .get_column("protein_path")
        .to_list()[0]
    )

def get_rep_genomes(wildcards):
    return (
        pl.read_csv(
            checkpoints.genome_representatives.get(**wildcards).output[0],
            has_header=False,
            new_columns=["genome_path"]
            )
        .with_columns(genome = pl.col("genome_path").str.replace(r".*/", "").str.replace(r"\.fna$", ""))
        .sort("genome")
        .get_column("genome")
        .to_list()
    )

####################
### Global rules ###
####################
rule all:
    input:
        expand("{type_magset}/done/all_done", type_magset = type_magsets),
        "genome_quality_report.tsv",
        "genome_clusters_95.tsv",
        "genome_clusters_99.tsv",
        "genome_clusters_100.tsv",
        "genome_metadata.tsv",
        "genome_novelty.tsv",
        "genome_singlem.otu_table.tsv",
        "genome_mapping.tsv",
        "annotations/all_done",

rule compile_done:
    input:
        "{type}/{magset}/done/contigs.done",
        "{type}/{magset}/done/prodigal.done",
        "{type}/{magset}/done/checkm2.done",
        "{type}/{magset}/done/gtdbtk.done",
        "{type}/{magset}/genomes.otu_table.tsv",
    localrule: True
    output:
        done = "{type}/{magset}/done/all_done",
    shell:
        "touch {output.done}"

rule genome_quality_report:
    input:
        expand("{type_magset}/done/all_done", type_magset = type_magsets),
    output:
        "genome_quality_report.tsv",
    threads: 16
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    params:
        checkm = expand("{type_magset}/checkm2/quality_report.tsv", type_magset = type_magsets),
    run:
        queries = []
        for file in params.checkm:
            queries.append(pl.scan_csv(file, separator="\t"))

        (
            pl.concat(queries)
            .sink_csv(output[0], separator="\t")
        )

rule genome_list:
    input:
        expand("{type_magset}/done/all_done", type_magset = type_magsets),
    output:
        "genome_list.tsv",
    localrule: True
    run:
        (
            genomes
            .select("genome_path")
            .write_csv(output[0], separator="\t", include_header=False)
        )

rule genome_clusters:
    input:
        genomes = "genome_list.tsv",
        checkm = "genome_quality_report.tsv",
    output:
        "genome_clusters_{ani}.tsv",
    threads: 64
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    params:
        precluster_ani = 90,
        ani = "{ani}",
    log:
        "logs/genome_clusters_{ani}.log"
    conda:
        "envs/coverm.yml"
    shell:
      "coverm cluster "
      "--genome-fasta-list {input.genomes} "
      "--checkm2-quality-report {input.checkm} "
      "--precluster-ani {params.precluster_ani} "
      "--ani {params.ani} "
      "--output-cluster-definition {output} "
      "--threads {threads} "
      "&> {log} "

rule compile_rrna:
    input:
        lambda wildcards: expand("annotations/{genome}/rna/rrna.tsv", genome = get_rep_genomes(wildcards)),
    output:
        "genome_rrna.tsv",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 12*60*attempt,
    run:
        rrna_schema = {
            "genome": str,
            "seqname": str,
            "source": str,
            "feature": str,
            "start": str,
            "end": str,
            "score": str,
            "strand": str,
            "frame": str,
            "attribute": str,
        }

        queries = []
        for file in input:
            queries.append(pl.scan_csv(file, separator="\t", dtypes=rrna_schema))

        (
            pl.concat(queries)
            .sink_csv(output[0], separator="\t")
        )

rule compile_trna:
    input:
        lambda wildcards: expand("annotations/{genome}/rna/trna.tsv", genome = get_rep_genomes(wildcards)),
    output:
        "genome_trna.tsv",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 12*60*attempt,
    run:
        trna_schema = {
            "genome": str,
            "seqname": str,
            "tRNA_no": str,
            "begin": str,
            "end": str,
            "type": str,
            "codon": str,
            "intron_begin": str,
            "intron_end": str,
            "score": str,
            "note": str,
        }

        queries = []
        for file in input:
            queries.append(pl.scan_csv(file, separator="\t", dtypes=trna_schema))
        (
            pl.concat(queries)
            .sink_csv(output[0], separator="\t")
        )

rule genome_metadata:
    input:
        expand("{type_magset}/done/all_done", type_magset = type_magsets),
        checkm = "genome_quality_report.tsv",
        clusters_95 = "genome_clusters_95.tsv",
        clusters_99 = "genome_clusters_99.tsv",
        clusters_100 = "genome_clusters_100.tsv",
        rrna = "genome_rrna.tsv",
        trna = "genome_trna.tsv",
    output:
        "genome_metadata.tsv"
    threads: 16
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    params:
        gtdb_arc = expand("{type_magset}/gtdbtk/gtdbtk.ar53.summary.tsv", type_magset = type_magsets),
        gtdb_bac = expand("{type_magset}/gtdbtk/gtdbtk.bac120.summary.tsv", type_magset = type_magsets),
    run:
        checkm = (
            pl.read_csv(input.checkm, separator="\t")
            .select(
                genome = pl.col("Name"),
                completeness = pl.col("Completeness"),
                contamination = pl.col("Contamination"),
                CheckM2_translation_table = pl.col("Translation_Table_Used"),
                CheckM2_model = pl.col("Completeness_Model_Used"),
                CheckM2_notes = pl.col("Additional_Notes"),
                coding_density = pl.col("Coding_Density"),
                contig_N50 = pl.col("Contig_N50"),
                average_gene_length = pl.col("Average_Gene_Length"),
                genome_size = pl.col("Genome_Size"),
                GC_content = pl.col("GC_Content"),
                total_coding_sequences = pl.col("Total_Coding_Sequences"),
                total_contigs = pl.col("Total_Contigs"),
                max_contig_length = pl.col("Max_Contig_Length"),
                )
        )

        cluster_95 = (
            pl.read_csv(input.clusters_95, separator="\t", has_header=False, new_columns=["representative_95ANI", "genome"])
            .with_columns(
                pl.col("genome").str.replace(r".*/", "").str.replace(r"\.fna$", ""),
                pl.col("representative_95ANI").str.replace(r".*/", "").str.replace(r"\.fna$", ""),
                )
        )

        cluster_99 = (
            pl.read_csv(input.clusters_99, separator="\t", has_header=False, new_columns=["representative_99ANI", "genome"])
            .with_columns(
                pl.col("genome").str.replace(r".*/", "").str.replace(r"\.fna$", ""),
                pl.col("representative_99ANI").str.replace(r".*/", "").str.replace(r"\.fna$", ""),
                )
        )

        cluster_100 = (
            pl.read_csv(input.clusters_100, separator="\t", has_header=False, new_columns=["representative_100ANI", "genome"])
            .with_columns(
                pl.col("genome").str.replace(r".*/", "").str.replace(r"\.fna$", ""),
                pl.col("representative_100ANI").str.replace(r".*/", "").str.replace(r"\.fna$", ""),
                )
        )

        gtdbtk_columns = {
            "user_genome": str,
            "classification": str,
            "fastani_reference": str,
            "fastani_reference_radius": str,
            "fastani_taxonomy": str,
            "fastani_ani": str,
            "fastani_af": str,
            "closest_placement_reference": str,
            "closest_placement_radius": str,
            "closest_placement_taxonomy": str,
            "closest_placement_ani": str,
            "closest_placement_af": str,
            "pplacer_taxonomy": str,
            "classification_method": str,
            "note": str,
            "other_related_references(genome_id,species_name,radius,ANI,AF)": str,
            "msa_percent": str,
            "translation_table": str,
            "red_value": str,
            "warnings": str,
        }

        queries = []
        for file in params.gtdb_arc:
            if os.path.exists(file):
                queries.append(pl.read_csv(file, separator="\t", null_values="N/A", dtypes=gtdbtk_columns))
        for file in params.gtdb_bac:
            if os.path.exists(file):
                queries.append(pl.read_csv(file, separator="\t", null_values="N/A", dtypes=gtdbtk_columns))

        gtdbtk = (
            pl.concat(queries)
            .select(
                genome = pl.col("user_genome"),
                taxonomy = pl.col("classification"),
                red_value = pl.col("red_value"),
                GTDBtk_translation_table = pl.col("translation_table"),
                GTDBtk_method = pl.col("classification_method"),
                GTDBtk_note = pl.col("note"),
                GTDBtk_warnings = pl.col("warnings"),
                )
        )

        rrna = (
            pl.read_csv(input.rrna, separator="\t")
            .with_columns(rrna = pl.col("attribute").str.extract(r"Name=(\d+S_rRNA)"))
            .filter(pl.col("rrna").is_in(["5S_rRNA", "16S_rRNA", "23S_rRNA"]))
            .group_by("genome", "rrna")
            .count()
            .vstack(
                pl.DataFrame({
                    "genome": ["dummy", "dummy", "dummy"],
                    "rrna": ["5S_rRNA", "16S_rRNA", "23S_rRNA"],
                    "count": [0, 0, 0],
                    })
                .with_columns(pl.col("count").cast(pl.UInt32))
                )
            .pivot(index="genome", columns="rrna", values="count", aggregate_function=None)
            .filter(pl.col("genome") != "dummy")
            .fill_null(0)
            .select(
                "genome",
                rRNA_5S = "5S_rRNA",
                rRNA_16S = "16S_rRNA",
                rRNA_23S = "23S_rRNA",
                )
        )

        trna_columns = {
            "genome": str,
            "seqname": str,
            "tRNA_no": str,
            "begin": str,
            "end": str,
            "type": str,
            "codon": str,
            "intron_begin": str,
            "intron_end": str,
            "score": str,
            "note": str,
        }

        common_trnas = [
            # Standard 20 amino acid tRNAs
            "Ala", "Arg", "Asn", "Asp", "Cys",
            "Gln", "Glu", "Gly", "His", "Ile",
            "Leu", "Lys", "Met", "Phe", "Pro",
            "Ser", "Thr", "Trp", "Tyr", "Val",
            # Suppressor tRNA (stop-codon recoding)
            # "Sup",
            # Selenocysteine tRNA
            # "SeC",
            # Initiator methionine tRNA
            # "iMet",
            # N-formylmethionine tRNA
            # "fMet",
            # Isoleucine AUA-codon tRNA
            # "Ile2",
            # Unknown tRNA
            # "Undet",
        ]

        trna = (
            pl.read_csv(input.trna, separator="\t", dtypes=trna_columns)
            .filter(pl.col("type").is_in(common_trnas))
            .group_by("genome", "type")
            .count()
            .group_by("genome")
            .count()
            .select("genome", tRNAs = "count")
        )

        (
            genomes
            .join(provenance, on=["type", "magset", "genome"])
            .join(checkm, on="genome")
            .join(cluster_95, on="genome")
            .join(cluster_99, on="genome")
            .join(cluster_100, on="genome")
            .join(gtdbtk, on="genome", how="left")
            .join(rrna, on="genome", how="left")
            .join(trna, on="genome", how="left")
            .with_columns(
                rRNA_5S = 
                    pl.when((pl.col("rRNA_5S").is_null()) & (pl.col("genome") == pl.col("representative_95ANI")))
                    .then(0)
                    .otherwise(pl.col("rRNA_5S")),
                rRNA_16S = 
                    pl.when((pl.col("rRNA_16S").is_null()) & (pl.col("genome") == pl.col("representative_95ANI")))
                    .then(0)
                    .otherwise(pl.col("rRNA_16S")),
                rRNA_23S =
                    pl.when((pl.col("rRNA_23S").is_null()) & (pl.col("genome") == pl.col("representative_95ANI")))
                    .then(0)
                    .otherwise(pl.col("rRNA_23S")),
                tRNAs = 
                    pl.when((pl.col("tRNAs").is_null()) & (pl.col("genome") == pl.col("representative_95ANI")))
                    .then(0)
                    .otherwise(pl.col("tRNAs")),
                )
            .with_columns(
                MIMAG_quality =
                    pl.when(pl.col("genome") != pl.col("representative_95ANI"))
                    .then(pl.lit(None))
                    .when((pl.col("completeness") < 50) | (pl.col("contamination") >= 10))
                    .then(pl.lit("Partial"))
                    .when((pl.col("completeness") <= 90) | (pl.col("contamination") >= 5))
                    .then(pl.lit("Medium quality"))
                    .when((pl.col("rRNA_5S") == 0) | (pl.col("rRNA_16S") == 0) | (pl.col("rRNA_23S") == 0) | (pl.col("tRNAs") < 18))
                    .then(pl.lit("Near complete"))
                    .otherwise(pl.lit("High quality")),
                protein_path = pl.concat_str(pl.col("type"), pl.lit("/"), pl.col("magset"), pl.lit("/proteins/"), pl.col("genome"), pl.lit(".faa")),
                transcripts_path = pl.concat_str(pl.col("type"), pl.lit("/"), pl.col("magset"), pl.lit("/transcripts/"), pl.col("genome"), pl.lit(".fna")),
                SingleM_otu_table_path = pl.concat_str(pl.col("type"), pl.lit("/"), pl.col("magset"), pl.lit("/singlem/"), pl.col("genome"), pl.lit(".otu_table.tsv")),
                )
            .sort(["type", "magset", "genome"])
            .write_csv(output[0], separator="\t")
        )

rule genome_novelty:
    input:
        "genome_metadata.tsv",
    output:
        "genome_novelty.tsv",
    threads: 16
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    run:
        unique_species = (
            pl.read_csv(input[0], separator="\t")
            .group_by("representative_95ANI", "type", "magset")
            .count()
            .group_by("representative_95ANI")
            .count()
            .filter(pl.col("count") == 1)
        )

        (
            pl.read_csv(input[0], separator="\t")
            .group_by("type", "magset")
            .agg(
                total_genomes = pl.col("genome").count(),
                representative_genomes = pl.col("genome").is_in(pl.col("representative_95ANI")).sum(),
                total_species = pl.col("representative_95ANI").unique().count(),
                unique_species = pl.col("representative_95ANI").unique().is_in(unique_species.get_column("representative_95ANI")).sum(),
            )
            .sort("unique_species", descending=True)
            .write_csv(output[0], separator="\t")
        )

rule genome_singlem:
    input:
        expand("{type_magset}/done/all_done", type_magset = type_magsets),
    output:
        "genome_singlem.otu_table.tsv",
    threads: 16
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    params:
        singlem = expand("{type_magset}/genomes.otu_table.tsv", type_magset = type_magsets),
    run:
        queries = []
        for file in params.singlem:
            queries.append(pl.scan_csv(file, separator="\t"))

        (
            pl.concat(queries)
            .sink_csv(output[0], separator="\t")
        )

######################
### Genome mapping ###
######################
checkpoint genome_representatives:
    input:
        "genome_clusters_95.tsv",
    output:
        "mapping/genome_representatives.tsv",
    threads: 16
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    run:
        (
            pl.read_csv(input[0], separator="\t", has_header=False, new_columns=["representative_95ANI", "genome"])
            .select(pl.col("representative_95ANI"))
            .unique()
            .write_csv(output[0], separator="\t", include_header=False)
        )

rule genome_mapping:
    input:
        "mapping/genome_representatives.tsv",
    output:
        "mapping/{sample}.tsv",
    threads: 20
    params:
        forward = lambda wildcards: samples.filter(pl.col("SampleID__") == wildcards.sample).get_column("forward_path").to_list()[0],
        reverse_ = lambda wildcards: samples.filter(pl.col("SampleID__") == wildcards.sample).get_column("reverse_path").to_list()[0],
        bam = "mapping/bam_cache",
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    group: "mapping"
    log:
        "logs/mapping/{sample}.log",
    conda:
        "envs/coverm.yml"
    shell:
        "coverm genome "
        "-1 {params.forward} "
        "-2 {params.reverse_} "
        "--genome-fasta-list {input} "
        "--methods trimmed_mean "
        "--bam-file-cache-directory {params.bam} "
        "-o {output} "
        "--threads {threads} "
        "&> {log} "

rule compile_genome_mapping:
    input:
        expand("mapping/{sample}.tsv", sample = samples.get_column("SampleID__").to_list()),
    output:
        "genome_mapping.tsv",
    threads: 16
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    run:
        (
            pl.concat([pl.read_csv(f"mapping/{s}.tsv", separator="\t", infer_schema_length=10000) for s in input[0]], how="align")
            .write_csv(output[0], separator="\t")
        )

#########################
### Genome annotation ###
#########################
rule dram:
    input:
        get_protein_path,
    output:
        directory("annotations/{genome}/dram"),
    threads: 10
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 12*60*attempt,
    log:
        "annotations/{genome}/dram.log"
    conda:
        "envs/dram.yml"
    shell:
        "DRAM.py annotate_genes "
        "-i {input} "
        "-o {output} "
        "--threads {threads} "
        "&> {log} "

rule dram_distill:
    input:
        "annotations/{genome}/dram",
    output:
        directory("annotations/{genome}/dram_distill"),
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 6*60*attempt,
    log:
        "annotations/{genome}/dram_distill.log"
    conda:
        "envs/dram.yml"
    shell:
        "DRAM.py distill "
        "-i {input}/annotations.tsv "
        "-o {output} "
        "&> {log} "

rule determine_genome_domain:
    input:
        expand("{type_magset}/done/all_done", type_magset = type_magsets),
    output:
        "annotations/{genome}/rna/domain.tsv",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 6*60*attempt,
    params:
        genome = "{genome}",
        gtdb_arc = expand("{type_magset}/gtdbtk/gtdbtk.ar53.summary.tsv", type_magset = type_magsets),
        gtdb_bac = expand("{type_magset}/gtdbtk/gtdbtk.bac120.summary.tsv", type_magset = type_magsets),
    run:
        # arc/bac for barrnap
        # -A/-B for tRNAscan
        gtdbtk_columns = {
            "user_genome": str,
            "classification": str,
            "fastani_reference": str,
            "fastani_reference_radius": str,
            "fastani_taxonomy": str,
            "fastani_ani": str,
            "fastani_af": str,
            "closest_placement_reference": str,
            "closest_placement_radius": str,
            "closest_placement_taxonomy": str,
            "closest_placement_ani": str,
            "closest_placement_af": str,
            "pplacer_taxonomy": str,
            "classification_method": str,
            "note": str,
            "other_related_references(genome_id,species_name,radius,ANI,AF)": str,
            "msa_percent": str,
            "translation_table": str,
            "red_value": str,
            "warnings": str,
        }

        queries = []
        for file in params.gtdb_arc:
            if os.path.exists(file):
                queries.append(
                    pl.read_csv(file, separator="\t", null_values="N/A", dtypes=gtdbtk_columns)
                    .select("user_genome", "classification")
                    )

        arc_genome = (
            pl.concat(queries)
            .filter(pl.col("user_genome") == params.genome)
            .filter(pl.col("classification").str.contains("d__Archaea"))
        )

        if arc_genome.height > 0:
            with open(output[0], "w") as f:
                f.write("arc\t-A\n")
        else:
            with open(output[0], "w") as f:
                f.write("bac\t-B\n")

rule run_barrnap:
    input:
        genome = get_genome_path,
        domain = "annotations/{genome}/rna/domain.tsv",
    output:
        "annotations/{genome}/rna/rrna.gff",
    threads: 4
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 12*60*attempt,
    log:
        "annotations/{genome}/barrnap.log",
    conda:
        "envs/barrnap.yml"
    shell:
        "barrnap "
        "--kingdom $(cut -f1 {input.domain}) "
        "--threads {threads} "
        "{input} "
        "> {output} "
        "2> {log} "

rule process_barrnap:
    input:
        "annotations/{genome}/rna/rrna.gff",
    output:
        "annotations/{genome}/rna/rrna.tsv",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 12*60*attempt,
    params:
        genome = "{genome}",
    run:
        gff_columns = ["seqname", "source", "feature", "start", "end", "score", "strand", "frame", "attribute"]
        gff_schema = {
            "seqname": str,
            "source": str,
            "feature": str,
            "start": str,
            "end": str,
            "score": str,
            "strand": str,
            "frame": str,
            "attribute": str,
        }

        skip = False
        with open(input[0]) as f:
            if f.read() == "##gff-version 3\n":
                skip = True

        if not skip:
            (
                pl.read_csv(input[0], has_header=False, comment_prefix="#", separator="\t", new_columns=gff_columns, dtypes=gff_schema)
                .with_columns(
                    genome = pl.lit(params.genome),
                    )
                .select(["genome"] + gff_columns)
                .write_csv(output[0], separator="\t")
            )
        else:
            with open(output[0], "w") as f:
                f.write("genome\t" + "\t".join(gff_columns) + "\n")

rule run_trnascan:
    input:
        genome = get_genome_path,
        domain = "annotations/{genome}/rna/domain.tsv",
    output:
        "annotations/{genome}/rna/trna.out",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        # Sometimes stalls and fill log file with garbage
        # A retry should fix this
        runtime = lambda wildcards, attempt: 6*60*attempt,
    log:
        "annotations/{genome}/trnascan.log",
    conda:
        "envs/trnascan.yml"
    shell:
        "tRNAscan-SE "
        "$(cut -f2 {input.domain}) "
        "-o {output} "
        "{input.genome} "
        "&> {log} "

rule process_trnascan:
    input:
        "annotations/{genome}/rna/trna.out",
    output:
        "annotations/{genome}/rna/trna.tsv",
    threads: 1
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 12*60*attempt,
    params:
        genome = "{genome}",
    run:
        out_columns = ["seqname", "tRNA_no", "begin", "end", "type", "codon", "intron_begin", "intron_end", "score", "note"]
        out_schema = {
            "seqname": str,
            "tRNA_no": str,
            "begin": str,
            "end": str,
            "type": str,
            "codon": str,
            "intron_begin": str,
            "intron_end": str,
            "score": str,
            "note": str,
        }

        skip = False
        with open(input[0]) as f:
            if f.read() == "":
                skip = True

        if not skip:
            (
                pl.read_csv(input[0], has_header=False, skip_rows=3, separator="\t", new_columns=out_columns, dtypes=out_schema)
                .with_columns(
                    genome = pl.lit(params.genome),
                    )
                .select(["genome"] + out_columns)
                .write_csv(output[0], separator="\t")
            )
        else:
            with open(output[0], "w") as f:
                f.write("genome\t" + "\t".join(out_columns) + "\n")

rule compile_annotations:
    input:
        lambda wildcards: expand("annotations/{genome}/dram_distill", genome = get_rep_genomes(wildcards)),
        lambda wildcards: expand("annotations/{genome}/rna/rrna.tsv", genome = get_rep_genomes(wildcards)),
        lambda wildcards: expand("annotations/{genome}/rna/trna.tsv", genome = get_rep_genomes(wildcards)),
    output:
        touch("annotations/all_done")
    localrule: True

####################
### MAGset rules ###
####################
rule rename_contigs:
    input:
        "{type}/{magset}/provenance.tsv",
    output:
        done = "{type}/{magset}/done/contigs.done",
    threads: 32
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    params:
        genomes = get_genomes,
        genome_paths = get_genome_paths,
    shell:
        "parallel -j {threads} "
        "sed -i \"'s/^>.*~/>/'\" {{2}} '&&' "
        "sed -i \"'s/^>/>{{1}}~/'\" {{2}} "
        "::: {params.genomes} "
        ":::+ {params.genome_paths} "
        "&& touch {output.done}"

rule prodigal:
    input:
        "{type}/{magset}/done/contigs.done",
    output:
        done = "{type}/{magset}/done/prodigal.done",
        proteins = directory("{type}/{magset}/proteins"),
        transcripts = directory("{type}/{magset}/transcripts"),
    threads: 32
    params:
        genomes = get_genomes,
        genome_paths = get_genome_paths,
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    conda:
        "envs/prodigal.yml"
    shell:
        "mkdir -p {output.proteins} "
        "&& mkdir -p {output.transcripts} "
        "&& mkdir -p {wildcards.type}/{wildcards.magset}/logs/prodigal "
        "&& parallel -j {threads} "
        "prodigal -i {{2}} -a {wildcards.type}/{wildcards.magset}/proteins/{{1}}.faa -d {wildcards.type}/{wildcards.magset}/transcripts/{{1}}.fna "
        "'&>' {wildcards.type}/{wildcards.magset}/logs/prodigal/{{1}}.log "
        "::: {params.genomes} "
        ":::+ {params.genome_paths} "
        "&& touch {output.done}"

rule checkm2:
    input:
        "{type}/{magset}/done/contigs.done",
    output:
        done = "{type}/{magset}/done/checkm2.done",
        dir = directory("{type}/{magset}/checkm2"),
    threads: 32
    params:
        db = CHECKM2DB,
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    conda:
        "envs/checkm2.yaml"
    log:
        "{type}/{magset}/logs/checkm2.log"
    shell:
        "CHECKM2DB={params.db}/uniref100.KO.1.dmnd "
        "checkm2 predict "
        "-i {wildcards.type}/{wildcards.magset}/genomes/ "
        "-x fna "
        "-o {output.dir} "
        "-t {threads} "
        "&> {log} "
        "&& touch {output.done}"

rule gtdbtk_batchfile:
    input:
        "{type}/{magset}/done/contigs.done",
    output:
        "{type}/{magset}/logs/genomes_batch.tsv",
    threads: 8
    localrule: True
    run:
        (
            genomes
            .filter(pl.col("type") == wildcards.type)
            .filter(pl.col("magset") == wildcards.magset)
            .select("genome_path", "genome")
            .write_csv(output[0], separator="\t", include_header=False)
        )

rule gtdbtk_classify:
    input:
        contigs = "{type}/{magset}/done/contigs.done",
        batch = "{type}/{magset}/logs/genomes_batch.tsv",
    output:
        done = "{type}/{magset}/done/gtdbtk.done",
        dir = directory("{type}/{magset}/gtdbtk"),
    threads: 64
    params:
        pplacer_threads = 32,
        mash = GTDBTK_MASH,
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    log:
        "{type}/{magset}/logs/gtdbtk_classify.log"
    conda:
        "envs/gtdbtk.yaml"
    shell:
        "gtdbtk classify_wf "
        "--mash_db {params.mash} "
        "--batchfile {input.batch} "
        "--pplacer_cpus {params.pplacer_threads} "
        "--out_dir {output.dir} "
        "--cpus {threads} "
        "&> {log} "
        "&& touch {output.done}"

rule singlem_pipe:
    input:
        "{type}/{magset}/transcripts",
    output:
        done = "{type}/{magset}/done/singlem.done",
        otu_tables = directory("{type}/{magset}/singlem"),
    threads: 32
    params:
        genomes = get_genomes,
        transcript_paths = get_transcript_paths,
        metapackage = METAPACKAGE,
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 48*60*attempt,
    conda:
        "envs/singlem.yml"
    shell:
        "mkdir -p {output.otu_tables} "
        "&& mkdir -p {wildcards.type}/{wildcards.magset}/logs/singlem "
        "&& parallel -j {threads} "
        "singlem pipe --forward {{2}} --otu-table {wildcards.type}/{wildcards.magset}/singlem/{{1}}.otu_table.tsv --metapackage {params.metapackage} "
        "'&>' {wildcards.type}/{wildcards.magset}/logs/singlem/{{1}}.log "
        "::: {params.genomes} "
        ":::+ {params.transcript_paths} "
        "&& touch {output.done}"

rule singlem_summarise:
    input:
        "{type}/{magset}/singlem",
    output:
        "{type}/{magset}/genomes.otu_table.tsv",
    params:
        metapackage = METAPACKAGE,
    threads: 16
    resources:
        mem_mb=get_mem_mb,
        runtime = lambda wildcards, attempt: 24*60*attempt,
    conda:
        "envs/singlem.yml"
    log:
        "{type}/{magset}/logs/singlem_summarise.log"
    shell:
        "singlem summarise "
        "--input-otu-tables {input}/*.otu_table.tsv "
        "--output-otu-table {output} "
        "--exclude-off-target-hits "
        "--metapackage {params.metapackage} "
        "&> {log}"
