#!/usr/bin/env python3

"""
Author: Samuel Aroney
Inputs for processing/taxonomy_naming.smk (Emerge_MAGs_v4 species reps novel against GlobDB,
placed in one tree with GlobDB r232 + NEST/DeepOceanGenomes).

batch:    GTDB-Tk batch file (fasta, genome ID) for one domain: all GlobDB genomes, all NEST
          species reps and the v4 species reps with no >= 95% ANI GlobDB hit (skani screen).
          Domains: GlobDB domains file; NEST DeepOceanGenomes genome_metadata taxonomy; v4
          GTDB-Tk R232 classification. _euk genomes and unclassified genomes are dropped.
metadata: name_clades metadata (Name, Completeness, Contamination) for those v4 reps, used to
          rank genomes (completeness - 5 * contamination) when naming.
"""

import sys
import argparse
import logging
import polars as pl

SAME_SPECIES = ">= 95% (same species)"
GLOBDB_EXCLUDE = ["SPIREOTU_00497962"]  # as in DeepOceanGenomes


def genome_id(expr: pl.Expr) -> pl.Expr:
    return expr.str.extract(r"([^/]+?)\.(?:fna|fa|fasta)(?:\.gz)?$")


def domain_from_text(expr: pl.Expr) -> pl.Expr:
    return (
        pl.when(expr.str.contains("Archaea")).then(pl.lit("archaea"))
        .when(expr.str.contains("Bacteria")).then(pl.lit("bacteria"))
        .otherwise(pl.lit("unknown"))
    )


def v4_novel_reps(meta: pl.DataFrame, hits: pl.DataFrame) -> pl.DataFrame:
    """meta: genome, genome_path, representative_95ANI, completeness, contamination (all MAGs);
    hits: query, ani_class (skani vs GlobDB). Returns the 95%-ANI reps (no _euk) whose best
    GlobDB hit is not >= 95% ANI (including no hit), with genome_path, completeness, contamination."""
    same = hits.filter(pl.col("ani_class") == SAME_SPECIES).select(genome = "query")
    return (
        meta
        .filter(pl.col("genome") == pl.col("representative_95ANI"))
        .filter(~pl.col("genome").str.ends_with("_euk"))
        .join(same, on="genome", how="anti")
        .select("genome", "genome_path", "completeness", "contamination")
    )


def pipeline(domain: str, v4_reps: pl.DataFrame, v4_classification: pl.DataFrame,
             globdb: pl.DataFrame, nest_reps: pl.DataFrame, nest_meta: pl.DataFrame) -> pl.DataFrame:
    """v4_reps: genome, fasta; v4_classification: user_genome, classification;
    globdb: ID, fasta, domain_text; nest_reps: fasta; nest_meta: genome, taxonomy.
    Returns fasta, genome for the given domain ('archaea'/'bacteria') across the three sets."""
    v4 = (
        v4_reps
        .join(v4_classification.select(genome = "user_genome", d = domain_from_text(pl.col("classification"))), on="genome")
        .filter(pl.col("d") == domain)
        .select("fasta", "genome")
    )
    gl = (
        globdb
        .filter(~pl.col("ID").is_in(GLOBDB_EXCLUDE))
        .filter(domain_from_text(pl.col("domain_text")) == domain)
        .select("fasta", genome = "ID")
    )
    nest = (
        nest_reps
        .with_columns(genome = genome_id(pl.col("fasta")))
        .join(nest_meta.select("genome", d = domain_from_text(pl.col("taxonomy"))), on="genome")
        .filter(pl.col("d") == domain)
        .select("fasta", "genome")
    )
    return pl.concat([v4, nest, gl]).unique(subset="genome", keep="first").sort("genome")


def main(arguments):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--debug", help="output debug information", action="store_true")
    parser.add_argument("--quiet", help="only output errors", action="store_true")
    parser.add_argument("--v4-metadata", required=True, help="Emerge_MAGs_v4/genome_metadata.tsv")
    parser.add_argument("--globdb-hits", required=True, help="skani best_hits.tsv of v4 reps vs GlobDB (query, ani_class)")
    parser.add_argument("--base-dir", required=True, help="Prefix for relative v4 genome paths")
    parser.add_argument("--output", required=True)
    sub = parser.add_subparsers(dest="mode", required=True)

    b = sub.add_parser("batch")
    b.add_argument("--domain", required=True, choices=["archaea", "bacteria"])
    b.add_argument("--v4-classification", required=True, nargs="+", help="GTDB-Tk R232 summary TSV(s) of the v4 reps")
    b.add_argument("--globdb-fasta-paths", required=True)
    b.add_argument("--globdb-domains", required=True)
    b.add_argument("--nest-reps", required=True)
    b.add_argument("--nest-metadata", required=True)

    sub.add_parser("metadata")

    args = parser.parse_args(arguments)
    loglevel = logging.DEBUG if args.debug else logging.ERROR if args.quiet else logging.INFO
    logging.basicConfig(level=loglevel, format="%(asctime)s %(levelname)s: %(message)s", datefmt="%Y/%m/%d %I:%M:%S %p")
    logging.info(args)

    meta = pl.read_csv(args.v4_metadata, separator="\t", columns=["genome", "genome_path", "representative_95ANI", "completeness", "contamination"])
    hits = pl.read_csv(args.globdb_hits, separator="\t", columns=["query", "ani_class"])
    novel = v4_novel_reps(meta, hits).with_columns(
        fasta = pl.lit(args.base_dir.rstrip("/") + "/") + pl.col("genome_path").str.strip_prefix("./")
    )
    logging.info(f"{novel.height} v4 reps novel against GlobDB")

    if args.mode == "metadata":
        novel.select(Name="genome", Completeness="completeness", Contamination="contamination").write_csv(args.output, separator="\t")
        return

    cls = pl.concat([pl.read_csv(f, separator="\t", columns=["user_genome", "classification"]) for f in args.v4_classification])
    globdb = (
        pl.read_csv(args.globdb_fasta_paths, separator="\t", has_header=False, new_columns=["fasta"])
        .with_columns(ID = pl.col("fasta").str.extract(r"([^/]+)\.fa.gz$"))
        .join(pl.read_csv(args.globdb_domains, separator="\t").select("ID", domain_text="domain"), on="ID", how="inner")
    )
    nest_reps = pl.read_csv(args.nest_reps, has_header=False, new_columns=["fasta"])
    nest_meta = pl.read_csv(args.nest_metadata, separator="\t", columns=["genome", "taxonomy"])
    out = pipeline(args.domain, novel.select("genome", "fasta"), cls, globdb, nest_reps, nest_meta)
    logging.info(f"{out.height} {args.domain} genomes in batch")
    out.write_csv(args.output, separator="\t", include_header=False)


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
