#!/usr/bin/env python3
"""Prepare ENA genome uploader metadata for Emerge_MAGs_v4 (prokaryote MAGs).

Adapted from DeepOceanGenomes/processing/prepare_ena_metadata.py (prokaryote MAGs, CheckM2/GTDB)
with the Stordalen Mire sample handling of DeepOceanEukaryotes/processing/prepare_ena_metadata.py.
Differences from the DeepOcean pipelines:
  - Sample IDs are local Stordalen names (genome_metadata.tsv "SampleIDs__", comma-separated), not
    SRA runs. They are translated to run accessions with --sra-accession-check; runs go in
    "accessions". Environment for those runs comes from --extra-metadata (columns run, taxon_name).
  - Samples listed in --unsubmitted-samples (column SampleID; the AdditionalAutochamber SHR samples,
    assumed never deposited) have no public reads: genomes using any of them are skipped, and
    listed in --skipped-output with the reason.
  - Genomes left with any other unresolved non-run accession are an error; they are written to
    --unresolved-output first, to extend the crosswalk.
  - No novelty/dereplication selection: all genomes are submitted except those already in
    Emerge_MAGs_v2 (--exclude-genomes: one path or name per line). --representatives-only keeps
    the 95% ANI species representatives only.
  - Software versions are only recorded for magsets new since Emerge_MAGs_v2 (--genome-sets,
    software_set keyed by magset). The assembler and original binner are per genome, from
    <type>/<magset>/provenance.tsv (columns assembler, binner; build_ena_provenance.py in the
    project scripts). Genomes from other magsets, and tools with no software_versions row, get
    "unknown" software strings.
  - genome_coverage is a mandatory ENA field. No per-sample coverage is calculated yet, so the
    1.0 floor placeholder (as genome-uploader itself would floor to) is written.
  - NCBI_lineage comes from gtdb_to_ncbi_majority_vote on the GTDB-Tk R232 classification of the
    genome's 95% ANI species representative (R232 was only run on the 7,402 representatives, so
    non-representatives inherit their representative's lineage). Genomes without a vote fall back
    to their R232 GTDB-Tk lineage (--gtdbtk-r232; novel species have empty s__ and are excluded
    from the vote), then to their R220 lineage (genome_metadata.tsv); both are counted on stderr.
  - genome_path is made absolute under --genome-root (symlinks resolved) so genome_upload finds
    the FASTA; fix_manifest_fasta_paths.py later makes it repository-relative.
"""

import argparse
import glob
import os
import sys
import polars as pl

CHECKM2_VERSION = "CheckM2;1.0.2;default"
GENOME_COVERAGE_PLACEHOLDER = 1.0
SAMPLE_COLUMN = "SampleIDs__"
RUN_PATTERN = r"^[SED]RR\d+$"
UNKNOWN_SOFTWARE = "unknown;unknown;default"

# Exactly genomeuploader.constants.METAGENOMES (genome-uploader 3.0.1): genome_upload rejects the
# submission if any "metagenome" value is outside this list. Same copy as the DeepOcean pipelines;
# refresh from constants.py if the genome-uploader pin moves.
METAGENOME_ENA_CATEGORIES = frozenset({
    "Crustacea gut metagenome", "HVAC metagenome", "Winogradsky column metagenome",
    "activated carbon metagenome", "activated sludge metagenome", "aerosol metagenome",
    "air metagenome", "algae metagenome", "alkali sediment metagenome",
    "amphibian metagenome", "anaerobic digester metagenome", "anchialine metagenome",
    "annelid metagenome", "ant fungus garden metagenome", "ant metagenome",
    "aquaculture metagenome", "aquatic eukaryotic metagenome", "aquatic metagenome",
    "aquatic viral metagenome", "aquifer metagenome", "ballast water metagenome",
    "bat gut metagenome", "bat metagenome", "beach sand metagenome",
    "beetle metagenome", "bentonite metagenome", "bioanode metagenome",
    "biocathode metagenome", "biofilm metagenome", "biofilter metagenome",
    "biofloc metagenome", "biogas fermenter metagenome", "bioleaching metagenome",
    "bioreactor metagenome", "bioreactor sludge metagenome", "bioretention column metagenome",
    "biosolids metagenome", "bird metagenome", "blood metagenome", "bog metagenome",
    "book metagenome", "bovine gut metagenome", "bovine metagenome", "brine metagenome",
    "canine metagenome", "cave metagenome", "cetacean metagenome",
    "chemical production metagenome", "chicken gut metagenome", "ciliate metagenome",
    "clay metagenome", "clinical metagenome", "cloud metagenome", "coal metagenome",
    "cold seep metagenome", "cold spring metagenome", "compost metagenome",
    "concrete metagenome", "coral metagenome", "coral reef metagenome",
    "cow dung metagenome", "crab metagenome", "crude oil metagenome",
    "crustacean metagenome", "ctenophore metagenome", "decomposition metagenome",
    "desalination cell metagenome", "dietary supplements metagenome",
    "dinoflagellate metagenome", "drinking water metagenome", "dust metagenome",
    "ear metagenome", "echinoderm metagenome", "egg metagenome",
    "electrolysis cell metagenome", "endophyte metagenome", "epibiont metagenome",
    "estuary metagenome", "eukaryotic metagenome", "eukaryotic plankton metagenome",
    "eye metagenome", "factory metagenome", "feces metagenome", "feline metagenome",
    "fermentation metagenome", "fertilizer metagenome", "fish gut metagenome",
    "fish metagenome", "fishing equipment metagenome", "floral nectar metagenome",
    "flotsam metagenome", "flower metagenome", "food contamination metagenome",
    "food fermentation metagenome", "food metagenome", "food production metagenome",
    "fossil metagenome", "freshwater metagenome", "freshwater sediment metagenome",
    "frog metagenome", "fuel tank metagenome", "fungus metagenome", "gas well metagenome",
    "gill metagenome", "glacier lake metagenome", "glacier metagenome", "gonad metagenome",
    "grain metagenome", "granuloma metagenome", "groundwater metagenome", "gut metagenome",
    "halite metagenome", "herbal medicine metagenome", "honey metagenome",
    "honeybee metagenome", "horse metagenome", "hospital metagenome",
    "hot springs metagenome", "human bile metagenome", "human blood metagenome",
    "human brain metagenome", "human eye metagenome", "human feces metagenome",
    "human gut metagenome", "human hair metagenome", "human lung metagenome",
    "human metagenome", "human milk metagenome", "human nasopharyngeal metagenome",
    "human oral metagenome", "human reproductive system metagenome",
    "human saliva metagenome", "human semen metagenome", "human skeleton metagenome",
    "human skin metagenome", "human sputum metagenome", "human tracheal metagenome",
    "human urinary tract metagenome", "human vaginal metagenome", "human viral metagenome",
    "hydrocarbon metagenome", "hydrothermal vent metagenome", "hydrozoan metagenome",
    "hypersaline lake metagenome", "hyphosphere metagenome", "hypolithon metagenome",
    "ice metagenome", "indoor metagenome", "industrial waste metagenome",
    "insect gut metagenome", "insect metagenome", "insect nest metagenome",
    "internal organ metagenome", "interstitial water metagenome",
    "invertebrate gut metagenome", "invertebrate metagenome", "jellyfish metagenome",
    "karst metagenome", "koala metagenome", "lagoon metagenome", "lake water metagenome",
    "landfill metagenome", "leaf litter metagenome", "leaf metagenome",
    "lichen crust metagenome", "lichen metagenome", "liver metagenome", "lung metagenome",
    "macroalgae metagenome", "mangrove metagenome", "manure metagenome",
    "marine metagenome", "marine plankton metagenome", "marine sediment metagenome",
    "marsh metagenome", "marsupial metagenome", "medical device metagenome", "metagenome",
    "microbial eukaryotic metagenome", "microbial fuel cell metagenome",
    "microbial mat metagenome", "microeukaryotic metagenome", "milk metagenome",
    "mine drainage metagenome", "mine metagenome", "mine tailings metagenome",
    "mite metagenome", "mixed culture metagenome", "mollusc metagenome",
    "money metagenome", "moonmilk metagenome", "mosquito metagenome", "moss metagenome",
    "mouse gut metagenome", "mouse metagenome", "mouse skin metagenome", "mud metagenome",
    "museum specimen metagenome", "musk metagenome", "nematode metagenome",
    "neuston metagenome", "nutrient bag metagenome", "oasis metagenome",
    "oil field metagenome", "oil metagenome", "oil production facility metagenome",
    "oil sands metagenome", "oral metagenome", "oral viral metagenome",
    "oral-nasopharyngeal metagenome", "outdoor metagenome", "ovine metagenome",
    "oyster metagenome", "painting metagenome", "paper pulp metagenome",
    "parasite metagenome", "parchment metagenome", "peat metagenome",
    "periphyton metagenome", "permafrost metagenome",
    "photosynthetic picoeukaryotic metagenome", "phycosphere metagenome",
    "phyllosphere metagenome", "phytotelma metagenome", "pig gut metagenome",
    "pig metagenome", "pipeline metagenome", "pitcher plant inquiline metagenome",
    "placenta metagenome", "plant metagenome", "plastic metagenome",
    "plastisphere metagenome", "pollen metagenome", "pond metagenome",
    "poultry litter metagenome", "power plant metagenome", "primate metagenome",
    "probiotic metagenome", "protist metagenome", "psyllid metagenome",
    "rat gut metagenome", "rat metagenome", "reproductive system metagenome",
    "respiratory tract metagenome", "retting metagenome", "rhizoplane metagenome",
    "rhizosphere metagenome", "rice paddy metagenome", "riverine metagenome",
    "rock metagenome", "rock porewater metagenome", "rodent metagenome",
    "root associated fungus metagenome", "root metagenome", "runoff metagenome",
    "saline spring metagenome", "salt lake metagenome", "salt marsh metagenome",
    "salt mine metagenome", "salt pan metagenome", "saltern metagenome", "sand metagenome",
    "scorpion gut metagenome", "sea anemone metagenome", "sea squirt metagenome",
    "sea urchin metagenome", "seagrass metagenome", "seawater metagenome",
    "sediment metagenome", "seed metagenome", "semen metagenome", "shale gas metagenome",
    "sheep gut metagenome", "sheep metagenome", "shoot metagenome", "shrew metagenome",
    "shrimp gut metagenome", "silage metagenome", "skin metagenome", "slag metagenome",
    "sludge metagenome", "snake metagenome", "snow metagenome", "soda lake metagenome",
    "soda lime metagenome", "soil crust metagenome", "soil metagenome",
    "solid waste metagenome", "spider metagenome", "sponge metagenome",
    "starfish metagenome", "steel metagenome", "stomach metagenome",
    "stromatolite metagenome", "subsurface metagenome", "surface metagenome",
    "symbiont metagenome", "synthetic metagenome", "tannin metagenome",
    "tar pit metagenome", "termitarium metagenome", "termite fungus garden metagenome",
    "termite gut metagenome", "termite metagenome", "terrestrial metagenome",
    "tick metagenome", "tidal flat metagenome", "tin mine metagenome",
    "tobacco metagenome", "tomb wall metagenome", "tree metagenome",
    "upper respiratory tract metagenome", "urban metagenome", "urinary tract metagenome",
    "urine metagenome", "urogenital metagenome", "vaginal metagenome", "viral metagenome",
    "volcano metagenome", "wallaby gut metagenome", "wasp metagenome",
    "wastewater metagenome", "wetland metagenome", "whale fall metagenome",
    "whole organism metagenome", "wine metagenome", "wood decay metagenome",
    "zebrafish metagenome",
})


def resolve_accessions(genome_meta: pl.DataFrame, accession_check: pl.DataFrame,
                       sample_column: str = SAMPLE_COLUMN) -> pl.DataFrame:
    """Add "accessions": each genome's samples with local IDs replaced by run accessions.

    Samples already given as runs pass through; a local sample with several runs expands to all of
    them (sorted, de-duplicated); a local sample with no run is kept as-is so the caller can detect it.
    """
    mapping = (
        accession_check
        .filter(pl.col("run_accession").is_not_null() & (pl.col("run_accession") != ""))
        .group_by("local_sample_id")
        .agg(runs=pl.col("run_accession").unique().sort().str.join(","))
    )
    resolved = (
        genome_meta
        .select("genome", sample_column)
        .with_columns(sample=pl.col(sample_column).str.split(","))
        .explode("sample")
        .with_columns(sample=pl.col("sample").str.strip_chars())
        .with_row_index("order")
        .join(mapping, left_on="sample", right_on="local_sample_id", how="left")
        .with_columns(runs=pl.coalesce(["runs", "sample"]))
        .sort("order")
        .group_by("genome", maintain_order=True)
        .agg(accessions=pl.col("runs").str.join(","))
        # a genome can list one sample under two names (e.g. LakeSediment 2014_IHSL_1_24 and
        # 2014_IH_SL_24cm): keep each run once
        .with_columns(accessions=pl.col("accessions").str.split(",").list.unique(maintain_order=True).list.join(","))
    )
    return genome_meta.join(resolved, on="genome", how="left")


def unresolved_accessions(genome_meta: pl.DataFrame) -> pl.DataFrame:
    """Genomes whose "accessions" still hold anything that is not a run accession."""
    return (
        genome_meta
        .select("genome", "accessions")
        .with_columns(bad=pl.col("accessions").str.split(","))
        .explode("bad")
        .filter(~pl.col("bad").str.contains(RUN_PATTERN))
        .group_by("genome", maintain_order=True)
        .agg(unresolved=pl.col("bad"))
    )


def split_unsubmitted(genome_meta: pl.DataFrame, unsubmitted: pl.DataFrame,
                      sample_column: str = SAMPLE_COLUMN):
    """Split genomes into (kept, skipped) by use of any sample in unsubmitted["SampleID"].

    skipped has columns genome_name, reason (the unsubmitted samples the genome uses).
    """
    bad = set(unsubmitted["SampleID"].to_list())
    hits = (
        genome_meta
        .select("genome", sample_column)
        .with_columns(sample=pl.col(sample_column).str.split(","))
        .explode("sample")
        .with_columns(sample=pl.col("sample").str.strip_chars())
        .filter(pl.col("sample").is_in(bad))
        .group_by("genome", maintain_order=True)
        .agg(samples=pl.col("sample").unique().sort())
        .with_columns(
            reason=pl.lit("uses unsubmitted sample(s) ") + pl.col("samples").list.join(", ")
        )
    )
    skipped = hits.select(pl.col("genome").alias("genome_name"), "reason")
    kept = genome_meta.filter(~pl.col("genome").is_in(hits["genome"].implode()))
    return kept, skipped


def read_excluded(path):
    """Genome names from a list of paths/names (basename without .fna/.fasta)."""
    names = set()
    with open(path) as f:
        for line in f:
            line = line.strip()
            if line:
                names.add(os.path.basename(line).removesuffix(".fna").removesuffix(".fasta"))
    return names


def read_provenance_tools(root: str) -> pl.DataFrame:
    """genome, assembler, binner from every <root>/<type>/<magset>/provenance.tsv that has them."""
    frames = []
    for path in sorted(glob.glob(os.path.join(root, "*", "*", "provenance.tsv"))):
        df = pl.read_csv(path, separator="\t", infer_schema_length=0)
        if {"genome", "assembler", "binner"} <= set(df.columns):
            frames.append(df.select("genome", "assembler", "binner"))
    if not frames:
        return pl.DataFrame(schema={"genome": pl.Utf8, "assembler": pl.Utf8, "binner": pl.Utf8})
    return pl.concat(frames).unique(subset="genome")


def software_strings(genome_meta: pl.DataFrame, genome_sets: pl.DataFrame,
                     software_versions: pl.DataFrame) -> pl.DataFrame:
    """Add assembly_software and binning_software from the genome's assembler/binner columns
    (from provenance.tsv) and its magset's software_set.

    genome_sets columns: magset, software_set (names a column of software_versions). The
    software_versions "software" values are the assembler/binner names. Magsets absent from
    genome_sets (older than Emerge_MAGs_v2), genomes without assembler/binner, or tools absent
    from software_versions get UNKNOWN_SOFTWARE.
    """
    sw = {}
    for row in software_versions.iter_rows(named=True):
        for col, val in row.items():
            if col != "software" and val:
                sw[(row["software"], col)] = val

    def lookup(tool, software_set):
        if tool is None or software_set is None:
            return UNKNOWN_SOFTWARE
        return sw.get((tool, software_set), UNKNOWN_SOFTWARE)

    for col in ("assembler", "binner"):
        if col not in genome_meta.columns:
            genome_meta = genome_meta.with_columns(pl.lit(None, dtype=pl.Utf8).alias(col))

    sets = genome_sets.select("magset", "software_set")
    return (
        genome_meta
        .join(sets, on="magset", how="left")
        .with_columns(
            assembly_software=pl.struct(["assembler", "software_set"]).map_elements(
                lambda x: lookup(x["assembler"], x["software_set"]), return_dtype=pl.Utf8),
            binning_software=pl.struct(["binner", "software_set"]).map_elements(
                lambda x: lookup(x["binner"], x["software_set"]), return_dtype=pl.Utf8),
        )
    )


def ncbi_lineage(genome_meta: pl.DataFrame, mv_map: dict, r232_map: dict) -> pl.DataFrame:
    """Add NCBI_lineage: the representative's majority vote, else its R232 GTDB-Tk lineage,
    else the genome's own (R220) taxonomy."""
    return genome_meta.with_columns(
        NCBI_lineage=pl.col("representative_95ANI").replace_strict(mv_map, default=None, return_dtype=pl.Utf8)
        .fill_null(pl.col("representative_95ANI").replace_strict(r232_map, default=None, return_dtype=pl.Utf8))
        .fill_null(pl.col("taxonomy"))
    )


def sample_environment(args) -> pl.DataFrame:
    """Per-run NCBI/ENA environment (taxon_name, sci_name, ecotype ...)."""
    ncbi_tax_df = pl.concat([
        pl.read_csv(args.ncbi_taxonomy, separator="\t").with_columns(taxon_name=pl.col("sci_name")),
        pl.read_csv(args.manual_taxonomy, separator="\t"),
    ], how="diagonal_relaxed")
    manual_st = pl.read_csv(args.manual_sample_taxonomy, separator="\t")
    manual_groupings = pl.read_csv(args.manual_groupings, separator="\t")

    chunk_dfs = []
    for f in glob.glob(os.path.join(args.metadata_dir, "*.csv")):
        if "doi" not in os.path.basename(f):
            try:
                chunk_dfs.append(pl.read_csv(f, separator="\t", columns=["run", "taxon_name"]))
            except Exception:
                pass
    print(f"Loaded {len(chunk_dfs)} metadata chunks", file=sys.stderr)

    manual_meta_df = pl.read_csv(args.manual_metadata, separator="\t")
    extra_meta_df = pl.read_csv(args.extra_metadata, separator="\t").select("run", "taxon_name")
    # extra_metadata first so it overrides the (often generic) SRA taxon_name for its runs
    sample_meta = pl.concat(
        [extra_meta_df] + chunk_dfs + [manual_meta_df.select("run", "taxon_name")]
    ).unique("run", keep="first", maintain_order=True)

    sample_meta = sample_meta.join(
        ncbi_tax_df.select("taxon_name", "sci_name"), on="taxon_name", how="left")

    if manual_st.height > 0 and "samples" in manual_st.columns and "sci_name" in manual_st.columns:
        override = manual_st.rename({"samples": "run"}).select("run", "sci_name")
        sample_meta = (
            sample_meta
            .join(override, on="run", how="left", suffix="_override")
            .with_columns(sci_name=pl.coalesce(["sci_name", "sci_name_override"]))
            .drop("sci_name_override")
        )

    # after sci_name overrides so manually-resolved samples also get grouped
    sample_meta = sample_meta.join(manual_groupings, on="sci_name", how="left")
    return sample_meta.with_columns(
        taxon_name_valid=pl.when(pl.col("taxon_name").is_in(METAGENOME_ENA_CATEGORIES))
            .then(pl.col("taxon_name")).otherwise(None),
        sci_name_valid=pl.when(pl.col("sci_name").is_in(METAGENOME_ENA_CATEGORIES))
            .then(pl.col("sci_name")).otherwise(None),
    )


def genome_environment(genome_meta: pl.DataFrame, sample_meta: pl.DataFrame) -> pl.DataFrame:
    """Per-genome ecotype and metagenome category, from the genome's run accessions."""
    return (
        genome_meta
        .select("genome", "accessions")
        .with_columns(run=pl.col("accessions").str.split(","))
        .explode("run")
        .with_columns(run=pl.col("run").str.strip_chars())
        .join(sample_meta, on="run", how="left")
        .with_columns(
            taxon_len=pl.col("taxon_name_valid").str.len_chars().fill_null(0),
            sci_len=pl.col("sci_name_valid").str.len_chars().fill_null(0),
        )
        .sort("taxon_len", descending=True)  # first() picks the longest, most specific term
        .group_by("genome", maintain_order=True)
        .agg(
            taxon_name_env=pl.col("taxon_name_valid").drop_nulls().first(),
            sci_name_env=pl.col("sci_name_valid").drop_nulls().first(),
            ecotype=pl.col("ecotype").drop_nulls().first(),
        )
        .with_columns(
            # generic "metagenome" is itself ENA-approved
            metagenomic_source=pl.when(
                pl.col("taxon_name_env").str.len_chars() >= pl.col("sci_name_env").str.len_chars()
            ).then(pl.col("taxon_name_env")).otherwise(pl.col("sci_name_env")).fill_null("metagenome"),
        )
        .with_columns(
            local_environment=pl.col("metagenomic_source").str.replace(r" metagenome$", " biome"),
        )
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--genome-metadata", required=True)
    parser.add_argument("--genome-sets", required=True)
    parser.add_argument("--software-versions", required=True)
    parser.add_argument("--majority-vote", required=True)
    parser.add_argument("--gtdbtk-r232", nargs="+", required=True,
                        help="GTDB-Tk R232 summary TSVs (user_genome, classification); lineage "
                             "fallback for representatives without a majority vote")
    parser.add_argument("--manual-groupings", required=True)
    parser.add_argument("--manual-metadata", required=True)
    parser.add_argument("--manual-taxonomy", required=True)
    parser.add_argument("--manual-sample-taxonomy", required=True)
    parser.add_argument("--ncbi-taxonomy", required=True)
    parser.add_argument("--metadata-dir", required=True)
    parser.add_argument("--parsed-metadata", required=True)
    parser.add_argument("--sra-accession-check", required=True,
                        help="stordalen_mire_sra_accession_check.tsv (local_sample_id, run_accession)")
    parser.add_argument("--extra-metadata", required=True,
                        help="stordalen_mire_metadata.tsv (run, taxon_name)")
    parser.add_argument("--unsubmitted-samples", required=True,
                        help="stordalen_mire_not_yet_uploaded.tsv (SampleID, ...)")
    parser.add_argument("--exclude-genomes", required=True,
                        help="Genomes already published (Emerge_MAGs_v2 list): paths or names, one per line")
    parser.add_argument("--genome-root", default=".",
                        help="Directory genome_path values are relative to (default: cwd)")
    parser.add_argument("--representatives-only", action="store_true",
                        help="Submit only 95%% ANI species representatives")
    parser.add_argument("--skipped-output", required=True)
    parser.add_argument("--unresolved-output", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    genome_meta = pl.read_csv(args.genome_metadata, separator="\t", infer_schema_length=10000)
    n_all = genome_meta.height
    excluded = read_excluded(args.exclude_genomes)
    genome_meta = genome_meta.filter(~pl.col("genome").is_in(list(excluded)))
    print(f"Excluded {n_all - genome_meta.height} genome(s) already in Emerge_MAGs_v2",
          file=sys.stderr)
    if args.representatives_only:
        genome_meta = genome_meta.filter(pl.col("genome") == pl.col("representative_95ANI"))
        print(f"Species representatives: {genome_meta.height}/{n_all}", file=sys.stderr)

    # Genomes using samples with no public reads
    genome_meta, skipped = split_unsubmitted(
        genome_meta, pl.read_csv(args.unsubmitted_samples, separator="\t"))
    skipped.write_csv(args.skipped_output, separator="\t")
    print(f"Skipped {skipped.height} genome(s) using unsubmitted samples -> {args.skipped_output}",
          file=sys.stderr)

    # Local sample IDs -> SRA runs
    genome_meta = resolve_accessions(
        genome_meta, pl.read_csv(args.sra_accession_check, separator="\t", infer_schema_length=0))
    bad = unresolved_accessions(genome_meta)
    if bad.height > 0:
        (
            bad.explode("unresolved")
            .group_by("unresolved").agg(n_genomes=pl.len())
            .rename({"unresolved": "sample"}).sort("sample")
            .write_csv(args.unresolved_output, separator="\t")
        )
        sys.exit(
            f"Error: {bad.height} genome(s) have samples with no run accession; listed per sample "
            f"in {args.unresolved_output}. Extend {args.sra_accession_check} or the unsubmitted list."
        )

    sample_meta = sample_environment(args)
    try:
        parsed_cols = pl.read_csv(args.parsed_metadata, separator="\t", n_rows=0).columns
        parsed = pl.read_csv(args.parsed_metadata, separator="\t").select(
            [c for c in parsed_cols if c in ("run", "latitude", "longitude", "depth")])
        sample_meta = sample_meta.join(parsed, on="run", how="left")
    except Exception as e:
        print(f"Warning: could not load parsed metadata: {e}", file=sys.stderr)

    genome_meta = genome_meta.join(genome_environment(genome_meta, sample_meta), on="genome", how="inner")
    n_before = genome_meta.height
    genome_meta = genome_meta.filter(pl.col("ecotype").is_not_null())
    print(f"Genomes with environmental context (ecotype): {genome_meta.height}/{n_before}",
          file=sys.stderr)

    genome_meta = genome_meta.join(read_provenance_tools(args.genome_root), on="genome", how="left")
    genome_meta = software_strings(
        genome_meta,
        pl.read_csv(args.genome_sets, separator="\t"),
        pl.read_csv(args.software_versions, separator="\t"),
    )

    try:
        mv_raw = pl.read_csv(args.majority_vote, separator="\t", has_header=True)
        mv_map = {row[0]: row[2] for row in mv_raw.iter_rows() if len(row) > 2 and row[2]}
    except Exception as e:
        print(f"Warning: could not load majority vote: {e}", file=sys.stderr)
        mv_map = {}
    print(f"Majority vote entries: {len(mv_map)}", file=sys.stderr)

    r232_map = {}
    for f in args.gtdbtk_r232:
        r232 = pl.read_csv(f, separator="\t", columns=["user_genome", "classification"])
        r232_map.update(zip(r232["user_genome"], r232["classification"]))
    print(f"R232 GTDB-Tk classifications: {len(r232_map)}", file=sys.stderr)

    root = os.path.realpath(args.genome_root)
    no_vote = ~pl.col("representative_95ANI").is_in(list(mv_map))
    n_no_vote = genome_meta.filter(no_vote).height
    n_r232 = genome_meta.filter(no_vote & pl.col("representative_95ANI").is_in(list(r232_map))).height
    print(f"Genomes without an R232 majority vote: {n_no_vote} "
          f"(R232 GTDB lineage used: {n_r232}; R220 lineage used: {n_no_vote - n_r232})",
          file=sys.stderr)
    genome_meta = ncbi_lineage(genome_meta, mv_map, r232_map)
    result = (
        genome_meta
        .with_columns(
            co_assembly=pl.col(SAMPLE_COLUMN).str.contains(","),
            rRNA_presence=(
                (pl.col("rRNA_5S") > 0) & (pl.col("rRNA_16S") > 0) & (pl.col("rRNA_23S") > 0)
                & (pl.col("tRNAs") >= 18)
            ),
            stats_generation_software=pl.lit(CHECKM2_VERSION),
            binning_parameters=pl.lit("coverage and kmer"),
            genome_coverage=pl.lit(GENOME_COVERAGE_PLACEHOLDER),
            genome_path=pl.lit(root + "/") + pl.col("genome_path").str.replace(r"^\./", ""),
        )
        .sort("genome")
        .select(
            pl.col("genome").alias("genome_name"),
            "accessions",
            "assembly_software",
            "binning_software",
            "binning_parameters",
            "stats_generation_software",
            "NCBI_lineage",
            pl.col("ecotype").alias("broad_environment"),
            "local_environment",
            pl.col("ecotype").alias("environmental_medium"),
            pl.col("metagenomic_source").alias("metagenome"),
            pl.col("co_assembly").alias("co-assembly"),
            "genome_coverage",
            "genome_path",
            "rRNA_presence",
            "completeness",
            "contamination",
        )
    )
    result.write_csv(args.output, separator="\t")
    print(f"Written {result.height} genomes to {args.output}", file=sys.stderr)


if __name__ == "__main__":
    main()
