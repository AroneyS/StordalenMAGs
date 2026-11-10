#!/usr/bin/env python3
"""Find SRA runs for Stordalen local sample IDs by name matching against ENA metaG records.

Local IDs (genome_metadata.tsv "SampleIDs__") are the project's own sample names; the public
records carry them as sample alias/library name (BioProject PRJNA386568 and the other umbrella
PRJNA888099 children), or only as the JGI-style title suffix of the BioSample (e.g.
"718 P1 1-5" for MainAutochamber.201807_P_1_1to5). Per family of local ID this generates candidate
names, squashes case/punctuation, and matches them to ENA keys (sample alias, library name,
experiment/sample title suffix, "alternate names"). WGS records only (metaG).

Matches are name based only: the earlier DeepOceanEukaryotes checks also confirmed libraries
against the JGI portal read_data.tsv, which is not done here. Review matches_by_family and the
ambiguous report before use. Existing crosswalk rows are never changed.

ENA is queried through the portal API (needs a CA bundle: /etc/ssl/certs/ca-bundle.crt here) and
cached in --cache-dir, so reruns and tests are offline.
"""

import argparse
import csv
import os
import re
import ssl
import sys
import urllib.parse
import urllib.request
from collections import defaultdict

PORTAL = "https://www.ebi.ac.uk/ena/portal/api/"
FIELDS = ("run_accession,experiment_accession,study_accession,sample_accession,"
          "secondary_sample_accession,sample_alias,library_name,library_strategy,library_source,"
          "instrument_model,experiment_title,sample_title,study_title,center_name,first_public,"
          "base_count,collection_date")
STORDALEN_QUERY = ('(sample_title="*Stordalen*" OR study_title="*Stordalen*" '
                   'OR experiment_title="*Stordalen*") AND library_strategy="WGS"')
UMBRELLA_PROJECTS = ["PRJNA386568", "PRJNA888099"]
CA_BUNDLE = "/etc/ssl/certs/ca-bundle.crt"
OUT_FIELDS = ["local_sample_id", "resolution_method", "matched_via", "run_accession",
              "sample_accession", "secondary_sample_accession", "ena_sample_title",
              "bioproject_or_library", "n_genomes_affected"]


def squash(text):
    """Case/punctuation-insensitive key. A minus sign (SubstrateInc 'T-25' vs 'T25') is kept."""
    return re.sub(r"[^a-z0-9]", "", re.sub(r"(?i)(t)-(\d)", r"\1neg\2", text).lower())


# ---------------------------------------------------------------------------------------------
# Candidate names per local ID (all squashed by the caller)
# ---------------------------------------------------------------------------------------------
def jgi_month_year(yyyymm):
    """201807 -> '718' (month without leading zero + 2-digit year), the JGI title style."""
    return f"{int(yyyymm[4:6])}{yyyymm[2:4]}"


def depth_dash(depth):
    return depth.replace("to", "-")


def candidates(local_id, sip_names=None, perryman=None):
    """Return candidate public names for a local sample ID."""
    sip_names = sip_names or {}
    perryman = perryman or {}
    out = [local_id]
    head, _, tail = local_id.partition(".")
    m = re.match(r"^(\d{6})_([A-Za-z]+)_(\d+)_(\d+to\d+)$", tail) if head == "MainAutochamber" else None
    if m:  # MainAutochamber.201807_P_1_1to5 -> "718 P1 1-5"
        ym, hab, rep, depth = m.groups()
        out.append(f"{jgi_month_year(ym)} {hab}{rep} {depth_dash(depth)}")
    m = re.match(r"^(\d{6})_(AvCe?)([A-Z])_(\d+)_(\d+to\d+)$", tail) if head == "MalhotraTransect" else None
    if m:  # 201807_AvCeC_1_10to14 -> "718 AvC-C1 10-14" / "719 AvCe-C(1) 10-14"
        ym, av, hab, rep, depth = m.groups()
        out += [f"{jgi_month_year(ym)} {av}-{hab}{rep} {depth_dash(depth)}",
                f"{jgi_month_year(ym)} {av}-{hab}({rep}) {depth_dash(depth)}",
                f"{jgi_month_year(ym)} AvC-{hab}{rep} {depth_dash(depth)}",
                f"{jgi_month_year(ym)} AvC-{hab}({rep}) {depth_dash(depth)}"]
    m = re.match(r"^(\d{6})_PHBR_(\d+)_(\d+to\d+)$", tail) if head == "PalsaHole" else None
    if m:  # 201407_PHBR_3_90to94 -> "714 PHB-Rim3 90-94"
        ym, rep, depth = m.groups()
        out.append(f"{jgi_month_year(ym)} PHB-Rim{rep} {depth_dash(depth)}")
    if head == "MalhotraTransectPerryman":  # 201707_G1_R1_A -> perryman "G1-R1-A"
        out.append(perryman.get(local_id, tail.split("_", 1)[-1].replace("_", "-")))
    if "_SIP_" in head:  # 201610_SIP_0to5.Bog_Labelled_R1_T1_F2 -> "I_Bog_E1_2"
        out.append(sip_names.get(local_id, ""))
    if "SubstrateInc" in head:  # C_B_S_T0.d1 -> "C.B.S.T0" (d1/d2 duplicates: see ambiguity)
        out.append(re.sub(r"\.d\d+$", "", tail).replace("_", "."))
    if "LowGalAInc" in head or "TempControlInc" in head:
        out += [tail, re.sub(r"^\d{6}_", "", tail),
                re.sub(r"^(.*)_(D\d+)_redo$", r"\1redo_\2", tail)]  # BT04-01_D0_redo -> BT04-01redo_D0
    if head == "LakeSediment":  # 2013_ID1_MC_37cm -> "2013 ID1-MC_37cm"
        y, rest = tail.split("_", 1)
        out += [f"{y} {rest}", f"{y} {rest.replace('_MC_', '-MC_')}", f"{y} {rest.replace('_MC_', '_')}"]
    if "Wrighton_Bioreactor" in head:
        out.append(tail)
    return [c for c in out if c]


# ---------------------------------------------------------------------------------------------
# ENA
# ---------------------------------------------------------------------------------------------
def ena_get(params, endpoint="search"):
    ctx = ssl.create_default_context(cafile=CA_BUNDLE)
    url = PORTAL + endpoint + "?" + urllib.parse.urlencode(params)
    with urllib.request.urlopen(url, timeout=900, context=ctx) as r:
        return r.read().decode()


def fetch_cached(cache_dir):
    """Return the ENA WGS records (list of dicts), downloading into cache_dir if missing."""
    os.makedirs(cache_dir, exist_ok=True)
    files = {}
    path = os.path.join(cache_dir, "stordalen_wgs.tsv")
    if not os.path.exists(path):
        with open(path, "w") as f:
            f.write(ena_get({"result": "read_run", "query": STORDALEN_QUERY, "fields": FIELDS, "limit": 0}))
    files["stordalen_wgs"] = path
    for p in UMBRELLA_PROJECTS:
        path = os.path.join(cache_dir, f"{p}.tsv")
        if not os.path.exists(path):
            with open(path, "w") as f:
                f.write(ena_get({"accession": p, "result": "read_run", "fields": FIELDS, "limit": 0},
                                endpoint="filereport"))
        files[p] = path
    records = {}
    for path in files.values():
        with open(path, newline="") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("library_strategy") == "WGS":
                    records[r["run_accession"]] = r
    return list(records.values())


def ena_keys(record):
    """Squashed public names of one ENA record."""
    title_suffix = record["sample_title"].split(" - ")[-1]
    exp_suffix = record["experiment_title"].split(": ")[-1]
    keys = {record["sample_alias"], record["library_name"], title_suffix, exp_suffix,
            re.sub(r"\.metaG.*$", "", record["library_name"]),
            record["library_name"].split(".")[-1]}
    m = re.search(r"alternate names?: (.*)\)", record["sample_title"])
    if m:
        keys |= {k.strip() for k in m.group(1).split(",")}
    first = record["sample_title"].split(" (alternate")[0]
    keys.add(first)
    return {squash(k) for k in keys if k and len(squash(k)) >= 4}


def build_index(records):
    idx = defaultdict(list)
    for r in records:
        for k in ena_keys(r):
            idx[k].append(r)
    return idx


def match_sample(local_id, idx, sip_names=None, perryman=None):
    """Return (matched_via, [records]) from the first candidate that hits, else (None, [])."""
    for cand in candidates(local_id, sip_names, perryman):
        hits = idx.get(squash(cand))
        if hits:
            return cand, hits
    return None, []


def distinct_samples(records):
    return sorted({r["sample_accession"] for r in records})


def is_pacbio_illumina_pair(records):
    """Exactly two BioSamples, one PacBio long-read and one Illumina (hybrid-assembly inputs)."""
    by = defaultdict(set)
    for r in records:
        by[r["sample_accession"]].add(r["instrument_model"])
    if len(by) != 2:
        return False
    kinds = {("pacbio" if any(m in {"Sequel", "Sequel II", "Sequel IIe", "PacBio RS II"} or "Sequel" in m or "PacBio" in m
                              for m in models) else "illumina" if all("Illumina" in m or "NovaSeq" in m for m in models)
              else "other") for models in by.values()}
    return kinds == {"pacbio", "illumina"}


def rows_for(local_id, via, records, method="ena_name_match"):
    return [{
        "local_sample_id": local_id, "resolution_method": method, "matched_via": via,
        "run_accession": r["run_accession"], "sample_accession": r["sample_accession"],
        "secondary_sample_accession": r["secondary_sample_accession"],
        "ena_sample_title": r["sample_title"], "bioproject_or_library": r["study_accession"],
        "n_genomes_affected": "",
    } for r in sorted(records, key=lambda r: r["run_accession"])]


def read_biosample_records(path):
    """binned_metagenome_prep_records (tsv): local metagenome ID -> BioSample, from the MAG titles
    'MAG <bin> from metagenome <local id> (BioSample: <SAM...>)' of the 2023 temporal-paper
    MAG submission."""
    out = {}
    with open(path, newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            m = re.search(r"from metagenome (\S+) \(BioSample: (SAM\w+)\)", r.get("title", ""))
            if m:
                out[m.group(1)] = m.group(2)
    return out


def by_biosample(records):
    idx = defaultdict(list)
    for r in records:
        idx[r["sample_accession"]].append(r)
    return idx


def sip_local_id(reconstituted):
    """'Bog.Labelled.R1.T1.F2' -> '201610_SIP_0to5.Bog_Labelled_R1_T1_F2'."""
    return "201610_SIP_0to5." + reconstituted.replace(".", "_")


def read_tsv(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--unresolved", required=True, help="unresolved_samples.tsv (sample, n_genome_links)")
    p.add_argument("--crosswalk", required=True)
    p.add_argument("--cache-dir", required=True)
    p.add_argument("--sip-names", required=True,
                   help="to-release_SIP_metaGs.csv (Identifier, reconstituted_name_OSC-format)")
    p.add_argument("--biosample-records", required=True,
                   help="binned_metagenome_prep_records.csv (tsv) of the 2023 temporal-paper MAG submission")
    p.add_argument("--perryman", required=True, help="perryman_conversion.tsv (SampleID__, samples)")
    p.add_argument("--output", required=True, help="extended crosswalk")
    p.add_argument("--report", required=True, help="per-sample match report")
    a = p.parse_args()

    with open(a.sip_names, newline="") as f:
        sip = {sip_local_id(r["reconstituted_name_OSC-format"]): r["Identifier"]
               for r in csv.DictReader(f)}
    perryman = {r["SampleID__"]: r["samples"] for r in read_tsv(a.perryman)}
    records = fetch_cached(a.cache_dir)
    idx = build_index(records)
    bs_idx = by_biosample(records)
    biosamples = read_biosample_records(a.biosample_records)

    existing = read_tsv(a.crosswalk)
    new_rows, report = [], []
    for r in read_tsv(a.unresolved):
        s = r["sample"]
        method = "ena_name_match"
        # authoritative first: BioSample registered for this metagenome by the 2023 submission
        via, hits = (biosamples[s], bs_idx.get(biosamples[s], [])) if s in biosamples else (None, [])
        if hits:
            method = "temporal_paper_biosample"
        else:
            via, hits = match_sample(s, idx, sip, perryman)
        n_samples = len(distinct_samples(hits))
        status = "unmatched" if not hits else ("ambiguous_multiple_biosamples" if n_samples > 1 else "matched")
        if status == "ambiguous_multiple_biosamples" and is_pacbio_illumina_pair(hits):
            status, method = "matched", "ena_name_match_pacbio_illumina_pair"
        if status == "matched":
            new_rows += rows_for(s, via, hits, method)
        report.append({"sample": s, "status": status, "method": method if hits else "", "matched_via": via or "",
                       "n_runs": len(hits), "n_biosamples": n_samples,
                       "runs": ",".join(sorted(h["run_accession"] for h in hits)),
                       "biosamples": ",".join(distinct_samples(hits))})
    with open(a.output, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=OUT_FIELDS, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(existing + new_rows)
    with open(a.report, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(report[0]), delimiter="\t")
        w.writeheader()
        w.writerows(report)
    counts = defaultdict(int)
    for r in report:
        counts[r["status"]] += 1
    print(dict(counts), file=sys.stderr)


if __name__ == "__main__":
    main()
