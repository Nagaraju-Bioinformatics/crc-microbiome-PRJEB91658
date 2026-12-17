"""Collect the genome stages into tables.

Usage: python scripts/04_genome_tables.py OUT_DIR
  assembly_summary.csv   one row per run
  mag_summary.csv        one row per recovered genome (MAG); species_name comes from skani, not GTDB-Tk
  defense_systems.csv    one row per defence system found
Values from stages that were not run are left empty, never filled in.
"""
import re
import sys
from pathlib import Path

import pandas as pd

out = Path(sys.argv[1])
tables = out / "tables"


def read_fasta(path):
    name, parts = None, []
    for line in open(path):
        if line.startswith(">"):
            if name:
                yield name, "".join(parts)
            name, parts = line[1:].split()[0], []
        else:
            parts.append(line.strip())
    if name:
        yield name, "".join(parts)


def stats(seqs):
    lengths = sorted((len(s) for _, s in seqs), reverse=True)
    total, running, n50 = sum(lengths), 0, 0
    for n50 in lengths:
        running += n50
        if running >= total / 2:
            break
    gc = sum(s.upper().count("G") + s.upper().count("C") for _, s in seqs)
    return dict(contigs=len(lengths), size_bp=total, longest_contig_bp=lengths[0], n50_bp=n50, gc_percent=round(100 * gc / total, 2))


def closest(path, refs):
    """Best reference genome for each bin from skani.

    A bin gets a species name only at the usual species limits: at least 95% identity
    across at least 50% of the bin. Ties on coverage go to the higher identity.
    """
    s = pd.read_csv(path, sep="\t")
    s["mag"] = s.Query_file.map(lambda f: Path(f).stem)
    s["species"] = s.Ref_file.map(lambda f: refs.get(Path(f).stem))
    best = s.sort_values(["Align_fraction_query", "ANI"], ascending=False).drop_duplicates("mag").set_index("mag")
    return {m: dict(closest_species=r.species, ani_percent=r.ANI, bin_aligned_percent=r.Align_fraction_query,
                    species_name=r.species if r.ANI >= 95 and r.Align_fraction_query >= 50 else None) for m, r in best.iterrows()}


def contig_species(out_file, report_file):
    """Share of a bin's bases that Kraken2 gives to each species, from its contigs."""
    species_of, stack = {}, []
    for line in open(report_file):
        _, _, _, rank, taxid, name = line.rstrip("\n").split("\t")
        depth = (len(name) - len(name.lstrip())) // 2
        stack = stack[:depth] + [(rank, name.strip())]
        species_of[taxid] = next((n for r, n in stack if r == "S"), None)
    bases, total = {}, 0
    for line in open(out_file):
        _, _, taxid, length, *_ = line.split("\t")
        total += int(length)
        s = species_of.get(taxid)
        if s:
            bases[s] = bases.get(s, 0) + int(length)
    top = sorted(bases.items(), key=lambda x: -x[1])[:2] + [(None, 0), (None, 0)]
    first, second = [(n, round(100 * b / total, 1)) for n, b in top[:2]]
    return dict(contig_main_species=first[0], contig_main_percent=first[1], contig_second_species=second[0],
                contig_second_percent=second[1], looks_mixed=second[1] >= 10)


def mimag(m):
    """Quality tier from the MIMAG standard (Bowers et al. 2017). Needs CheckM2 values."""
    if m.get("completeness") is None:
        return None
    if m["contamination"] >= 10 or m["completeness"] < 50:
        return "low"
    if m["completeness"] > 90 and m["contamination"] < 5 and m["rrna_5s_16s_23s"] and (m["trna_types"] or 0) >= 18:
        return "high"
    return "medium"


ref_table = Path(__file__).resolve().parent.parent / "metadata/gut_reference_genomes.tsv"
refs = pd.read_csv(ref_table, sep="\t", dtype=str).set_index("accession")["sp_name"].to_dict() if ref_table.exists() else {}
assemblies, mags, defence = [], [], []
for d in sorted(p for p in (out / "genomes").iterdir() if (p / "binned.done").exists()):
    run = d.name
    contigs = list(read_fasta(d / "contigs.fa"))
    depth = pd.read_csv(d / "depth.txt", sep="\t").set_index("contigName")["totalAvgDepth"]
    mapped = re.search(r"([\d.]+)% overall alignment rate", (out / "logs" / f"{run}.bowtie2.log").read_text())

    quality = {}
    if (d / "checkm2/quality_report.tsv").exists():
        q = pd.read_csv(d / "checkm2/quality_report.tsv", sep="\t").set_index("Name")
        quality = {n: (float(r.Completeness), float(r.Contamination)) for n, r in q.iterrows()}
    taxonomy = {}
    for f in (d / "gtdbtk").glob("**/gtdbtk.*.summary.tsv"):
        t = pd.read_csv(f, sep="\t", dtype=str).set_index("user_genome")
        taxonomy.update(t["classification"].to_dict())

    named = closest(d / "skani.tsv", refs) if (d / "skani.tsv").exists() else {}

    binned = 0
    for fa in sorted((d / "bins").glob("*.fa"), key=lambda p: int(p.stem.split(".")[-1])):
        mag, seqs = fa.stem, list(read_fasta(fa))
        s = stats(seqs)
        binned += s["size_bp"]
        m = dict(run_accession=run, mag=mag, **s)
        m["mean_depth"] = round(sum(depth[n] * len(q) for n, q in seqs) / s["size_bp"], 2)
        m.update(cds=None, hypothetical_percent=None, trna_types=None, rrna_5s_16s_23s=None)
        if (d / "prokka" / mag / f"{mag}.tsv").exists():
            a = pd.read_csv(d / "prokka" / mag / f"{mag}.tsv", sep="\t", dtype=str, keep_default_na=False)
            rrna = " ".join(a.loc[a.ftype == "rRNA", "product"])
            trna = a.loc[a.ftype == "tRNA", "product"].str.extract(r"tRNA-([A-Z][a-z]{2})")[0].dropna()
            m["cds"] = int((a.ftype == "CDS").sum())
            m["hypothetical_percent"] = round(100 * (a.loc[a.ftype == "CDS", "product"] == "hypothetical protein").mean(), 1)
            m["trna_types"] = trna.nunique()
            m["rrna_5s_16s_23s"] = all(x in rrna for x in ("5S", "16S", "23S"))
        m["completeness"], m["contamination"] = quality.get(mag, (None, None))
        m["mimag_quality"] = mimag(m)
        m["gtdb_taxonomy"] = taxonomy.get(mag)
        m.update(dict(species_name=None, closest_species=None, ani_percent=None, bin_aligned_percent=None), **named.get(mag, {}))
        check = d / "contig_check" / f"{mag}.out"
        m.update(contig_species(check, check.with_suffix(".report")) if check.exists() else
                 dict.fromkeys(["contig_main_species", "contig_main_percent", "contig_second_species", "contig_second_percent", "looks_mixed"]))
        m["defense_systems"] = None
        found = list((d / "defense" / mag).glob("*_defense_finder_systems.tsv"))
        if (d / "defense" / mag / "finished").exists():
            x = pd.read_csv(found[0], sep="\t", dtype=str) if found else pd.DataFrame()
            if "activity" in x:
                x = x[x.activity == "Defense"]
            m["defense_systems"] = len(x)
            for r in x.itertuples():
                defence.append(dict(run_accession=run, mag=mag, type=r.type, subtype=r.subtype,
                                    genes=r.genes_count, proteins=r.protein_in_syst))
        mags.append(m)
    s = stats(contigs)
    assemblies.append(dict(run_accession=run, **s, reads_mapped_percent=float(mapped.group(1)) if mapped else None,
                           mags=sum(x["run_accession"] == run for x in mags), assembly_in_mags_percent=round(100 * binned / s["size_bp"], 1)))

pd.DataFrame(assemblies).to_csv(tables / "assembly_summary.csv", index=False)
pd.DataFrame(mags).to_csv(tables / "mag_summary.csv", index=False)
pd.DataFrame(defence, columns=["run_accession", "mag", "type", "subtype", "genes", "proteins"]).to_csv(tables / "defense_systems.csv", index=False)
print(f"{len(assemblies)} assemblies, {len(mags)} MAGs, {len(defence)} defence systems")
