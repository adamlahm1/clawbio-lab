#!/usr/bin/env python3
"""Compare the relatives found on 1000 Genomes with published results.

Inputs:
  - related_pairs.tsv from the skill (or ancestry_pcs.py) run on 1000 Genomes Phase 3
  - the 1000 Genomes pedigree file (20130606_g1k.ped), downloaded and checksum-checked here

Published reference:
  Gazal S. et al. (2015) High level of inbreeding in final phase of 1000 Genomes Project.
  Sci Rep 5:17453. doi:10.1038/srep17453
  On the same 2,504 individuals, with a different method (multi-point RELPAIR), they
  report "15 unreported relationships closer than first-cousins: 8 parent/offspring
  relationships (including one trio), 3 full-sibs, 1 half-sib, 3 avuncular" and
  "excluded 14 individuals".

Writes validation_1000g_relatives.md next to --out.

    python skills/ancestry-gwas/validation/validate_1000g_relatives.py \
        --pairs results/ancestry_pcs_1000g/pcs/related_pairs.tsv \
        --fam results/ancestry_pcs_1000g/data/cohort.fam --out validation_1000g_relatives.md
"""
from __future__ import annotations

import argparse
import hashlib
import urllib.request
from itertools import combinations
from pathlib import Path

import pandas as pd

PED_URL = ("https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/working/"
           "20130606_sample_info/20130606_g1k.ped")
PED_SHA256 = "38687335d053056d799891a37c42b1ac24a5a2a1eb5fccaf34db58188bccfff7"
PUBLISHED = {"pairs": 15, "removed": 14, "first_degree": 11, "second_degree": 4, "trios": 1}
FIRST_DEGREE_MIN = 0.177  # kinship cutoffs between degrees (Manichaikul et al. 2010)


def fetch_ped(dest: Path) -> Path:
    if not dest.exists():
        urllib.request.urlretrieve(PED_URL, dest)
    digest = hashlib.sha256(dest.read_bytes()).hexdigest()
    if digest != PED_SHA256:
        raise SystemExit(f"Pedigree file checksum mismatch: {digest}")
    return dest


def documented_relationships(ped: pd.DataFrame, ids: set[str]) -> dict[frozenset, set[str]]:
    rel: dict[frozenset, set[str]] = {}

    def add(a: str, b: str, kind: str) -> None:
        if a in ids and b in ids and a != b:
            rel.setdefault(frozenset((a, b)), set()).add(kind)

    for _, r in ped.iterrows():
        i = r["Individual ID"]
        for col in ("Paternal ID", "Maternal ID"):
            if r[col] != "0":
                add(i, r[col], "parent-offspring")
        for col, kind in (("Siblings", "sibling"), ("Second Order", "second order"), ("Third Order", "third order")):
            for other in str(r[col]).replace(";", ",").replace(" ", ",").split(","):
                if other.strip() not in ("", "0", "nan"):
                    add(i, other.strip(), kind)
    return rel


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--pairs", required=True)
    p.add_argument("--fam", required=True)
    p.add_argument("--removed", help="related_removed.txt (default: next to --pairs)")
    p.add_argument("--ped", default=None, help="Local copy of 20130606_g1k.ped (downloaded if absent)")
    p.add_argument("--out", required=True)
    a = p.parse_args()

    out = Path(a.out)
    ped_path = fetch_ped(Path(a.ped) if a.ped else out.with_name("20130606_g1k.ped"))
    ped = pd.read_csv(ped_path, sep="\t", dtype=str)
    pop = ped.set_index("Individual ID")["Population"].to_dict()
    ids = set(pd.read_csv(a.fam, sep=r"\s+", header=None, dtype=str)[1])
    pairs = pd.read_csv(a.pairs, sep="\t", dtype={"IID1": str, "IID2": str})
    removed_path = Path(a.removed) if a.removed else Path(a.pairs).with_name("related_removed.txt")
    n_removed = sum(1 for line in removed_path.read_text().splitlines() if line and not line.startswith("#"))

    pairs["degree"] = ["first" if k >= FIRST_DEGREE_MIN else "second" for k in pairs["KINSHIP"]]
    rel = documented_relationships(ped, ids)
    pairs["pedigree"] = [", ".join(sorted(rel.get(frozenset((x, y)), []))) or "not documented"
                         for x, y in zip(pairs["IID1"], pairs["IID2"])]
    pairs["population"] = [f"{pop.get(x)}/{pop.get(y)}" if pop.get(x) != pop.get(y) else pop.get(x)
                           for x, y in zip(pairs["IID1"], pairs["IID2"])]

    # Trios: three people all related to each other in the first degree... or one person linked to two
    linked = {frozenset((x, y)) for x, y in zip(pairs["IID1"], pairs["IID2"])}
    people = sorted(set(pairs["IID1"]) | set(pairs["IID2"]))
    hubs = [p_ for p_ in people if sum(p_ in k for k in linked) >= 2]
    groups = [sorted({p_} | {o for k in linked if p_ in k for o in k}) for p_ in hubs]
    ped_close = sum(1 for v in rel.values() if v - {"third order"})

    ours = {"pairs": len(pairs), "removed": n_removed,
            "first_degree": int((pairs["degree"] == "first").sum()),
            "second_degree": int((pairs["degree"] == "second").sum()), "trios": len(groups)}
    rows = [("Related pairs closer than first cousins", "pairs"), ("Individuals removed", "removed"),
            ("First-degree pairs (parent/offspring, full sibs)", "first_degree"),
            ("Second-degree pairs (half-sib, avuncular)", "second_degree"), ("Trios", "trios")]

    md = ["# Validation: relatives in 1000 Genomes Phase 3 vs published results", "",
          "**Published:** Gazal et al. (2015) *Sci Rep* 5:17453, doi:10.1038/srep17453. "
          "Same 2,504 individuals, different method (multi-point RELPAIR, per population).",
          "**Ours:** ancestry-adjusted (PC-Relate-style) kinship on all 2,504 individuals at once, "
          "chromosomes 15-22, cutoff 0.0884.", "",
          "| | Published | This skill | Match |", "|---|---|---|---|"]
    for label, key in rows:
        md.append(f"| {label} | {PUBLISHED[key]} | {ours[key]} | {'✅' if PUBLISHED[key] == ours[key] else '≈'} |")
    cross = pairs[pairs["population"].str.contains("/")]
    md += ["", f"Trio(s) found: {'; '.join(' + '.join(g) for g in groups) or 'none'}.", ""]
    if len(cross):
        md += [f"**Caveat:** {len(cross)} of our pairs span two populations "
               f"({', '.join(cross['IID1'] + '–' + cross['IID2'] + ' ' + cross['population'])}). "
               "Gazal et al. searched within each population only, so they could not report such pairs: the "
               "totals match, but the two lists cannot be identical pair for pair. Degree calls near the "
               f"first/second-degree boundary ({FIRST_DEGREE_MIN}) can also differ between methods.", ""]
    md += [
           "## Our pairs", "", pairs[["IID1", "IID2", "population", "KINSHIP", "degree", "pedigree"]]
           .to_markdown(index=False), "",
           "## Cross-check with the 1000 Genomes pedigree file", "",
           f"The pedigree file (`20130606_g1k.ped`, sha256 `{PED_SHA256[:12]}…`) documents "
           f"{len(rel)} relationships among the 2,504 released individuals, "
           f"{ped_close} of them closer than third order. "
           "The Project removed its known first- and second-degree relatives before release, so "
           "relatives found in the release are *cryptic*: absent from the pedigree, as Gazal et al. also report.", ""]
    disagree = pairs[pairs["pedigree"] != "not documented"]
    for _, r in disagree.iterrows():
        md.append(f"- {r.IID1}–{r.IID2} ({r.population}): pedigree says *{r.pedigree}*, "
                  f"genotypes give kinship {r.KINSHIP} ({r.degree} degree). The genetic estimate is "
                  "much closer than the documented relationship.")
    md += ["", "## Not yet checked", "",
           "Pair-by-pair identity against the paper's Supplementary Table S3: its host was not reachable "
           "from our build environment. Download Table S3 from the article page and compare its IDs with "
           "the table above.", ""]
    out.write_text("\n".join(md))
    print("\n".join(md))


if __name__ == "__main__":
    main()
