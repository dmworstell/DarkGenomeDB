#!/usr/bin/env python3
"""
Sync legacy-ID te_loci.json.gz and non-Table-S5 hml2_322.json presence/callable
denominators against Pax Track 1b locus_754hap_denominators_GRCh38.tsv.gz
(single-frame sex-gated 754-hap authority).

Background: integrate_rebuild_20261217.py matched te_loci.json.gz only by
canonical x["id"], missing renamed loci whose Track 1b denominator ID lives in
x["leg"] (and non-Table-S5 POLYLTR_ entries in hml2_322.json). This idempotent
script aligns those stale 753-hap counts with the exact 754-hap authority used
by te_orfs_16013.json.gz while preserving Table S5 cnv/r754 loci, Track 1b
sequence-backed non-ref solo-LTR counts, and <100 bp short-ref exclusions.
"""
import csv
import gzip
import json
from pathlib import Path

DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data")
PAX_OUT = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/pax_outputs")


def main():
    denom_by = {}
    with gzip.open(PAX_OUT / "track1_orfs/locus_754hap_denominators_GRCh38.tsv.gz", "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            denom_by[r["locus_id"]] = r

    t1b_nr = set()
    with open(PAX_OUT / "track1_hml2/track1b_nonref_all_summary.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t1b_nr.add(r["locus_id"])

    # 1. te_loci.json.gz
    te_path = DATA / "te_loci.json.gz"
    with gzip.open(te_path, "rt", encoding="utf-8") as f:
        te_loci = json.load(f)

    n_te_upd = 0
    for x in te_loci:
        if x["id"] in denom_by:
            continue
        legs = [lg for lg in (x.get("leg") or []) if lg in denom_by]
        if not legs:
            continue
        if len(legs) > 1:
            is_prov = x.get("rs") == "provirus"
            legs.sort(
                key=lambda lg: (
                    0 if (is_prov and lg.startswith("GEVE_")) else (1 if is_prov else 0),
                    abs(int(denom_by[lg]["n_haps_callable"]) - (x.get("nh") or 0))
                    + abs(int(denom_by[lg]["n_haps_ok"]) - (x.get("np") or 0)),
                    -int(denom_by[lg]["n_haps_callable"]),
                )
            )
        dr = denom_by[legs[0]]
        is_short_ref = (
            x.get("rs") != "empty_site"
            and (x.get("s") or 0) > 0
            and ((x.get("e") or 0) - x["s"]) < 100
        )
        if is_short_ref:
            continue
        nc = int(dr["n_haps_callable"])
        nok = int(dr["n_haps_ok"])
        if x.get("nh") != nc or x.get("np") != nok:
            x["nh"] = nc
            x["np"] = nok
            x["pf"] = round(nok / nc, 4) if nc > 0 else None
            n_te_upd += 1

    with gzip.open(te_path, "wt", encoding="utf-8", compresslevel=6) as f:
        json.dump(te_loci, f, separators=(",", ":"))

    # 2. hml2_322.json (only non-Table-S5, non-r754, non-t1b_nr entries)
    h2_path = DATA / "hml2_322.json"
    with open(h2_path, encoding="utf-8") as f:
        hml2 = json.load(f)

    n_h2_upd = 0
    for x in hml2:
        if x.get("cnv") or x.get("r754") or x["id"] in t1b_nr:
            continue
        dr = denom_by.get(x["id"])
        if dr is None:
            for lg in (x.get("leg") or []):
                if lg in denom_by:
                    dr = denom_by[lg]
                    break
        if dr is None:
            continue
        nc = int(dr["n_haps_callable"])
        nok = int(dr["n_haps_ok"])
        if x.get("nh") != nc or x.get("np") != nok:
            x["nh"] = nc
            x["np"] = nok
            x["pf"] = round(nok / nc, 4) if nc > 0 else None
            n_h2_upd += 1

    with open(h2_path, "w", encoding="utf-8") as f:
        json.dump(hml2, f, separators=(",", ":"))

    print(f"Synced 754-hap denominators: te_loci={n_te_upd} updated, hml2_322={n_h2_upd} updated")


if __name__ == "__main__":
    main()
