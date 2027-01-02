#!/usr/bin/env python3
"""Classify all 30 remaining RVT_candidate loci using direct RepeatMasker 4.2.4 + Dfam 4.0
annotations (22 from HPRC Rel. 2 wave VCF + 8 from HPRC r3delta assembly slices), reducing
unclassified RVT_candidate and HERV_HMM_candidate counts in DarkGenomeDB to 0."""

import gzip
import json
import pathlib

DG = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data")

# Direct RepeatMasker 4.2.4 + Dfam 4.0 verified classifications:
# lid -> (cls, fam, sub)
RECLASS = {
    # 18 LINE-1 elements
    "DISCOV_RT_Coding_Retroelement_chr2_66756508_66756509": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS"),
    "DISCOV_RT_Coding_Retroelement_chr3_93751326_93751327": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PA2"),
    "DISCOV_RT_Coding_Retroelement_chr4_67194340_67194340": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS"),
    "DISCOV_RT_Coding_Retroelement_chr4_104007426_104007427": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PB"),
    "DISCOV_RT_Coding_Retroelement_chr5_169920941_169920941": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS"),
    "DISCOV_RT_Coding_Retroelement_chr7_62769062_62769063": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS"),
    "DISCOV_RT_Coding_Retroelement_chr8_43935511_43935512": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1P1"),
    "DISCOV_RT_Coding_Retroelement_chr8_85787780_85787780": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PA5"),
    "DISCOV_RT_Coding_Retroelement_chr11_7813998_7813999": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PA2"),
    "DISCOV_RT_Coding_Retroelement_chr11_24371551_24371552": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PA10"),
    "DISCOV_RT_Coding_Retroelement_chr11_82161599_82161600": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS"),
    "DISCOV_RT_Coding_Retroelement_chr15_46533286_46533286": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS"),
    "DISCOV_RT_Coding_Retroelement_chr16_47506193_47506193": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS"),
    "DISCOV_RT_Coding_Retroelement_chr16_76917203_76917203": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1HS"),
    "DISCOV_RT_Coding_Retroelement_chr19_35364690_35364691": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PA17"),
    "DISCOV_RT_Coding_Retroelement_chr21_12995993_12995994": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PA3"),
    "DISCOV_RT_Coding_Retroelement_chr21_12998607_12998609": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PA3"),
    "DISCOV_RT_Coding_Retroelement_chrX_66715629_66715630": ("NonLTR_Retrotransposon_LINE1", "LINE-1", "L1PA8"),
    # 2 HERV elements
    "DISCOV_RT_Coding_Retroelement_chr13_45380094_45380095": ("HERV_Retroviridae", "HERV-E", "HERVE-int"),
    "DISCOV_RT_Coding_Retroelement_chrX_148170854_148172720": ("HERV_Retroviridae", "MER52", "MER52-int"),
}

# Verified non-retroelement false positives (95-99.7% AluY/SATR1v/ALR Alpha-satellite) + 2 duplicate chr8:85.78Mb twins
PURGE = {
    "DISCOV_RT_Coding_Retroelement_chr6_31470477_31470477",    # 98.4% AluY
    "DISCOV_RT_Coding_Retroelement_chr6_70768350_70768351",    # 94.6% AluY
    "DISCOV_RT_Coding_Retroelement_chr7_127021895_127021896",  # 98.4% AluY
    "DISCOV_RT_Coding_Retroelement_chr7_150035420_150035421",  # 98.4% SATR1v Satellite
    "DISCOV_RT_Coding_Retroelement_chr10_39559268_39559269",   # 99.7% ALR/Alpha Satellite
    "DISCOV_RT_Coding_Retroelement_chr11_48758344_48758345",   # 99.1% ALR/Alpha Satellite
    "DISCOV_RT_Coding_Retroelement_chr13_45383731_45383731",   # 99.7% SATR1v Satellite (dup of chr13_45380094)
    "DISCOV_RT_Coding_Retroelement_chr21_32833239_32833240",   # AluJb/AluSx/MADE1 (0 bp L1/HERV)
    "DISCOV_RT_Coding_Retroelement_chr8_85785492_85785492",    # duplicate of chr8_85787780 (same 24kb VNTR+L1PA5)
    "DISCOV_RT_Coding_Retroelement_chr8_85789469_85789469",    # duplicate of chr8_85787780 (same 24kb VNTR+L1PA5)
}


def load_gz(name):
    with gzip.open(DG / name, "rt", encoding="utf-8") as fh:
        return json.load(fh)


def save_gz(name, obj):
    with gzip.open(DG / name, "wt", encoding="utf-8") as fh:
        json.dump(obj, fh, separators=(",", ":"))


def main():
    # 1. te_loci.json.gz
    te = load_gz("te_loci.json.gz")
    te_out = []
    n_reclass = 0
    n_purged = 0
    for r in te:
        lid = r["id"]
        if lid in PURGE:
            n_purged += 1
            continue
        if lid in RECLASS:
            cls, fam, sub = RECLASS[lid]
            r["cls"] = cls
            r["fam"] = fam
            r["sub"] = sub
            n_reclass += 1
        te_out.append(r)
    rem_rvt = [r["id"] for r in te_out if r.get("sub") == "RVT_candidate" or r.get("fam") == "RT_Coding_Retroelement"]
    rem_hmm = [r["id"] for r in te_out if r.get("sub") == "HERV_HMM_candidate" or r.get("fam") == "HERV_ORF_Discovery"]
    assert not rem_rvt, f"Remaining RVT_candidate: {rem_rvt}"
    assert not rem_hmm, f"Remaining HERV_HMM_candidate: {rem_hmm}"
    save_gz("te_loci.json.gz", te_out)
    print(f"te_loci.json.gz: reclass={n_reclass}, purged={n_purged}, remaining_rvt=0, remaining_hmm=0, total={len(te_out)}")

    # 2. te_orfs_16013.json.gz
    orfs = load_gz("te_orfs_16013.json.gz")
    orfs_out = []
    o_rec = o_prg = 0
    for o in orfs:
        lid = o.get("lid")
        if lid in PURGE:
            o_prg += 1
            continue
        if lid in RECLASS:
            cls, fam, sub = RECLASS[lid]
            o["cls"] = cls
            o["fam"] = fam
            o["sub"] = sub
            o_rec += 1
        orfs_out.append(o)
    save_gz("te_orfs_16013.json.gz", orfs_out)
    print(f"te_orfs_16013.json.gz: reclass={o_rec}, purged={o_prg}, total={len(orfs_out)}")

    # 3. poly_traits.json.gz
    pt = load_gz("poly_traits.json.gz")
    pt_out = []
    p_rec = p_prg = 0
    for t in pt:
        lid = t.get("lid")
        if lid in PURGE:
            p_prg += 1
            continue
        if lid in RECLASS:
            cls, fam, sub = RECLASS[lid]
            t["cls"] = cls
            t["fam"] = fam
            t["sub"] = sub
            p_rec += 1
        pt_out.append(t)
    save_gz("poly_traits.json.gz", pt_out)
    print(f"poly_traits.json.gz: reclass={p_rec}, purged={p_prg}, total={len(pt_out)}")

    # 4. line1_catalog.json.gz — add newly classified non-ref LINE-1s not already present
    l1 = load_gz("line1_catalog.json.gz")
    l1_ids = {x["lid"] for x in l1}
    te_by_id = {r["id"]: r for r in te_out}
    orfs_by_lid = {}
    for o in orfs_out:
        orfs_by_lid.setdefault(o.get("lid"), []).append(o)
    n_l1_add = 0
    for lid, (cls, fam, sub) in RECLASS.items():
        if fam != "LINE-1" or lid in l1_ids or lid not in te_by_id:
            continue
        r = te_by_id[lid]
        ol = orfs_by_lid.get(lid, [])
        o1 = next((o for o in ol if o.get("ft") == "orf1"), None)
        o2 = next((o for o in ol if o.get("ft") in ("orf2", "pol")), None)
        l1.append({
            "lid": lid,
            "c": r["c"],
            "s": r["s"],
            "e": r["e"],
            "st": r.get("st") or "+",
            "sub": sub,
            "rs": r.get("rs") or "empty_site",
            "gn": r.get("gn") or "",
            "nh": r.get("nh") or 0,
            "np": r.get("np") or 0,
            "pf": r.get("pf") or 0.0,
            "o1_aa": int(o1["mod_aa"]) if o1 else 0,
            "o1_f": float(o1["freq"]) if (o1 and o1.get("freq") is not None) else 0.0,
            "o2_aa": int(o2["mod_aa"]) if o2 else 0,
            "o2_f": float(o2["freq"]) if (o2 and o2.get("freq") is not None) else 0.0,
            "rc": 0,
            "tier": "PARTIAL_OR_FRAGMENT_L1",
        })
        n_l1_add += 1
    save_gz("line1_catalog.json.gz", l1)
    print(f"line1_catalog.json.gz: added={n_l1_add}, total={len(l1)}")

    # 5. nonref_herv_473.json.gz — update any matching entries
    nr = load_gz("nonref_herv_473.json.gz")
    nr_out = []
    nr_mod = nr_prg = 0
    for x in nr:
        mem = str(x.get("mem") or "")
        xid = x.get("id") or ""
        if xid in PURGE or any(p in mem for p in PURGE):
            # Only purge if this cluster has no other members
            if xid in PURGE or (len([m for m in mem.split(",") if m.strip()]) <= 1):
                nr_prg += 1
                continue
        for lid, (cls, fam, sub) in RECLASS.items():
            if xid == lid or lid in mem:
                x["cls"] = "LINE-1" if fam == "LINE-1" else "HERV"
                x["sub"] = sub
                nr_mod += 1
                break
        nr_out.append(x)
    save_gz("nonref_herv_473.json.gz", nr_out)
    print(f"nonref_herv_473.json.gz: updated={nr_mod}, purged={nr_prg}, total={len(nr_out)}")

    # 6. hap_members.json.gz — clean purged IDs from pres/orfs/poly if present
    hm = load_gz("hap_members.json.gz")
    hm_rm = 0
    for sec in ("pres", "orfs", "poly"):
        d = hm.get(sec)
        if isinstance(d, dict):
            for p in list(PURGE):
                if p in d:
                    del d[p]
                    hm_rm += 1
    if hm_rm:
        save_gz("hap_members.json.gz", hm)
    print(f"hap_members.json.gz: removed {hm_rm} purged keys")


if __name__ == "__main__":
    main()
