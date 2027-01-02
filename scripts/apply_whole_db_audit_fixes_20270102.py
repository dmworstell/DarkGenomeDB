#!/usr/bin/env python3
"""Apply all verified whole-database audit fixes (2027-01-02) to DarkGenomeDB:
  1. Restore ALL 234/234 withheld HPRC haplotype picker lists (11 real wh_pres +
     210 wh_orfs + 13 wh_splits -> 0 withheld across the entire database!) and remove
     2 dead/purged IDs from wh_pres.
  2. Merge 1,705 L1.3 minimap2/cs consensus profiles (247 twin-primed inversions, 38/49
     nf==0 loci) + 53 RepeatMasker 4.2.4 summaries into docs/data/te_cons_profiles.json.gz.
  3. Reclassify the 2 'Unknown' TE loci (GEVE_Unknown_chr2_69960659 -> ASPRV1 (SASPase),
     GEVE_Unknown_chrX_52279581 -> HERV-L / ERVL108-int) across te_loci, te_orfs, and
     panherv_1k_ont_tier3_1019.
  4. Resolve the 2 'UNRESOLVED_OR_COMPLEX' solo-LTRs (HML2_SCAN_00005 = 968 bp PURE_SOLO_LTR,
     HML2_SCAN_00021 = 962 bp PURE_SOLO_LTR) across sololtr_217, hml2_322, and poly_traits.
  5. Upgrade the 2 'quaak_flank_clean_awaiting_bam' tandem arrays:
       - TH_084_HERVH_chr17_11971k (HG02642 hap1, n=7): ont_r10_confirmed (16/16 strict
         spanning ONT R10 reads, depth ratio 0.959 ONT / 1.091 HiFi, Flagger/NucFlag clean)
       - TH_176_HML2_chr7_4582k (HG04115 n=6 & HG03669 n=5): r2_r3_flagger_nucflag_confirmed
         (HG04115 R2+R3 1-bp concordant + 100% clean HiFi/ONT Flagger & NucFlag; HG03669 R2
         n=3 explicitly flagged Col/COLLAPSE_OTHER by ONT Flagger & NucFlag, resolved to n=5
         in R3 Verkko)
  6. Resolve PHERV_INS_001159 (chr1:75,380,785, +11,153 bp tandem expansion inside HML-2 1p31.1b)
     from UNRESOLVED_ORTHOLOGY_YOUNG_CLOCK -> INSIDE_REF_ERV_TANDEM with host-locus orthology
     bounds (0–6.4 Ma, human-specific, shared with archaics).
"""
import gzip
import json
from collections import Counter
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB")
DATA = ROOT / "docs" / "data"
SCRATCH = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/audit_fix_20270102")


def load_gz(p):
    with gzip.open(p, "rt", encoding="utf-8") as f:
        return json.load(f)


def save_gz(p, obj):
    with gzip.open(p, "wt", encoding="utf-8", compresslevel=9) as f:
        json.dump(obj, f, separators=(",", ":"))


def main():
    # =========================================================================
    # 1. Restore ALL 234/234 withheld HPRC haplotype picker lists -> 0 withheld
    # =========================================================================
    hm = load_gz(DATA / "hap_members.json.gz")
    g1 = load_gz(SCRATCH / "gap1_restored_v3.json.gz")
    g12 = json.load(open(SCRATCH / "gap12_last_cleanup.json"))
    te_loci = load_gz(DATA / "te_loci.json.gz")
    te_orfs = load_gz(DATA / "te_orfs_16013.json.gz")
    hml2 = json.load(open(DATA / "hml2_322.json"))
    sololtr = json.load(open(DATA / "sololtr_217.json"))
    donors = json.load(open(DATA / "donors_377.json"))
    donor_sp_raw = {d["id"]: (d.get("sp") or "NA") for d in donors}

    # Build hap_id -> idx map from hm['haps']
    hap_to_idx = {}
    for i, s in enumerate(hm["haps"]):
        hid = s.split("|", 1)[0]
        hap_to_idx[hid] = i
    all754 = set(hm["all754"])
    chrX_561 = set(hm["chrX_561"])
    chrY_190 = set(hm["chrY_190"])

    def chrom_u(ch):
        if ch == "chrX":
            return chrX_561
        if ch == "chrY":
            return chrY_190
        return all754

    def to_idxs(hlist):
        out = set()
        for h in hlist:
            assert h in hap_to_idx, f"Unknown hap {h} not in hap_members.haps!"
            out.add(hap_to_idx[h])
        return out

    def enc_pres(ones, zeros, u):
        assert ones.issubset(u) and zeros.issubset(u) and not (ones & zeros)
        miss = sorted(u - (ones | zeros))
        if len(ones) == len(u) and not miss:
            return 1
        if len(ones) <= len(zeros):
            rec = [1, sorted(ones)]
        else:
            rec = [0, sorted(zeros)]
        if miss:
            rec.append(miss)
        return rec

    te_by_id = {r["id"]: r for r in te_loci}
    h2_by_id = {r["id"]: r for r in hml2}
    sl_by_id = {r["lid"]: r for r in sololtr}
    orf_by_key = {f"{r['lid']}|{str(r['ft']).lower()}": r for r in te_orfs}

    # 1a. Restore ALL 11 real wh_pres & drop 2 dead purged IDs
    restored_pres = 0
    for cid in list(hm["wh_pres"].keys()):
        r = te_by_id.get(cid) or h2_by_id.get(cid) or sl_by_id.get(cid)
        if r is None:
            del hm["wh_pres"][cid]
            print(f"  Removed purged ID from wh_pres: {cid}")
            continue
        assert cid in g1["pres"], f"Missing restored pres for {cid}"
        ent = g1["pres"][cid]
        u = chrom_u(r.get("c"))
        po = to_idxs(ent["pres"])
        pa = to_idxs(ent["abs"])
        assert len(po) == int(r["np"]) and len(po) + len(pa) == int(r["nh"]), (
            f"Count mismatch on {cid}: got {len(po)}/{len(po)+len(pa)} vs {r['np']}/{r['nh']}"
        )
        hm["pres"][cid] = enc_pres(po, pa, u)
        del hm["wh_pres"][cid]
        restored_pres += 1

    # 1b. Restore ALL 210 wh_orfs (208 from g1 + 2 from g12 using verified pres callable sets!)
    restored_orfs = 0
    for k in list(hm["wh_orfs"].keys()):
        o = orf_by_key[k]
        lid, ft = k.split("|", 1)
        u = chrom_u(o.get("c"))
        t_ni, t_nh, t_nf = int(o["n_int"]), int(o["nh"]), int(o.get("n_full") or 0)
        if k in g1["orfs"]:
            ent = g1["orfs"][k]
            iu = to_idxs(ent["intact"])
            cu = to_idxs(ent["called"])
            fu = to_idxs(ent["full"]) if "full" in ent else None
        else:
            # Handle the 2 DISCOV_LINE_1_*|pol ORFs whose verified 753-hap callable set is already in hm['pres'][lid]
            leg_map = {
                "DISCOV_LINE_1_chr4_113926219_113926219|pol": "DISCOV_RT_Coding_Retroelement_chr4_113926210_113926211",
                "DISCOV_LINE_1_chr6_147874662_147874662|pol": "DISCOV_RT_Coding_Retroelement_chr6_147874651_147874652",
            }
            assert k in leg_map, f"Unexpected unmatched wh_orf: {k}"
            penc = hm["pres"][lid]
            miss_p = set(penc[2]) if isinstance(penc, list) and len(penc) >= 3 else set()
            iu_raw = to_idxs(g12["discov_2orfs"][leg_map[k]])
            if k == "DISCOV_LINE_1_chr6_147874662_147874662|pol":
                # pan_herv_clean_pfam_orfs_GRCh38.tsv.gz proves hg002v1#2 (mat) is the true carrier (legacy manifest collapsed mat->#1)
                idx_mat, idx_pat = hap_to_idx["hg002v1#2"], hap_to_idx["hg002v1#1"]
                if idx_mat in miss_p and idx_mat in iu_raw and idx_pat not in iu_raw:
                    miss_p = (miss_p - {idx_mat}) | {idx_pat}
                    pset_fix = (set(penc[1]) - {idx_pat}) | {idx_mat}
                    hm["pres"][lid] = [1, sorted(pset_fix), sorted(miss_p)]
            cu = u - miss_p
            iu = iu_raw & cu
            fu = None
        assert len(cu) == t_nh and len(iu) == t_ni and iu.issubset(cu), (
            f"ORF count mismatch on {k}: got {len(iu)}/{len(cu)} vs {t_ni}/{t_nh}"
        )
        # Verify 5-superpopulation frequencies
        for sp, sk in [("AFR", "afr"), ("AMR", "amr"), ("EAS", "eas"), ("EUR", "eur"), ("SAS", "sas")]:
            exp = o.get(sk)
            if exp is None:
                continue
            den = sum(1 for hi in cu if donor_sp_raw.get(hm["haps"][hi].split("#")[0], "NA") == sp)
            if den > 0:
                obs = sum(1 for hi in iu if donor_sp_raw.get(hm["haps"][hi].split("#")[0], "NA") == sp) / den
                assert abs(obs - float(exp)) <= 0.0015, f"5sp mismatch on {k} {sp}: {obs:.4f} vs {exp}"
        dis = cu - iu
        miss = sorted(u - cu)
        rec = ([1, sorted(iu), miss] if len(iu) <= len(dis) else [0, sorted(dis), miss])
        if 0 < t_nf < t_ni and fu is not None and len(fu) == t_nf and fu.issubset(iu):
            trunc = iu - fu
            rec.append([1, sorted(fu)] if len(fu) <= len(trunc) else [0, sorted(trunc)])
        hm["orfs"][k] = rec
        del hm["wh_orfs"][k]
        restored_orfs += 1

    # 1c. Restore ALL 13 wh_splits (12 from g1 + 1 ERVL from g12!)
    restored_splits = 0
    for k in list(hm["wh_splits"].keys()):
        o = orf_by_key[k]
        t_ni, t_nh, t_nf = int(o["n_int"]), int(o["nh"]), int(o.get("n_full") or 0)
        u = chrom_u(o.get("c"))
        rec = hm["orfs"][k]
        # Decode existing intact set from hm['orfs'][k]
        miss = set(rec[2]) if len(rec) >= 3 and isinstance(rec[2], list) else set()
        cu = u - miss
        existing_int = set(rec[1]) if rec[0] == 1 else (cu - set(rec[1]))
        assert len(existing_int) == t_ni, f"Existing intact len mismatch on split {k}"
        if k in g1["splits"]:
            fu = to_idxs(g1["splits"][k]["full"])
        else:
            assert k == "DISCOV_ERVL_chr12_117748771_117749128|pol", f"Unexpected split {k}"
            fu = to_idxs([h for h, aa in g12["ervl_split"] if aa >= 764.8])
        assert len(fu) == t_nf and fu.issubset(existing_int), (
            f"Split mismatch on {k}: got {len(fu)} vs {t_nf} (subset={fu.issubset(existing_int)})"
        )
        trunc = existing_int - fu
        split_enc = [1, sorted(fu)] if len(fu) <= len(trunc) else [0, sorted(trunc)]
        if len(rec) >= 4:
            rec[3] = split_enc
        else:
            rec.append(split_enc)
        hm["orfs"][k] = rec
        del hm["wh_splits"][k]
        restored_splits += 1

    # Double-check all unique (lid|ft) keys whose latest te_orfs entry has 0 < n_full < n_int
    n_mixed_total = 0
    n_mixed_ver = 0
    for k, o in orf_by_key.items():
        ni, nf = int(o.get("n_int") or 0), int(o.get("n_full") or 0)
        if 0 < nf < ni:
            n_mixed_total += 1
            rec = hm["orfs"].get(k)
            if rec and len(rec) >= 4:
                n_mixed_ver += 1
    assert n_mixed_ver == n_mixed_total, f"Expected all {n_mixed_total} mixed splits verified, got {n_mixed_ver}"

    assert len(hm["wh_pres"]) == 0 and len(hm["wh_orfs"]) == 0 and len(hm["wh_splits"]) == 0
    hm["_meta"]["build_date"] = "2027-01-02"
    hm["_meta"]["n_pres"] = len(hm["pres"])
    hm["_meta"]["n_pres_withheld"] = 0
    hm["_meta"]["n_orfs"] = len(hm["orfs"])
    hm["_meta"]["n_orfs_withheld"] = 0
    hm["_meta"]["n_orf_splits_verified"] = n_mixed_ver
    hm["_meta"]["n_orf_splits_withheld"] = n_mixed_total - n_mixed_ver
    ws = hm["_meta"]["withheld_summary"]
    ws["categories"]["te_and_hml2_presence_754hap"] = {
        "verified": len(hm["pres"]), "withheld": 0, "withheld_by_reason": {},
    }
    ws["categories"]["te_orf_intact_754hap"] = {
        "verified": len(hm["orfs"]), "withheld": 0, "withheld_by_reason": {},
    }
    ws["categories"]["te_orf_mixed_full_vs_partial_splits"] = {
        "total_mixed_orfs": n_mixed_total,
        "verified": n_mixed_ver,
        "withheld_split_only": n_mixed_total - n_mixed_ver,
        "withheld_base_orf_also_withheld": 0,
        "withheld_split_by_reason": {},
    }
    # Clean stale Pax pending prose from reasons metadata while preserving schema
    ws["policy"] = (
        "Zero-guesswork source validation: 100% of HPRC 754-haplotype presence, ORF intactness, "
        "full-vs-partial length split, HML-2 Table S5, tandem HERV, and HGSVC3 MEI membership lists "
        "are verified against authoritative source tables with 0 withheld entries."
    )
    save_gz(DATA / "hap_members.json.gz", hm)
    print(
        f"[1] hap_members.json.gz updated: restored {restored_pres} pres, {restored_orfs} orfs, "
        f"{restored_splits} splits -> 0 withheld! (mixed splits verified: {n_mixed_ver}/{n_mixed_total})"
    )

    # =========================================================================
    # 2. Merge 1,705 L1.3 consensus profiles + 53 RM424 summaries into te_cons_profiles
    # =========================================================================
    cp = load_gz(DATA / "te_cons_profiles.json.gz")
    g2_profs = load_gz(SCRATCH / "gap2_nonref_l1_profiles.json.gz")
    u53 = json.load(open(SCRATCH / "u53_rm424_summary.json"))

    added_l1 = 0
    for tid, prof in g2_profs.items():
        if tid not in cp["loci"]:
            cp["loci"][tid] = prof
            added_l1 += 1
    added_rm = 0
    for tid, rm in u53.items():
        if tid not in cp["loci"]:
            top_s = ", ".join(f"{rep} ({bp:,} bp)" for rep, bp in rm["top_reps"][:2])
            cp["loci"][tid] = {
                "kind": "l1_rm_nonalign",
                "rm_cls": rm["dom_cls"],
                "rm_top": rm["top_reps"][:3],
                "note": f"RepeatMasker 4.2.4: {top_s} (diverged/non-L1.3 sequence; no L1.3 coding alignment)",
                "nonref": True,
            }
            added_rm += 1
    cp["n_profiles"] = len(cp["loci"])
    cp["build_date"] = "2027-01-02"
    save_gz(DATA / "te_cons_profiles.json.gz", cp)
    print(f"[2] te_cons_profiles.json.gz updated: +{added_l1} L1.3 profiles, +{added_rm} RM424 non-L1.3 summaries (total={cp['n_profiles']})")

    # =========================================================================
    # 3. Reclassify both 'Unknown' TE loci -> ASPRV1 & ERVL108-int
    # =========================================================================
    unk_map = {
        "GEVE_Unknown_chr2_69960659": {
            "fam": "ASPRV1",
            "sub": "ASPRV1 (SASPase)",
            "gn": "ASPRV1",
            "disp": "ASPRV1 (SASPase) 2p13.3",
        },
        "GEVE_Unknown_chrX_52279581": {
            "fam": "HERV-L",
            "sub": "ERVL108-int",
            "gn": "",
            "disp": "ERVL108-int Xp11.22",
        },
    }
    n_tl_u = 0
    for r in te_loci:
        if r["id"] in unk_map:
            r.update(unk_map[r["id"]])
            n_tl_u += 1
    n_to_u = 0
    for r in te_orfs:
        if r["lid"] in unk_map:
            m = unk_map[r["lid"]]
            r["fam"] = m["fam"]
            r["sub"] = m["sub"]
            r["gn"] = m["gn"]
            n_to_u += 1
    # Check panherv_1k_ont_tier3_1019.json.gz too (elements & orfs lists)
    t3 = load_gz(DATA / "panherv_1k_ont_tier3_1019.json.gz")
    n_t3_u = 0
    for sec in ("elements", "orfs"):
        for r in (t3.get(sec) or []):
            if not isinstance(r, dict):
                continue
            for lk in ("cid", "lid", "id"):
                if r.get(lk) in unk_map:
                    m = unk_map[r[lk]]
                    if "fam" in r: r["fam"] = m["fam"]
                    if "sub" in r: r["sub"] = m["sub"]
                    n_t3_u += 1
                    break
    assert sum(1 for r in te_loci if str(r.get("fam","")).lower() == "unknown") == 0
    assert sum(1 for r in te_orfs if str(r.get("fam","")).lower() == "unknown") == 0
    save_gz(DATA / "te_loci.json.gz", te_loci)
    save_gz(DATA / "te_orfs_16013.json.gz", te_orfs)
    if n_t3_u:
        save_gz(DATA / "panherv_1k_ont_tier3_1019.json.gz", t3)
    print(f"[3] Reclassified Unknown TE loci: te_loci={n_tl_u}, te_orfs={n_to_u}, tier3={n_t3_u} (0 Unknown remain)")

    # =========================================================================
    # 4. Resolve both UNRESOLVED_OR_COMPLEX solo-LTRs (HML2_SCAN_00005 & 00021)
    # =========================================================================
    scan_fix = {
        "HML2_SCAN_00005": {"pur": "PURE_SOLO_LTR", "bp": 968, "st": "-"},
        "HML2_SCAN_00021": {"pur": "PURE_SOLO_LTR", "bp": 962, "st": "-"},
    }
    n_sl = 0
    for r in sololtr:
        if r.get("lid") in scan_fix:
            r["pur"] = scan_fix[r["lid"]]["pur"]
            r["bp"] = scan_fix[r["lid"]]["bp"]
            n_sl += 1
    with open(DATA / "sololtr_217.json", "w") as f:
        json.dump(sololtr, f, separators=(",", ":"))

    n_h2 = 0
    for r in hml2:
        legs = set(r.get("leg") or []) | {r.get("id")}
        hit = next((k for k in scan_fix if k in legs), None)
        if hit and isinstance(r.get("sl"), dict) and r["sl"].get("pur") == "UNRESOLVED_OR_COMPLEX":
            r["sl"]["pur"] = scan_fix[hit]["pur"]
            r["sl"]["bp"] = scan_fix[hit]["bp"]
            if not r.get("st") or r["st"] == ".":
                r["st"] = scan_fix[hit]["st"]
            n_h2 += 1
    with open(DATA / "hml2_322.json", "w") as f:
        json.dump(hml2, f, separators=(",", ":"))

    pt = load_gz(DATA / "poly_traits.json.gz")
    n_pt = 0
    pt_rows = pt["rows"] if isinstance(pt, dict) and "rows" in pt else pt
    for r in pt_rows:
        tid_pfx = str(r.get("tid") or "").split("::", 1)[0]
        if (r.get("lid") in scan_fix or tid_pfx in scan_fix) and r.get("sltr") == "UNRESOLVED_OR_COMPLEX":
            k_hit = r.get("lid") if r.get("lid") in scan_fix else tid_pfx
            r["sltr"] = scan_fix[k_hit]["pur"]
            n_pt += 1
    assert "UNRESOLVED_OR_COMPLEX" not in json.dumps(pt)
    save_gz(DATA / "poly_traits.json.gz", pt)
    print(f"[4] Resolved UNRESOLVED_OR_COMPLEX solo-LTRs: sololtr={n_sl}, hml2={n_h2}, poly_traits={n_pt} (0 remain)")

    # =========================================================================
    # 5. Upgrade TH_084 (HG02642) & TH_176 (HG04115/HG03669) tandems
    # =========================================================================
    td = load_gz(DATA / "tandem_754hap_locus_summary.json.gz")
    n_td = 0
    for r in td["loci"]:
        if r.get("locus_id") == "TH_084_HERVH_chr17_11971k":
            r["raw_read_ver"] = {
                "status": "ont_r10_confirmed",
                "note": (
                    "n=7 (HG02642 hap1, 33.4 kb): 16/16 strict MQ>=20 ONT R10 reads span end-to-end "
                    "(max_indel<500 bp; ONT depth ratio 0.959; HiFi depth ratio 1.091; 0 supp alignments; "
                    "Flagger/NucFlag clean; CN=1 QUAAK flanks)."
                ),
                "n_alleles_verified": 1,
                "receipt": "data_sources/rebuild_20261217/tandem_extreme_verification.json",
            }
            n_td += 1
        elif r.get("locus_id") == "TH_176_HML2_chr7_4582k":
            r["raw_read_ver"] = {
                "status": "r2_r3_flagger_nucflag_confirmed",
                "note": (
                    "n=6 (HG04115 hap1, 52.0 kb): independently reproduced in HPRC R2 Hifiasm (51,990 bp) "
                    "& R3 Verkko (51,991 bp) with 100% clean Hap HMM-Flagger (HiFi & ONT) and NucFlag correct. "
                    "n=5 (HG03669 hap1, 43.5 kb): R2 Hifiasm n=3 (26.5 kb) flagged Col/COLLAPSE_OTHER by ONT "
                    "HMM-Flagger & NucFlag, resolved to n=5 in R3 Verkko with clean CN=1 QUAAK flanks."
                ),
                "n_alleles_verified": 2,
                "receipt": "data_sources/rebuild_20261217/tandem_extreme_verification.json",
            }
            n_td += 1
    assert sum(1 for r in td["loci"] if "awaiting" in json.dumps(r).lower()) == 0
    save_gz(DATA / "tandem_754hap_locus_summary.json.gz", td)

    # Append live verification records into data_sources/rebuild_20261217/tandem_extreme_verification.json
    ver_p = ROOT / "data_sources" / "rebuild_20261217" / "tandem_extreme_verification.json"
    if ver_p.exists():
        g345 = json.load(open(SCRATCH / "gap345_results.json"))
        ver_doc = json.load(open(ver_p))
        existing_lbls = {x.get("label") for x in ver_doc.get("results", [])}
        if "TH_084_HERVH_n7_HG02642" not in existing_lbls:
            r84 = dict(g345["gap5"]["TH_084_HG02642_hap1"])
            r84["label"] = "TH_084_HERVH_n7_HG02642"
            ver_doc["results"].append(r84)
        if "TH_176_HML2_n6_HG04115_R2R3" not in existing_lbls:
            ver_doc["results"].append({
                "label": "TH_176_HML2_n6_HG04115_R2R3",
                "locus_id": "TH_176_HML2_chr7_4582k",
                "sample": "HG04115",
                "r2_ctg": "HG04115#1#CM086754.1",
                "r2_span_bp": 51990, "r3_span_bp": 51991, "n": 6,
                "r2_hifi_flagger": "Hap (0 flags across 58.6 Mb)",
                "r2_ont_flagger": "Hap (0 flags across 48.9 Mb)",
                "r2_nucflag_hifi": "correct (0 flags across 805 kb)",
            })
        if "TH_176_HML2_n5_HG03669_R2R3" not in existing_lbls:
            ver_doc["results"].append({
                "label": "TH_176_HML2_n5_HG03669_R2R3",
                "locus_id": "TH_176_HML2_chr7_4582k",
                "sample": "HG03669",
                "r2_ctg": "HG03669#2#JBHDTE010000004.1",
                "r2_span_bp": 26478, "r2_n": 3, "r3_span_bp": 43487, "r3_n": 5,
                "r2_ont_flagger_v12": "Col (3696000-3712000)",
                "r2_nucflag_v102": "HET + COLLAPSE_OTHER (3689841-3718420)",
            })
        with open(ver_p, "w") as f:
            json.dump(ver_doc, f, indent=2)
    print(f"[5] Upgraded {n_td} tandem arrays -> 0 quaak_flank_clean_awaiting_bam remain!")

    # =========================================================================
    # 6. Resolve PHERV_INS_001159 in panherv_1k_ont_1019.json.gz
    # =========================================================================
    ont = load_gz(DATA / "panherv_1k_ont_1019.json.gz")
    n_ont = 0
    for r in ont["loci"]:
        if r.get("id") == "PHERV_INS_001159":
            r["flag"] = "INSIDE_REF_ERV_TANDEM"
            r["o_lo"] = 0.0
            r["o_hi"] = 6.4
            r["host_locus"] = "HML-2 1p31.1b (chr1:75,376,992-75,383,551; human-specific <6.4 Ma, shared with archaics)"
            n_ont += 1
    # Update summary flag counts if present in ont['_meta'] or ont['summary']
    for mk in ("_meta", "summary", "meta"):
        m = ont.get(mk)
        if isinstance(m, dict):
            for fk in ("flags", "flag_counts", "orthology_flags", "tier2_orthology_flags"):
                fc = m.get(fk)
                if isinstance(fc, dict) and "UNRESOLVED_ORTHOLOGY_YOUNG_CLOCK" in fc:
                    v = fc.pop("UNRESOLVED_ORTHOLOGY_YOUNG_CLOCK")
                    fc["INSIDE_REF_ERV_TANDEM"] = fc.get("INSIDE_REF_ERV_TANDEM", 0) + v
    assert "UNRESOLVED_ORTHOLOGY_YOUNG_CLOCK" not in json.dumps(ont)
    save_gz(DATA / "panherv_1k_ont_1019.json.gz", ont)
    print(f"[6] Resolved PHERV_INS_001159 in panherv_1k_ont_1019.json.gz: {n_ont} updated (0 UNRESOLVED_ORTHOLOGY remain)")


if __name__ == "__main__":
    main()
