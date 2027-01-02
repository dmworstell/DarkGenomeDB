#!/usr/bin/env python3
"""
2027-01-02 Audit & Repair:
  1. Re-align GRCh38-present HML-2 proviruses to canonical K108a (9,472 bp) with improved
     minimap2 gap chaining (-r 500,5000 -g 5000 -p 0.1 -N 10) + strict non-overlapping
     query-base masking (used_q) so internal deletions (e.g. 1p31.1b ΔPro-Pol, 3p25.3,
     4q32.3, 20q11.22, 8q24.3a, 10q24.2, 1p36.21b/c, 17p13.1, 1q21.3) never drop downstream
     domains and a single LTR never double-paints 5' and 3' LTRs.
  2. Fix HML-2_10p12.1 (DISCOV_HERV_K_chr10_26892758_26894437) GRCh38 solo-LTR status & cov.
  3. Resolve 12/12 HERV_HMM_candidate loci (4 GRCh38 RepeatMasker, 5 non-ref Tier 2 HERV
     matches with chr16 twin merged, 3 non-HERV Alu / AT-repeat false positives purged -> 0 left).
  4. Classify verified LINE-1 (L1HS/L1PA2) and HERV loci among the 254 RT_Coding_Retroelement
     (RVT_candidate) entries using extracted HPRC Rel. 2 ALT sequences + minimap2 identity/coverage
     thresholds, keeping te_loci, te_orfs, line1_catalog, nonref_herv_473, and hap_members synced.
"""
from __future__ import annotations

import collections
import gzip
import json
import os
import re
import subprocess
import tempfile
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB")
DATA = ROOT / "docs/data"
CACHE = ROOT / "scripts/.cache_non_hml2"
SCRATCH = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch")
K108_FA = CACHE / "canonical_HML2_K108a_9472bp.fa"
MINIMAP2 = "/Users/Daniel/opt/anaconda3/bin/minimap2"

LANDMARKS = [
    (0, 968, "5' LTR"),
    (1112, 3112, "gag"),
    (2938, 3918, "pro"),
    (3915, 6749, "pol"),
    (6451, 8550, "env"),
    (8505, 9472, "3' LTR"),
]

CIG_RE = re.compile(r"(\d+)([MIDNSHP=X])")


def label_deletion(ds: int, de: int) -> str:
    dl = de - ds
    if 270 <= dl <= 315 and 6400 <= ds <= 6580 and 6700 <= de <= 6850:
        return "Δ292 (Type 1)"
    hit = []
    for ls, le, nm in LANDMARKS:
        if min(de, le) - max(ds, ls) >= max(40, int(0.15 * min(dl, le - ls))):
            hit.append(nm)
    if not hit:
        return f"Δ{dl:,} bp"
    if ds <= 50 and de >= 900:
        if len(hit) == 1 and hit[0] == "5' LTR":
            return f"5' LTR deleted (Δ{dl:,} bp)"
        return f"5' truncated ({'+'.join(hit)}, Δ{dl:,} bp)"
    if de >= 9420 and ds <= 8600:
        if len(hit) == 1 and hit[0] == "3' LTR":
            return f"3' LTR deleted (Δ{dl:,} bp)"
        return f"3' truncated ({'+'.join(hit)}, Δ{dl:,} bp)"
    return f"Δ{dl:,} bp ({'+'.join(hit)})"


def align_non_overlapping(k108_fa: Path, queries: dict[str, str], sensitive: bool = False) -> dict[str, tuple[list, list]]:
    if not queries:
        return {}
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        for qid, seq in queries.items():
            tf.write(f">{qid}\n{seq}\n")
        qfa = tf.name
    try:
        args = (
            [MINIMAP2, "-c", "-k", "13", "-w", "5", "-r", "500,5000", "-g", "5000", "-p", "0.05", "-N", "15", "--eqx", str(k108_fa), qfa]
            if sensitive else
            [MINIMAP2, "-cx", "asm20", "-r", "500,5000", "-g", "5000", "-p", "0.1", "-N", "10", "--eqx", str(k108_fa), qfa]
        )
        out = subprocess.check_output(args, text=True, stderr=subprocess.DEVNULL)
    finally:
        try:
            os.unlink(qfa)
        except OSError:
            pass

    q_alns = collections.defaultdict(list)
    for line in out.splitlines():
        p = line.split("\t")
        if len(p) < 12:
            continue
        cg = next((t[5:] for t in p[12:] if t.startswith("cg:Z:")), "")
        q_alns[p[0]].append((int(p[9]), int(p[11]), int(p[2]), int(p[3]), p[4], int(p[7]), int(p[8]), cg))

    results = {}
    for qid, alns in q_alns.items():
        q_len = len(queries[qid])
        # Sort by MAPQ>0 first, then matched bases descending
        alns.sort(key=lambda a: (-(1 if a[1] > 0 else 0), -a[0]))
        used_q = bytearray(q_len)
        arr = bytearray(9472)
        best_strand = alns[0][4]
        for mlen, mapq, qs, qe, strand, ts, te, cg in alns[:10]:
            # Allow opposite-strand blocks only if high-confidence MAPQ>=20 and >=500 bp (e.g. inverted 1q21.3!)
            if strand != best_strand and not (mapq >= 20 and mlen >= 500):
                continue
            # Check how many query bases in [qs, qe) are still unused (prevents a single LTR double-mapping to 5' & 3' LTR!)
            unused = sum(1 for i in range(max(0, qs), min(q_len, qe)) if not used_q[i])
            if unused < max(120, int(0.45 * (qe - qs))):
                continue
            for i in range(max(0, qs), min(q_len, qe)):
                used_q[i] = 1
            if cg:
                rpos = ts
                for n_s, op in CIG_RE.findall(cg):
                    n = int(n_s)
                    if op in ("M", "=", "X") or (op in ("D", "N") and n < 50):
                        for i in range(max(0, rpos), min(9472, rpos + n)):
                            arr[i] = 1
                    if op in ("M", "=", "X", "D", "N"):
                        rpos += n
            else:
                for i in range(max(0, ts), min(9472, te)):
                    arr[i] = 1

        segs = []
        in_s = False
        s0 = 0
        for i, v in enumerate(arr):
            if v and not in_s:
                in_s = True
                s0 = i
            elif not v and in_s:
                in_s = False
                if segs and s0 - segs[-1][1] < 60:
                    segs[-1][1] = i
                elif i - s0 >= 40:
                    segs.append([s0, i])
        if in_s:
            if segs and s0 - segs[-1][1] < 60:
                segs[-1][1] = 9472
            elif 9472 - s0 >= 40:
                segs.append([s0, 9472])

        dels = []
        prev = 0
        for a, b in segs:
            if a - prev >= 60:
                dels.append([prev, a, label_deletion(prev, a)])
            prev = b
        if 9472 - prev >= 60:
            dels.append([prev, 9472, label_deletion(prev, 9472)])
        if segs:
            results[qid] = (segs, dels)
    return results


def fetch_ucsc_dna(chrom: str, s: int, e: int) -> str:
    url = f"https://api.genome.ucsc.edu/getData/sequence?genome=hg38;chrom={chrom};start={s};end={e}"
    return json.loads(subprocess.check_output(["curl", "-fsSL", url], text=True))["dna"].upper()


def fmt_cyto_band(disp: str) -> str:
    m = re.search(r"(\d+[pq]\d+(?:\.\d+)?|[XY][pq]\d+(?:\.\d+)?)", disp or "")
    return m.group(1) if m else ""


def main():
    # =========================================================================
    # 1. Repair hml2_322.json cov / dels + 10p12.1 GRCh38 solo-LTR status
    # =========================================================================
    hml2_path = DATA / "hml2_322.json"
    hml2 = json.loads(hml2_path.read_text())

    # Target all GRCh38 proviruses that showed improvement or missing cov + 1q21.3 + 17p13.1_hg38
    realign_ids = {
        "GEVE_HML-2_chr1_75377926",   # 1p31.1b (+2,868 bp -> recovers T1 Env & 3' LTR!)
        "GEVE_HML-2_chr3_9850283",    # 3p25.3 (+3,550 bp)
        "GEVE_HML-2_chr4_164997603",  # 4q32.3 (+3,668 bp)
        "GEVE_HML-2_chr20_34130670",  # 20q11.22 (+2,323 bp)
        "GEVE_HML-2_chr8_139460830",  # 8q24.3a (+1,301 bp)
        "GEVE_HML-2_chr10_99822183",  # 10q24.2 (+1,059 bp)
        "GEVE_HML-2_chr1_13015320",   # 1p36.21b (+525 bp)
        "GEVE_HML-2_chr1_13354578",   # 1p36.21c (+525 bp)
        "GEVE_HML-2_chr1_150633257",  # 1q21.3 (inverted 2-block HML-2)
        "HML-2_17p13.1_hg38",         # 17p13.1_hg38 (previously cov=None)
    }

    seqs = {}
    for r in hml2:
        if r["id"] in realign_ids:
            seqs[r["id"]] = fetch_ucsc_dna(r["c"], r["s"], r["e"])

    aln_std = align_non_overlapping(K108_FA, seqs, sensitive=False)
    missing = {k: v for k, v in seqs.items() if k not in aln_std or k == "GEVE_HML-2_chr1_150633257"}
    aln_sens = align_non_overlapping(K108_FA, missing, sensitive=True)

    n_hml2_updated = 0
    for r in hml2:
        lid = r["id"]
        if lid == "DISCOV_HERV_K_chr10_26892758_26894437":
            # HML-2_10p12.1: GRCh38 carries a 968 bp LTR5_Hs solo-LTR (+ 711 bp MER34-int); HPRC carries full provirus (719/754)
            r["et"] = "solo_ltr"
            r["cov"] = [[0, 968]]
            r["dels"] = [[968, 9472, "Solo-LTR in GRCh38 (internal gag+pro+pol+env+3' LTR absent, Δ8,504 bp)"]]
            n_hml2_updated += 1
            print(f"  FIXED 10p12.1 ({lid}): et=solo_ltr, cov=[[0, 968]]")
            continue
        if lid in realign_ids:
            res = aln_sens.get(lid) if lid in ("HML-2_17p13.1_hg38", "GEVE_HML-2_chr1_150633257") else aln_std.get(lid)
            if res:
                segs, dels = res
                old_bp = sum(b - a for a, b in (r.get("cov") or []))
                new_bp = sum(b - a for a, b in segs)
                r["cov"] = segs
                r["dels"] = dels
                n_hml2_updated += 1
                print(f"  FIXED {r.get('loc') or lid:20s}: {old_bp:4d} -> {new_bp:4d} bp | cov={segs} | dels={dels}")

    # Verify 0 HML-2 proviruses trigger bogus refDelCohortIntact!
    bogus_refdel = []
    for r in hml2:
        cov = r.get("cov") or []
        rt = r.get("routes") or r.get("routes_all_prv") or r.get("routes_s8") or r.get("frag_routes")
        if not rt or not cov or r.get("et") in ("empty_site", "solo_ltr", "HML2_SOLO_LTR"):
            continue
        is_t1 = r.get("pt") == "Type 1"
        wins = {"gag": (1112, 3112), "pro": (2938, 3918), "pol": (3915, 6500 if is_t1 else 6749), "env": (6792 if is_t1 else 6451, 8550)}
        for g, (w0, w1) in wins.items():
            ov = sum(max(0, min(b, w1) - max(a, w0)) for a, b in cov)
            if ov / (w1 - w0) < 0.35 and (rt.get(g) or 0) > 0:
                bogus_refdel.append((r.get("loc") or r["id"], g, ov / (w1 - w0), rt.get(g)))
    print(f"  Post-fix refDelCohortIntact triggers across all 314 HML-2: {len(bogus_refdel)} {bogus_refdel}")
    hml2_path.write_text(json.dumps(hml2, separators=(",", ":")))

    # =========================================================================
    # 2. Resolve 12/12 HERV_HMM_candidate + classify verified RVT_candidate
    # =========================================================================
    te_loci_path = DATA / "te_loci.json.gz"
    te_orfs_path = DATA / "te_orfs_16013.json.gz"
    nr473_path = DATA / "nonref_herv_473.json.gz"
    l1_path = DATA / "line1_catalog.json.gz"
    hm_path = DATA / "hap_members.json.gz"

    te_loci = json.loads(gzip.open(te_loci_path, "rt").read())
    te_orfs = json.loads(gzip.open(te_orfs_path, "rt").read())
    nr473 = json.loads(gzip.open(nr473_path, "rt").read())
    l1_cat = json.loads(gzip.open(l1_path, "rt").read())
    hm = json.loads(gzip.open(hm_path, "rt").read())
    rvt_cls = json.loads((SCRATCH / "rvt_254_classified.json").read_text())

    # Exact resolutions for all 12 HERV_HMM_candidate loci:
    PURGE_IDS = {
        "DISCOV_HERV_ORF_Discovery_chr3_128694886_128694887",   # +785bp pure Alu SINE, 0 HERV, 0 ORFs
        "DISCOV_HERV_ORF_Discovery_chr3_128695825_128695826",   # duplicate of chr3:128694887 Alu SINE, 0 ORFs
        "DISCOV_HERV_ORF_Discovery_chrX_95139565_95139566",     # +1027bp 87.1% AT simple tandem repeat, 2 aa max ATG
        "DISCOV_RT_Coding_Retroelement_chr18_1840279_1840279",  # 0/588 present, 0 ORFs
    }
    MERGE_MAP = {
        # Exact twin segdup CNV at chr16:72.07Mb (same VCF pos 72074575, +32.3kb HERV-I in HP/HPR CNV)
        "DISCOV_HERV_ORF_Discovery_chr16_72075833_72075834": "DISCOV_HERV_ORF_Discovery_chr16_72074574_72074575",
    }

    HMM_RESOLVE = {
        "DISCOV_HERV_ORF_Discovery_chr1_103626337_103628713": ("HERV_Retroviridae", "ERV1", "MER61-int", "ERV1-other", "MER61-int", "MER61-int 1p21.1"),
        "DISCOV_HERV_ORF_Discovery_chr10_83219152_83223063": ("HERV_Retroviridae", "ERV1", "MER52-int", "ERV1-other", "MER52-int", "MER52-int 10q23.1"),
        "DISCOV_HERV_ORF_Discovery_chr18_51118113_51120128": ("HERV_Retroviridae", "HERV-9", "HERV9NC-int", "HERV-9", "HERV9NC-int", "HERV-9 18q21.2"),
        "DISCOV_HERV_ORF_Discovery_chrY_22372531_22373914": ("HERV_Retroviridae", "HML-5", "HERVK22-int", "HML-5", "HERVK22-int", "HML-5 Yq11.223"),
        "DISCOV_HERV_ORF_Discovery_chr11_71903884_71903885": ("HERV_Retroviridae", "HERV-E", "HERVE-int", "HERV-E", "HERVE-int", "Non-ref HERV-E 11q13.4 (OR7E segdup)"),
        "DISCOV_HERV_ORF_Discovery_chr13_41442561_41442562": ("HERV_Retroviridae", "HERV-E", "HERVE-int", "HERV-E", "HERVE-int", "Non-ref HERV-E 13q14.11 (OR7E segdup)"),
        "DISCOV_HERV_ORF_Discovery_chr14_103240135_103240136": ("HERV_Retroviridae", "HML-3", "HERVK9-int", "HML-3", "HERVK9-int", "Non-ref HML-3 14q32.32"),
        "DISCOV_HERV_ORF_Discovery_chr16_72074574_72074575": ("HERV_Retroviridae", "HERV-I", "HERVI-int", "HERV-I", "HERVI-int", "Non-ref HERV-I 16q22.2 (HP segdup)"),
    }

    SF_TO_FAM = {
        "ERV1_HERVE": "HERV-E",
        "ERV1_HERVH": "HERV-H",
        "ERV1_HERVI": "HERV-I",
        "ERV1_MER4": "MER4",
        "ERV2_HML2": "HML-2",
        "ERV2_HML3": "HML-3",
        "ERV2_HML4": "HML-4",
        "ERV2_HML5": "HML-5",
    }

    # Build locus classification map for RVT_candidate (strict thresholds!)
    rvt_resolved = {}
    for lid, c in rvt_cls.items():
        if lid in PURGE_IDS:
            continue
        if c["cls"] == "LINE1" and c["mlen"] >= 600 and c["ident"] >= 0.85:
            rvt_resolved[lid] = ("NonLTR_Retrotransposon_LINE1", "LINE-1", c["sub"], None, None)
        elif c["cls"] == "HERV" and c["mlen"] >= 1000 and c["ident"] >= 0.85:
            fam = SF_TO_FAM.get(c["sf"], "HERV")
            sub = c["sub"]
            rvt_resolved[lid] = ("HERV_Retroviridae", fam, sub, fam, sub)

    # Apply purges, merges, and classifications to te_loci
    n_purged = 0
    n_merged = 0
    n_hmm_res = 0
    n_rvt_l1 = 0
    n_rvt_herv = 0
    new_te_loci = []
    locus_new_meta = {}  # lid -> (cls, fam, sub)

    for r in te_loci:
        lid = r["id"]
        if lid in PURGE_IDS:
            n_purged += 1
            continue
        if lid in MERGE_MAP:
            n_merged += 1
            continue
        if lid in HMM_RESOLVE:
            cls_, fam_, sub_, rm_cl, rm_sub, disp_ = HMM_RESOLVE[lid]
            r["cls"] = cls_
            r["fam"] = fam_
            r["sub"] = sub_
            r["rm424_clade"] = rm_cl
            r["rm424_sub"] = rm_sub
            r["disp"] = disp_
            locus_new_meta[lid] = (cls_, fam_, sub_)
            n_hmm_res += 1
        elif lid in rvt_resolved:
            cls_, fam_, sub_, rm_cl, rm_sub = rvt_resolved[lid]
            band = fmt_cyto_band(r.get("disp", ""))
            is_big = (r.get("ins_bp") or 0) > 8000
            r["cls"] = cls_
            r["fam"] = fam_
            r["sub"] = sub_
            if rm_cl:
                r["rm424_clade"] = rm_cl
                r["rm424_sub"] = rm_sub
            if cls_ == "NonLTR_Retrotransposon_LINE1":
                r["disp"] = f"Non-ref {sub_} {band}".strip() + (" (segdup CNV)" if is_big else "")
                n_rvt_l1 += 1
            else:
                r["disp"] = f"Non-ref {fam_} ({sub_}) {band}".strip() + (" (segdup CNV)" if is_big else "")
                n_rvt_herv += 1
            locus_new_meta[lid] = (cls_, fam_, sub_)
        new_te_loci.append(r)

    # Remap / purge / sync te_orfs_16013.json.gz
    new_te_orfs = []
    seen_orf_keys = set()
    n_orf_purged = 0
    n_orf_reclassified = 0
    for o in te_orfs:
        lid = o["lid"]
        if lid in PURGE_IDS:
            n_orf_purged += 1
            continue
        if lid in MERGE_MAP:
            lid = MERGE_MAP[lid]
            o["lid"] = lid
        if lid in locus_new_meta:
            cls_, fam_, sub_ = locus_new_meta[lid]
            o["cls"] = cls_
            o["fam"] = fam_
            o["sub"] = sub_
            n_orf_reclassified += 1
        okey = (o["lid"], o.get("ft"), o.get("dom"), o.get("mod_aa"))
        if okey in seen_orf_keys:
            continue
        seen_orf_keys.add(okey)
        new_te_orfs.append(o)

    # Add clean line1_catalog entries for newly promoted pure LINE-1 loci (ins_bp <= 8000) not already in line1_catalog!
    existing_l1 = {x["lid"] for x in l1_cat}
    orfs_by_lid = collections.defaultdict(list)
    for o in new_te_orfs:
        orfs_by_lid[o["lid"]].append(o)

    n_l1_added = 0
    for r in new_te_loci:
        lid = r["id"]
        if lid in rvt_resolved and r["cls"] == "NonLTR_Retrotransposon_LINE1" and lid not in existing_l1:
            if (r.get("ins_bp") or 0) > 8000:
                continue  # segdup CNV carrying an L1; keep in te_loci, don't inflate canonical LINE-1 retrotransposition catalog
            os_ = orfs_by_lid.get(lid, [])
            o1 = next((o for o in os_ if o.get("ft") == "orf1p"), None)
            o2_cands = [o for o in os_ if o.get("ft") in ("orf2p", "pol", "orf2p_en")]
            o2 = max(o2_cands, key=lambda o: (o.get("mod_aa") or 0, o.get("n_int") or 0)) if o2_cands else None
            o1h = int(o1.get("n_int") or 0) if o1 else 0
            o1aa = int(o1.get("mod_aa") or 0) if o1 else 0
            o2h = int(o2.get("n_int") or 0) if o2 else 0
            o2aa = int(o2.get("mod_aa") or 0) if o2 else 0
            if o1aa >= 300 and o2aa >= 1150 and o1h > 0 and o2h > 0:
                tier = "FULL_DUAL_INTACT_RC"
            elif o2aa >= 1150 and o2h > 0:
                tier = "ORF2_ONLY_INTACT"
            elif o1aa >= 300 and o1h > 0:
                tier = "ORF1_ONLY_INTACT"
            elif o1h > 0 or o2h > 0:
                tier = "PARTIAL_OR_FRAGMENT"
            else:
                tier = "DISRUPTED"
            l1_cat.append({
                "lid": lid,
                "c": r["c"],
                "s": r["s"],
                "e": r["e"],
                "st": r.get("st") or "+",
                "sub": r["sub"],
                "tier": tier,
                "o1h": o1h,
                "o1aa": o1aa,
                "o2h": o2h,
                "o2aa": o2aa,
                "af": r.get("pf"),
                "afr": None, "amr": None, "eas": None, "eur": None, "sas": None,
                "fst": r.get("fst"), "r2": r.get("r2"),
            })
            existing_l1.add(lid)
            n_l1_added += 1

    # Sync nonref_herv_473.json.gz (update cls/sub on classified HERVs, purge non-HERV false positives)
    nr_purge_coords = {("chr3", 128694886), ("chrX", 95139565)}
    nr_reclass = {
        ("chr11", 71903884): ("HERV-E", "HERVE-int"),
        ("chr13", 41442561): ("HERV-E", "HERVE-int"),
        ("chr14", 103240135): ("HML-3", "HERVK9-int"),
        ("chr16", 72074574): ("HERV-I", "HERVI-int"),
    }
    new_nr473 = []
    n_nr_purged = 0
    n_nr_reclass = 0
    for rec in nr473:
        ck = (rec.get("c"), rec.get("s"))
        if ck in nr_purge_coords:
            n_nr_purged += 1
            continue
        if ck in nr_reclass:
            rec["cls"], rec["sub"] = nr_reclass[ck]
            n_nr_reclass += 1
        new_nr473.append(rec)

    # Clean purged/merged IDs from hap_members.json.gz so no orphan picker entries remain
    removed_ids = PURGE_IDS | set(MERGE_MAP.keys())
    for sec in ("pres", "orfs", "hp2", "poly", "wh_pres", "wh_orfs", "wh_splits"):
        if isinstance(hm.get(sec), dict):
            for k in list(hm[sec].keys()):
                base = k.split("|")[0]
                if base in removed_ids or k in removed_ids:
                    del hm[sec][k]

    # Write all updated compressed data files
    with gzip.open(te_loci_path, "wt") as f:
        json.dump(new_te_loci, f, separators=(",", ":"))
    with gzip.open(te_orfs_path, "wt") as f:
        json.dump(new_te_orfs, f, separators=(",", ":"))
    with gzip.open(l1_path, "wt") as f:
        json.dump(l1_cat, f, separators=(",", ":"))
    with gzip.open(nr473_path, "wt") as f:
        json.dump(new_nr473, f, separators=(",", ":"))
    with gzip.open(hm_path, "wt") as f:
        json.dump(hm, f, separators=(",", ":"))

    rem_hmm = sum(1 for r in new_te_loci if r.get("sub") == "HERV_HMM_candidate" or r.get("fam") == "HERV_ORF_Discovery")
    rem_rvt = sum(1 for r in new_te_loci if r.get("sub") == "RVT_candidate" or r.get("fam") == "RT_Coding_Retroelement")
    print(f"\n=== SUMMARY ===")
    print(f"  HML-2 cov/dels/10p12.1 updated: {n_hml2_updated}")
    print(f"  te_loci: {len(te_loci)} -> {len(new_te_loci)} (purged={n_purged}, merged={n_merged})")
    print(f"  HERV_HMM_candidate resolved: {n_hmm_res} (+3 purged, +1 merged) -> remaining: {rem_hmm}")
    print(f"  RVT_candidate resolved: {n_rvt_l1} LINE-1 + {n_rvt_herv} HERV (+1 purged) -> remaining: {rem_rvt}")
    print(f"  te_orfs: {len(te_orfs)} -> {len(new_te_orfs)} (purged={n_orf_purged}, reclassified={n_orf_reclassified})")
    print(f"  line1_catalog: +{n_l1_added} newly promoted LINE-1s (total {len(l1_cat)})")
    print(f"  nonref_herv_473: {len(nr473)} -> {len(new_nr473)} (purged={n_nr_purged}, reclassified={n_nr_reclass})")


if __name__ == "__main__":
    main()
