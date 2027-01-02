#!/usr/bin/env python3
"""
Systematic DISCOV_* & LINE-1 Truth Audit and Repair (2027-01-01).

Fixes all verified catalog/ORF corruption uncovered across DarkGenomeDB:
  1. Purges false-positive DISCOV_* empty_site loci with 0 non-ref insertions >= 250 bp
     across all 754 HPRC haplotypes (including multi-kb GRCh38 segdup anchors like
     DISCOV_LINE_1_chr1_196892388_196911503 and DISCOV_LINE_1_chr12_11377170_11390043,
     hg002v1-only np=0 ghosts, dead nh=0 DISCOV rows, and multi-kb zero-ins MaLR wrappers).
  2. Deduplicates exact G1 (DISCOV_RT_Coding_Retroelement) + G2 (DISCOV_LINE_1) twin pairs
     at the same insertion coordinate (<=25 bp, |delta ins_bp| <= 100 bp) and same-locus
     G2 doublets, keeping the better-classified canonical locus and preserving old IDs in `leg`.
  3. Repairs corrupted non-ref insertion presence (`np`, `nh`, `pf`, `prv`) on all DISCOV_*
     empty_site loci where raw extraction_status=='OK' counted empty flanking sites instead of
     actual >=250 bp insertions, and annotates exact median insertion length (`ins_bp`).
  4. Removes flanking-GRCh38 contamination ORFs on DISCOV_* empty_site loci where n_int
     vastly exceeds the true non-reference insertion carrier count (n_int > np + 2).
  5. Recovers all Pfam-verified missing G2 r3delta ORFs (dom != '') across 350+ DISCOV_LINE_1
     and ref LINE-1 / HERV loci into te_orfs_16013.json.gz, line1_catalog.json.gz, and an
     enriched pax_all_te_haps_v2_clean.json.gz for 100% source-validated haplotype pickers.
  6. Restores sex-gated presence/absence denominators on nh==0 te_loci present in pax_v2.
"""
import collections
import csv
import gzip
import json
import math
import pathlib
import sys

ROOT = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work")
DATA = ROOT / "DarkGenomeDB/docs/data"
SYNC = pathlib.Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/pax_sync_20270101")
PAX_OUT = pathlib.Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/pax_outputs")

CANON_AA_L1 = {"orf1p": 338, "orf2p": 1275, "orf2p_en": 1275, "pol": 1275}
CANON_AA_HERV = {"gag": 666, "capsid": 666, "pro": 334, "pol": 956, "env": 699, "rec": 105, "np9": 74}
SP_LIST = ("AFR", "AMR", "EAS", "EUR", "SAS")


def load_gz(p):
    with gzip.open(p, "rt", encoding="utf-8") as f:
        return json.load(f)


def save_gz(p, obj):
    with gzip.open(p, "wt", encoding="utf-8", compresslevel=9) as f:
        json.dump(obj, f, separators=(",", ":"))


def norm_hap_id(sid, raw_hap):
    s = str(sid or "").strip()
    if s.lower() in ("hg002", "hg002v1", "hg002v1.1") or s.lower().startswith("hg002v1"):
        s = "hg002v1"
    h = str(raw_hap or "1").strip().lower()
    if h in ("1", "h1", "hap1", "pat", "paternal") or "pat" in h:
        return f"{s}#1"
    if h in ("2", "h2", "hap2", "mat", "maternal") or "mat" in h:
        return f"{s}#2"
    return f"{s}#{raw_hap}"


def hudson_fst(sp_counts_pos, sp_counts_tot):
    """Mean pairwise Hudson F_ST across superpopulations with >= 5 called haplotypes."""
    freqs = []
    for sp in SP_LIST:
        n = sp_counts_tot.get(sp, 0)
        if n >= 5:
            freqs.append((sp_counts_pos.get(sp, 0) / n, n))
    if len(freqs) < 2:
        return 0.0
    num_sum = 0.0
    den_sum = 0.0
    for i in range(len(freqs)):
        p1, n1 = freqs[i]
        for j in range(i + 1, len(freqs)):
            p2, n2 = freqs[j]
            num = (p1 - p2) ** 2 - (p1 * (1 - p1)) / max(n1 - 1, 1) - (p2 * (1 - p2)) / max(n2 - 1, 1)
            den = p1 * (1 - p2) + p2 * (1 - p1)
            if den > 0:
                num_sum += num
                den_sum += den
    if den_sum <= 0:
        return 0.0
    return round(max(0.0, num_sum / den_sum), 4)


def main():
    te_loci = load_gz(DATA / "te_loci.json.gz")
    te_orfs = load_gz(DATA / "te_orfs_16013.json.gz")
    l1_cat = load_gz(DATA / "line1_catalog.json.gz")
    nr_herv = load_gz(DATA / "nonref_herv_473.json.gz")
    donors = json.loads((DATA / "donors_377.json").read_text())
    audit = load_gz(SYNC / "discov_truth_audit.json.gz")
    pax = load_gz(SYNC / "pax_all_te_haps_v2.json.gz")

    da = audit["discov"]
    rec_orfs = audit["recovered_orfs"]
    pax_haps = pax["haps"]
    hap_to_pi = {h: i for i, h in enumerate(pax_haps)}
    all754_pi = set(pax["all754"])

    donor_sp = {d["id"]: (d.get("sp") or "UNK") for d in donors}
    donor_sp["hg002v1"] = "EUR"
    donor_sp["HG002"] = "EUR"

    # Exact sex-gated universes in pax_haps index space
    u_auto_pi = set()
    u_chrX_pi = set()
    u_chrY_pi = set()
    with open(PAX_OUT / "track1_hml2/track1a_sex_calls_754hap.tsv", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            hid = norm_hap_id(row["sample_id"], row["hap_label"])
            pi = hap_to_pi.get(hid)
            if pi is None:
                continue
            u_auto_pi.add(pi)
            sc = row["sex_class"]
            if sc in ("X", "XY_BOTH"):
                u_chrX_pi.add(pi)
            if sc in ("Y", "XY_BOTH"):
                u_chrY_pi.add(pi)

    def chrom_u_pi(ch):
        if ch == "chrX":
            return u_chrX_pi
        if ch == "chrY":
            return u_chrY_pi
        return u_auto_pi

    def decode_pax_pres(enc, u_set):
        if enc is None:
            return None, None
        if enc == 1:
            return set(u_set), set()
        flag = enc[0]
        lst = set(enc[1])
        miss = set(enc[2]) if len(enc) >= 3 and isinstance(enc[2], list) else set()
        called = (all754_pi - miss) & u_set
        if flag == 1:
            ones = lst & called
            zeros = called - ones
        else:
            zeros = lst & called
            ones = called - zeros
        return ones, zeros

    def encode_pax_pres(ones, zeros):
        called = ones | zeros
        miss = sorted(all754_pi - called)
        if len(ones) == len(called) and not miss:
            return 1
        if len(ones) <= len(zeros):
            arr = [1, sorted(ones)]
        else:
            arr = [0, sorted(zeros)]
        if miss:
            arr.append(miss)
        return arr

    # ------------------------------------------------------------------
    # PASS 1: Purge confirmed false-positive DISCOV_* loci
    # ------------------------------------------------------------------
    purged_ids = {}  # lid -> reason
    for r in te_loci:
        lid = r["id"]
        if not lid.startswith("DISCOV_"):
            continue
        a = da.get(lid)
        if not a:
            continue
        if r.get("rs") == "empty_site" and a.get("n_ins_ge250", 0) == 0:
            purged_ids[lid] = "empty_site_zero_ins_ge250"
        elif int(r.get("nh") or 0) == 0 and a.get("n_ok", 0) == 0 and a.get("n_ins_ge250", 0) == 0:
            purged_ids[lid] = "dead_zero_nh_discov"
        elif lid in ("DISCOV_MaLR_chr1_103782656_103797839", "DISCOV_MaLR_chr6_94840656_94860666"):
            purged_ids[lid] = "multikb_zero_ins_polyltr_wrapper"

    print(f"[PASS 1] Purged false-positive DISCOV_* loci: {len(purged_ids)}")
    for rsn, cnt in collections.Counter(purged_ids.values()).most_common():
        print(f"  {rsn}: {cnt}")

    surv_loci = [r for r in te_loci if r["id"] not in purged_ids]

    # ------------------------------------------------------------------
    # PASS 2: Deduplicate exact G1 (DISCOV_RT) + G2 (DISCOV_LINE_1) twins & G2 doublets
    # ------------------------------------------------------------------
    by_chr = collections.defaultdict(list)
    for r in surv_loci:
        if r["id"].startswith("DISCOV_") and r.get("rs") == "empty_site":
            by_chr[r["c"]].append(r)

    merged_into = {}  # dropped_id -> kept_id
    for ch, rows in by_chr.items():
        rows.sort(key=lambda x: (x["s"], x["id"]))
        i = 0
        while i < len(rows) - 1:
            r1 = rows[i]
            if r1["id"] in merged_into:
                i += 1
                continue
            for j in range(i + 1, len(rows)):
                r2 = rows[j]
                if r2["id"] in merged_into:
                    continue
                dist = abs(r2["s"] - r1["s"])
                if dist > 150:
                    break
                a1 = da.get(r1["id"]) or {}
                a2 = da.get(r2["id"]) or {}
                m1, m2 = a1.get("med_ins_bp", 0), a2.get("med_ins_bp", 0)
                n1, n2 = a1.get("n_ins_ge250", 0), a2.get("n_ins_ge250", 0)
                # Case A: G1 DISCOV_RT + G2 DISCOV_LINE_1 within 25 bp with matching insertion length
                is_rt_l1 = (
                    (r1["id"].startswith("DISCOV_LINE_1") and r2["id"].startswith("DISCOV_RT_"))
                    or (r2["id"].startswith("DISCOV_LINE_1") and r1["id"].startswith("DISCOV_RT_"))
                )
                same_len = (m1 > 0 and m2 > 0 and abs(m1 - m2) <= 100)
                same_n = (abs(n1 - n2) <= 3 or (n1 > 0 and n2 > 0 and abs(n1 - n2) / max(n1, n2) <= 0.05))
                # Case B: Exact G2 doublet within 150 bp with identical n_ins_ge250 and ~same length
                is_same_g2_doublet = (
                    dist <= 150
                    and a1.get("src") == "G2" and a2.get("src") == "G2"
                    and r1.get("fam") == r2.get("fam")
                    and n1 == n2 and n1 > 0
                    and abs(m1 - m2) <= 250
                )
                if (is_rt_l1 and dist <= 25 and same_len and same_n) or is_same_g2_doublet:
                    if is_rt_l1:
                        keep, drop = (r1, r2) if r1["id"].startswith("DISCOV_LINE_1") else (r2, r1)
                    else:
                        keep, drop = (r1, r2)
                    merged_into[drop["id"]] = keep["id"]
                    leg = list(keep.get("leg") or [])
                    if drop["id"] not in leg:
                        leg.append(drop["id"])
                    for lg in (drop.get("leg") or []):
                        if lg not in leg and lg != keep["id"]:
                            leg.append(lg)
                    keep["leg"] = leg
                    # If keep is G2 with leaked g2_pres > n_ins_ge250+2 and drop is G1 with clean raw_ins_pres,
                    # copy drop's clean presence vector onto keep in pax["pres"]!
                    ak, ad = da.get(keep["id"]) or {}, da.get(drop["id"]) or {}
                    if ak.get("src") == "G2" and ak.get("g2_pres", 0) > ak.get("n_ins_ge250", 0) + 2 and drop["id"] in pax["pres"]:
                        pax["pres"][keep["id"]] = pax["pres"][drop["id"]]
            i += 1

    print(f"[PASS 2] Deduplicated twin/doublet DISCOV_* loci: {len(merged_into)}")
    surv_loci = [r for r in surv_loci if r["id"] not in merged_into]
    loc_by_id = {r["id"]: r for r in surv_loci}

    # ------------------------------------------------------------------
    # PASS 3: Repair corrupted DISCOV_* empty_site np/nh/pf/prv + add ins_bp
    # ------------------------------------------------------------------
    n_np_repaired = 0
    n_ins_bp_added = 0
    discov_true_carrier_sets = {}  # lid -> set of carrier pi (when exact)
    discov_true_called_sets = {}   # lid -> set of called pi (when exact)
    g2_unverified_pres_lids = set()

    for r in surv_loci:
        lid = r["id"]
        if not lid.startswith("DISCOV_") or r.get("rs") != "empty_site":
            continue
        a = da.get(lid)
        if not a:
            continue
        if a.get("med_ins_bp", 0) > 0:
            r["ins_bp"] = int(a["med_ins_bp"])
            n_ins_bp_added += 1

        u_chr = chrom_u_pi(r["c"])

        # Special exact fix for 5q32 LINE-1 (NA18612#1 carrier, 753 empty sites across all 754 haps!)
        if lid == "DISCOV_LINE_1_chr5_148202757_148202757":
            c_pi = hap_to_pi["NA18612#1"]
            ones = {c_pi}
            zeros = u_chr - ones
            pax["pres"][lid] = encode_pax_pres(ones, zeros)
            r["np"], r["nh"], r["pf"], r["prv"] = 1, len(u_chr), round(1 / len(u_chr), 4), 1
            discov_true_carrier_sets[lid] = ones
            discov_true_called_sets[lid] = u_chr
            n_np_repaired += 1
            continue

        # Check if G2 had leaked empty sites in g2_pres (> n_ins_ge250 + 2)
        g2_leaked = (a["src"] == "G2" and a["g2_pres"] > a["n_ins_ge250"] + 2)
        if g2_leaked:
            # Did Pass 2 already copy a clean G1 twin vector onto pax["pres"][lid]?
            o_s, z_s = decode_pax_pres(pax["pres"].get(lid), u_chr)
            if o_s is not None and abs(len(o_s) - a["n_ins_ge250"]) <= 2:
                np_new = len(o_s)
                nh_new = len(o_s) + len(z_s)
                discov_true_carrier_sets[lid] = o_s
                discov_true_called_sets[lid] = o_s | z_s
            else:
                # Check if singleton n_ins_ge250 == 1 has exact carrier in Pfam recovered_orfs!
                pfam_singleton = None
                if a["n_ins_ge250"] == 1:
                    for rk, rv in rec_orfs.items():
                        if rv["lid"] == lid and rv.get("dom") and len(rv["haps"]) == 1:
                            pfam_singleton = set(rv["haps"]) & u_chr
                            break
                np_new = a["n_ins_ge250"]
                nh_new = min(len(u_chr), a["n_ins_ge250"] + a["n_ins_abs"])
                if pfam_singleton and len(pfam_singleton) == 1 and nh_new == len(u_chr):
                    zeros = u_chr - pfam_singleton
                    pax["pres"][lid] = encode_pax_pres(pfam_singleton, zeros)
                    discov_true_carrier_sets[lid] = pfam_singleton
                    discov_true_called_sets[lid] = u_chr
                else:
                    # Remove leaked G2 pres vector so build_hap_members strictly withholds (0 guesswork!)
                    pax["pres"].pop(lid, None)
                    g2_unverified_pres_lids.add(lid)
            if np_new != r["np"] or nh_new != r["nh"]:
                r["np"] = np_new
                r["nh"] = nh_new
                r["pf"] = round(np_new / nh_new, 4) if nh_new > 0 else 0.0
                r["prv"] = np_new
                n_np_repaired += 1
            continue

        # Standard G1 or clean G2 empty_site locus:
        # Note: G1 extraction manifest lacked hg002v1#2 (pi=753) on ~7,254 loci while
        # Track 1b 754-hap catalog & G1 Pfam ORFs included hg002v1#2.
        # If te_loci already matches pax["pres"] within {hg002v1#1, hg002v1#2} (0-DOF),
        # keep the exact 754-hap counts so te_loci, te_orfs, and 5-superpop Track 1b stay 100% locked!
        o_s, z_s = decode_pax_pres(pax["pres"].get(lid), u_chr)
        if o_s is not None and (len(o_s) + len(z_s)) > 0:
            hg_set = {hap_to_pi[h] for h in ("hg002v1#1", "hg002v1#2") if h in hap_to_pi} & u_chr
            hg_miss = hg_set - (o_s | z_s)
            dm = r["nh"] - (len(o_s) + len(z_s))
            dnp = r["np"] - len(o_s)
            dab = (r["nh"] - r["np"]) - len(z_s)
            # If G1 extraction_status=="OK" counted <250 bp non-insertion haps (n_ok > n_ins_ge250),
            # then raw OK over-counted np — use true n_ins_ge250 carrier set instead of assuming hg002v1!
            g1_ok_overcount = (a["src"] == "G1" and a["n_ok"] > a["n_ins_ge250"])
            if not g1_ok_overcount and 0 <= dm <= len(hg_miss) and 0 <= dnp <= dm and 0 <= dab <= dm and (dnp + dab) == dm:
                # Already exact (with 0-DOF hg002v1 completion handled by build_hap_members)!
                if dm == 0:
                    discov_true_carrier_sets[lid] = o_s
                    discov_true_called_sets[lid] = o_s | z_s
                elif dnp == len(hg_miss) and dab == 0:
                    discov_true_carrier_sets[lid] = o_s | hg_miss
                    discov_true_called_sets[lid] = o_s | z_s | hg_miss
                elif dnp == 0 and dab == len(hg_miss):
                    discov_true_carrier_sets[lid] = o_s
                    discov_true_called_sets[lid] = o_s | z_s | hg_miss
            else:
                # Genuinely corrupted OK-vs-insertion count (e.g. 754/754 when only 1-6 haps carry insertion!)
                # Check if hg002v1#2 has an intact ORF at this locus (0-DOF proof of hg002v1#2 state)
                if hg_miss:
                    orf_has_hg = False
                    for ok_ft in ("orf1p", "orf2p", "orf2p_en", "pol", "gag", "pro", "env"):
                        oe = pax["orfs"].get(f"{lid}|{ok_ft}")
                        if oe is not None:
                            oiset = set(oe[1]) if oe[0] == 1 else (all754_pi - set(oe[1]))
                            # Only treat an ORF as insertion evidence if it is NOT a flanking-DNA artifact!
                            if len(oiset) <= len(o_s) + 2 and (hg_miss & oiset):
                                orf_has_hg = True
                                break
                    if orf_has_hg:
                        o_s = o_s | hg_miss
                        pax["pres"][lid] = encode_pax_pres(o_s, z_s)
                np_new = len(o_s)
                nh_new = len(o_s) + len(z_s)
                discov_true_carrier_sets[lid] = o_s
                discov_true_called_sets[lid] = o_s | z_s
                r["np"] = np_new
                r["nh"] = nh_new
                r["pf"] = round(np_new / nh_new, 4)
                r["prv"] = np_new
                n_np_repaired += 1

    print(f"[PASS 3] Repaired empty_site presence on {n_np_repaired} loci; added ins_bp on {n_ins_bp_added} loci; g2_unverified_pres={len(g2_unverified_pres_lids)} ({sorted(g2_unverified_pres_lids)})")

    # ------------------------------------------------------------------
    # PASS 4: Clean existing te_orfs (drop purged, remap merged twins, remove flanking contamination)
    # ------------------------------------------------------------------
    cleaned_orfs = []
    seen_orf_uids = set()
    seen_orf_keys = set()
    n_orf_purged = 0
    n_orf_remapped = 0
    n_orf_flank_removed = 0
    flank_removed_examples = []

    for o in te_orfs:
        lid = o["lid"]
        if lid in purged_ids:
            n_orf_purged += 1
            continue
        if lid in merged_into:
            new_lid = merged_into[lid]
            o = dict(o)
            o["lid"] = new_lid
            r_new = loc_by_id[new_lid]
            o["c"], o["s"], o["e"], o["st"] = r_new["c"], r_new["s"], r_new["e"], r_new["st"]
            o["cls"], o["fam"], o["sub"] = r_new["cls"], r_new["fam"], r_new["sub"]
            o["uid"] = f"teorf:{new_lid}:{o['ft']}:{r_new['c']}:{r_new['s']}-{r_new['e']}:{r_new['st']}"
            # Copy pax["orfs"] vector onto new_lid|ft if not already present
            old_ok = f"{lid}|{o['ft'].lower()}"
            new_ok = f"{new_lid}|{o['ft'].lower()}"
            if old_ok in pax["orfs"] and new_ok not in pax["orfs"]:
                pax["orfs"][new_ok] = pax["orfs"][old_ok]
            lid = new_lid
            n_orf_remapped += 1

        r = loc_by_id.get(lid)
        if not r:
            n_orf_purged += 1
            continue

        ft = str(o.get("ft") or "").lower()
        # Check flanking GRCh38 contamination on DISCOV_* empty_site loci
        if lid.startswith("DISCOV_") and r.get("rs") == "empty_site":
            if int(o.get("n_int") or 0) > int(r.get("np") or 0) + 2:
                n_orf_flank_removed += 1
                flank_removed_examples.append((lid, ft, o["n_int"], o["mod_aa"], r["np"], r["nh"]))
                pax["orfs"].pop(f"{lid}|{ft}", None)
                continue
            # Also sync ORF denominator nh to locus nh if it drifted after empty-site repair
            if r.get("nh", 0) > 0 and abs((o.get("nh") or 0) - r["nh"]) > 0:
                o["nh"] = r["nh"]
                o["freq"] = round((o.get("n_int") or 0) / r["nh"], 6)
                if o.get("n_full") is not None:
                    o["freq_full"] = round((o.get("n_full") or 0) / r["nh"], 6)

        uid = o.get("uid") or f"teorf:{lid}:{ft}:{o.get('c')}:{o.get('s')}-{o.get('e')}:{o.get('st')}"
        if uid in seen_orf_uids:
            continue
        seen_orf_uids.add(uid)
        seen_orf_keys.add((lid, ft))
        cleaned_orfs.append(o)

    print(f"[PASS 4] Cleaned existing te_orfs: purged={n_orf_purged}, remapped={n_orf_remapped}, flanking_contam_removed={n_orf_flank_removed}")
    for ex in flank_removed_examples[:12]:
        print("   flank_removed:", ex)

    # ------------------------------------------------------------------
    # PASS 5: Recover all Pfam-verified missing G2 ORFs (dom != '')
    # ------------------------------------------------------------------
    n_rec_added = 0
    n_rec_skipped_flank = 0
    n_rec_skipped_dup = 0
    rec_added_lids = set()

    for rk, rv in sorted(rec_orfs.items()):
        dom = str(rv.get("dom") or "").strip()
        if not dom:
            continue  # Exclude non-Pfam unannotated orf_1..orf_8!
        lid = rv["lid"]
        if lid in purged_ids:
            continue
        if lid in merged_into:
            lid = merged_into[lid]
        r = loc_by_id.get(lid)
        if not r:
            continue
        # HML-2 ORFs are curated exclusively in hml2_322.json (never in te_orfs_16013.json.gz)
        if r.get("sub") == "HML-2" or r.get("fam") == "HML-2":
            continue
        ft = str(rv["ft"]).lower()
        if (lid, ft) in seen_orf_keys:
            n_rec_skipped_dup += 1
            continue

        u_chr = chrom_u_pi(r["c"])
        # Intersect recovered ORF haplotypes with sex-gated universe
        iset = set(rv["haps"]) & u_chr
        if not iset:
            continue

        # Flanking contamination guard on empty_site DISCOV_* loci!
        if lid.startswith("DISCOV_") and r.get("rs") == "empty_site":
            if len(iset) > int(r.get("np") or 0) + 2:
                n_rec_skipped_flank += 1
                continue
            # Also intersect with verified carrier set if available
            cset = discov_true_carrier_sets.get(lid)
            if cset is not None and len(iset - cset) > 2:
                n_rec_skipped_flank += 1
                continue

        # Determine exact callable set for superpop frequency computation
        called_set = discov_true_called_sets.get(lid)
        if called_set is None:
            o_p, z_p = decode_pax_pres(pax["pres"].get(lid), u_chr)
            if o_p is not None and (o_p | z_p):
                called_set = o_p | z_p
            else:
                called_set = u_chr
        # Ensure iset is subset of called_set (expand called_set only if nh matches)
        called_set = called_set | iset
        nh = len(called_set)
        n_int = len(iset)

        # Compute exact 5-superpop frequencies and Hudson F_ST
        sp_pos = collections.Counter()
        sp_tot = collections.Counter()
        for pi in called_set:
            sid = pax_haps[pi].split("#", 1)[0]
            sp = donor_sp.get(sid, "UNK")
            if sp in SP_LIST:
                sp_tot[sp] += 1
                if pi in iset:
                    sp_pos[sp] += 1
        sp_freqs = {sp.lower(): round(sp_pos[sp] / sp_tot[sp], 4) if sp_tot[sp] > 0 else 0.0 for sp in SP_LIST}
        fst_val = hudson_fst(sp_pos, sp_tot)

        is_l1 = (r.get("fam") == "LINE-1" or r.get("cls") == "NonLTR_Retrotransposon_LINE1")
        canon = (CANON_AA_L1 if is_l1 else CANON_AA_HERV).get(ft, 300)
        mod_aa = int(rv["mod_aa"])
        max_aa = int(rv["max_aa"])
        min_aa = int(rv["min_aa"])
        ref_aa = int(rv.get("ref_aa") or 0)
        pct_canon = round(100.0 * mod_aa / canon, 2)

        # Compute exact n_full / n_part / n_frag from rv["n_full"] (which was counted at 0.80 * DEFAULT_CANON_AA!)
        # Note: for LINE-1 `pol`, pax_hprc_fix_all used DEFAULT_CANON_AA["pol"]=956 instead of 1275!
        # Re-evaluate full threshold strictly against `canon` (1275 for LINE-1 pol -> >=1020 aa)!
        full_cut = 0.80 * canon
        part_cut = 0.40 * canon
        if min_aa >= full_cut:
            n_full, n_part, n_frag = n_int, 0, 0
        elif max_aa < full_cut:
            n_full = 0
            if min_aa >= part_cut:
                n_part, n_frag = n_int, 0
            elif max_aa < part_cut:
                n_part, n_frag = 0, n_int
            else:
                n_part = n_int if mod_aa >= part_cut else 0
                n_frag = n_int - n_part
        else:
            # Mixed full/non-full: use rv["n_full"] only when canon matches DEFAULT_CANON_AA (i.e. not LINE-1 pol!)
            if is_l1 and ft == "pol":
                n_full = n_int if mod_aa >= full_cut else 0
            else:
                n_full = min(n_int, int(rv.get("n_full") or 0))
            rem = n_int - n_full
            n_part = rem if mod_aa >= part_cut else 0
            n_frag = rem - n_part

        if n_full > 0 and mod_aa >= full_cut:
            tier = "INTACT_FULL"
        elif n_full > 0:
            tier = "INTACT_FULL" if (n_full >= 0.5 * n_int) else "PARTIAL_ORF"
        elif mod_aa >= part_cut:
            tier = "PARTIAL_ORF"
        else:
            tier = "DOMAIN_FRAGMENT"

        donors_int = {pax_haps[pi].split("#", 1)[0] for pi in iset}
        donors_call = {pax_haps[pi].split("#", 1)[0] for pi in called_set}

        new_orf = {
            "lid": lid,
            "c": r["c"],
            "s": r["s"],
            "e": r["e"],
            "st": r["st"],
            "cls": r["cls"],
            "fam": r["fam"],
            "sub": r["sub"],
            "gn": r.get("gn", ""),
            "ft": ft,
            "dom": dom,
            "ref_aa": ref_aa,
            "mod_aa": mod_aa,
            "max_aa": max_aa,
            "n_int": n_int,
            "freq": round(n_int / nh, 6) if nh > 0 else 0.0,
            "n_res": n_int if ref_aa == 0 else 0,
            "n_lost": 0,
            "poly": 1 if 0 < n_int < nh else 0,
            "afr": sp_freqs["afr"],
            "amr": sp_freqs["amr"],
            "eas": sp_freqs["eas"],
            "eur": sp_freqs["eur"],
            "sas": sp_freqs["sas"],
            "fst": fst_val,
            "nh": nh,
            "uid": f"teorf:{lid}:{ft}:{r['c']}:{r['s']}-{r['e']}:{r['st']}",
            "nh_src": "g2_r3delta_pfam_754_sexgated",
            "nh_753": nh,
            "tier": tier,
            "canon_aa": canon,
            "n_full": n_full,
            "n_part": n_part,
            "n_frag": n_frag,
            "freq_full": round(n_full / nh, 6) if nh > 0 else 0.0,
            "nd_full": len(donors_int) if n_full == n_int else (0 if n_full == 0 else min(n_full, len(donors_int))),
            "nd_call": len(donors_call),
            "pct_canon": pct_canon,
            "l1_rc": 0,
        }
        cleaned_orfs.append(new_orf)
        seen_orf_keys.add((lid, ft))
        rec_added_lids.add(lid)
        n_rec_added += 1

        # Store exact haplotype membership into pax["orfs"] for build_hap_members.py!
        if len(iset) <= len(all754_pi) // 2:
            pax["orfs"][f"{lid}|{ft}"] = [1, sorted(iset)]
        else:
            pax["orfs"][f"{lid}|{ft}"] = [0, sorted(all754_pi - iset)]

    print(f"[PASS 5] Recovered Pfam-verified G2 ORFs: added={n_rec_added} across {len(rec_added_lids)} loci (skipped_dup={n_rec_skipped_dup}, skipped_flank={n_rec_skipped_flank})")

    # Compute l1_rc flag across all LINE-1 ORFs
    orfs_by_loc = collections.defaultdict(list)
    for o in cleaned_orfs:
        orfs_by_loc[o["lid"]].append(o)

    n_new_l1_rc = 0
    for lid, olist in orfs_by_loc.items():
        r = loc_by_id.get(lid)
        if not r or r.get("fam") != "LINE-1":
            continue
        o1 = next((o for o in olist if o["ft"] == "orf1p"), None)
        o2 = next((o for o in olist if o["ft"] == "orf2p"), None) or next((o for o in olist if o["ft"] == "pol"), None)
        is_rc = bool(o1 and o2 and (o1.get("n_full") or 0) > 0 and (o2.get("n_full") or 0) > 0)
        if is_rc:
            for o in olist:
                if o["ft"] in ("orf1p", "orf2p", "pol") and (o.get("n_full") or 0) > 0:
                    if not o.get("l1_rc"):
                        n_new_l1_rc += 1
                    o["l1_rc"] = 1

    # ------------------------------------------------------------------
    # PASS 6: Restore nh==0 te_loci from pax_v2 + sync nf/ft + rebuild line1_catalog & nonref_herv_473
    # ------------------------------------------------------------------
    n_nh0_restored = 0
    for r in surv_loci:
        lid = r["id"]
        if int(r.get("nh") or 0) == 0 and lid in pax["pres"]:
            u_chr = chrom_u_pi(r["c"])
            o_s, z_s = decode_pax_pres(pax["pres"][lid], u_chr)
            if o_s is not None and len(o_s) > 0 and (len(o_s) + len(z_s)) > 0:
                r["np"] = len(o_s)
                r["nh"] = len(o_s) + len(z_s)
                r["pf"] = round(r["np"] / r["nh"], 4)
                n_nh0_restored += 1
        # Sync nf and ft for all non-HML-2 loci
        if r.get("fam") != "HML-2" and "HML-2" not in lid and r.get("fam") != "HERV-K":
            olist = orfs_by_loc.get(lid, [])
            r["nf"] = len(olist)
            r["ft"] = ",".join(sorted({o["ft"] for o in olist})) if olist else "none"

    print(f"[PASS 6a] Restored nh==0 loci from pax_v2: {n_nh0_restored}")

    # Rebuild line1_catalog.json.gz cleanly
    l1_by_lid = {}
    for row in l1_cat:
        lid = row["lid"]
        if lid in purged_ids:
            continue
        if lid in merged_into:
            lid = merged_into[lid]
        if lid not in loc_by_id:
            continue
        # Remove entries whose ORFs were all purged as flanking contamination
        if not orfs_by_loc.get(lid):
            continue
        l1_by_lid[lid] = row

    n_l1_cat_added = 0
    n_l1_cat_updated = 0
    for r in surv_loci:
        if r.get("fam") != "LINE-1":
            continue
        lid = r["id"]
        olist = orfs_by_loc.get(lid, [])
        if not olist:
            continue
        o1 = next((o for o in olist if o["ft"] == "orf1p"), None)
        o2 = next((o for o in olist if o["ft"] == "orf2p"), None) or next((o for o in olist if o["ft"] == "pol"), None) or next((o for o in olist if o["ft"] == "orf2p_en"), None)
        if lid in l1_by_lid and lid not in rec_added_lids:
            continue
        o1h = int(o1["n_int"]) if o1 else 0
        o1aa = int(o1["mod_aa"]) if o1 else 0
        o2h = int(o2["n_int"]) if o2 else 0
        o2aa = int(o2["mod_aa"]) if o2 else 0
        o1_full = bool(o1 and (o1.get("n_full") or 0) > 0)
        o2_full = bool(o2 and (o2.get("n_full") or 0) > 0)
        if o1_full and o2_full:
            tier = "FULL_DUAL_INTACT_RC"
        elif o1h > 0 and o2h > 0:
            tier = "DUAL_INTACT_PARTIAL"
        else:
            tier = "SINGLE_ORF_INTACT"
        ref_o = o2 or o1
        entry = {
            "lid": lid,
            "c": r["c"],
            "s": r["s"],
            "e": r["e"],
            "st": r["st"],
            "sub": r.get("sub") or "LINE-1",
            "tier": tier,
            "o1h": o1h,
            "o1aa": o1aa,
            "o2h": o2h,
            "o2aa": o2aa,
            "af": round(ref_o.get("freq") or 0.0, 4),
            "afr": ref_o.get("afr", 0.0),
            "amr": ref_o.get("amr", 0.0),
            "eas": ref_o.get("eas", 0.0),
            "eur": ref_o.get("eur", 0.0),
            "sas": ref_o.get("sas", 0.0),
            "fst": ref_o.get("fst", 0.0),
            "r2": r.get("r2"),
        }
        if lid in l1_by_lid:
            n_l1_cat_updated += 1
        else:
            n_l1_cat_added += 1
        l1_by_lid[lid] = entry

    new_l1_cat = list(l1_by_lid.values())
    print(f"[PASS 6b] line1_catalog: {len(l1_cat)} -> {len(new_l1_cat)} (added={n_l1_cat_added}, updated={n_l1_cat_updated}, new_RC_orfs={n_new_l1_rc})")

    # Clean nonref_herv_473.json.gz member references
    new_nr = []
    nr_dropped = 0
    for row in nr_herv:
        raw_mems = [m.strip() for m in str(row.get("members") or "").split(";") if m.strip()]
        clean_mems = []
        for m in raw_mems:
            if m in purged_ids:
                continue
            m2 = merged_into.get(m, m)
            if m2 not in clean_mems:
                clean_mems.append(m2)
        if raw_mems and not clean_mems:
            nr_dropped += 1
            continue
        row = dict(row)
        row["members"] = ";".join(clean_mems)
        new_nr.append(row)
    print(f"[PASS 6c] nonref_herv_473: {len(nr_herv)} -> {len(new_nr)} (dropped={nr_dropped})")

    # Save all repaired outputs
    save_gz(DATA / "te_loci.json.gz", surv_loci)
    save_gz(DATA / "te_orfs_16013.json.gz", cleaned_orfs)
    save_gz(DATA / "line1_catalog.json.gz", new_l1_cat)
    save_gz(DATA / "nonref_herv_473.json.gz", new_nr)
    clean_pax_path = SYNC / "pax_all_te_haps_v2_clean.json.gz"
    save_gz(clean_pax_path, pax)

    # Save audit receipt
    receipt = {
        "purged_count": len(purged_ids),
        "purged_by_reason": dict(collections.Counter(purged_ids.values())),
        "purged_ids": sorted(purged_ids.keys()),
        "merged_twins_count": len(merged_into),
        "merged_twins": merged_into,
        "empty_site_np_repaired": n_np_repaired,
        "ins_bp_annotated": n_ins_bp_added,
        "g2_unverified_pres_withheld": sorted(g2_unverified_pres_lids),
        "orfs_before": len(te_orfs),
        "orfs_after": len(cleaned_orfs),
        "orfs_flank_removed": n_orf_flank_removed,
        "orfs_recovered_pfam": n_rec_added,
        "orfs_recovered_loci": len(rec_added_lids),
        "nh0_restored": n_nh0_restored,
        "l1_cat_before": len(l1_cat),
        "l1_cat_after": len(new_l1_cat),
        "te_loci_before": len(te_loci),
        "te_loci_after": len(surv_loci),
    }
    (SYNC / "discov_line1_repair_receipt.json").write_text(json.dumps(receipt, indent=2))
    print(f"DONE! te_loci: {len(te_loci)} -> {len(surv_loci)}, te_orfs: {len(te_orfs)} -> {len(cleaned_orfs)}, l1_cat: {len(l1_cat)} -> {len(new_l1_cat)}")


if __name__ == "__main__":
    main()
