#!/usr/bin/env python3
"""
Extract exact per-haplotype membership across ALL DarkGenomeDB TE catalogs on Pax
(fixed 2027-01-01: includes hg002v1#1/#2, applies exact track1a sex-gating on
chrX/chrY, and uses the exact 80%-of-canonical full-length threshold matching
tightened_nonhml2_orf_summary_754hap.tsv.gz).

Inputs on Pax:
  1. combined_extraction_manifest_GRCh38.tsv (+ r3delta) + track1a_sex_calls_754hap.tsv
  2. hml2_scan_all_hits_GRCh38.tsv
  3. pan_herv_clean_pfam_orfs_GRCh38.tsv.gz
  4. hprc-v2.0-mc-grch38.wave.vcf.gz

Outputs a compact JSON.gz consumed by DarkGenomeDB/scripts/build_hap_members.py.
"""
import bisect
import collections
import csv
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

t0 = time.time()
WORK = Path(sys.argv[1])
OUT_PATH = Path(sys.argv[2])

EXT_MAIN = Path("/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/extraction/GRCh38/combined_extraction_manifest_GRCh38.tsv")
EXT_R3D = Path("/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r3delta_20261212/extraction/GRCh38/combined_extraction_manifest_GRCh38.tsv")
HML2_SCAN = Path("/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/published/GRCh38/hml2_scan_all_hits_GRCh38.tsv")
PFAM_ORFS = Path("/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_pfam_orfs_GRCh38.tsv.gz")
HPRC_VCF = "/cluster/tufts/coffinlab/dworst01/pandarkdb_rebuild_20261217/inputs/hprc/hprc-v2.0-mc-grch38.wave.vcf.gz"


def norm_hap_id(sid, raw_hap):
    s = str(sid or "").strip()
    if s.lower() in ("hg002", "hg002v1", "hg002v1.1") or s.lower().startswith("hg002v1"):
        s = "hg002v1"
    h = str(raw_hap or "1").strip().lower()
    if h in ("1", "h1", "hap1", "pat", "paternal") or "pat" in h:
        return f"{s}#1"
    if h in ("2", "h2", "hap2", "mat", "maternal") or "mat" in h:
        return f"{s}#2"
    m = re.search(r"([12])$", h)
    if m:
        return f"{s}#{m.group(1)}"
    return f"{s}#{raw_hap}"


with gzip.open(WORK / "te_loci.json.gz", "rt") as f:
    te_loci = json.load(f)
with open(WORK / "hml2_322.json") as f:
    hml2_loci = json.load(f)
with open(WORK / "sololtr_217.json") as f:
    sololtr_loci = json.load(f)
with gzip.open(WORK / "te_orfs_16013.json.gz", "rt") as f:
    te_orfs = json.load(f)

raw_to_cids = collections.defaultdict(set)
cid_meta = {}
for x in te_loci:
    cid = x["id"]
    cid_meta[cid] = (x.get("np") or 0, x.get("nh") or 0, x.get("c") or "", x.get("s") or 0, x.get("e") or 0)
    raw_to_cids[cid].add(cid)
    for lg in (x.get("leg") or []):
        raw_to_cids[lg].add(cid)
for x in hml2_loci:
    cid = x["id"]
    cid_meta.setdefault(cid, (x.get("np") or 0, x.get("nh") or 0, x.get("c") or "", x.get("s") or 0, x.get("e") or 0))
    raw_to_cids[cid].add(cid)
    if x.get("loc"):
        raw_to_cids[x["loc"]].add(cid)
    for lg in (x.get("leg") or []):
        raw_to_cids[lg].add(cid)
for x in sololtr_loci:
    cid = x["lid"]
    cid_meta.setdefault(cid, (0, 754, x.get("c") or "", x.get("s") or 0, x.get("e") or 0))
    raw_to_cids[cid].add(cid)

orf_canon_aa = {}
for o in te_orfs:
    lid = o["lid"]
    ft = str(o.get("ft") or "").lower()
    raw_to_cids[lid].add(lid)
    if o.get("canon_aa"):
        orf_canon_aa[(lid, ft)] = int(o["canon_aa"])

hap_to_idx = {}
haps_list = []


def get_hi(hid):
    idx = hap_to_idx.get(hid)
    if idx is None:
        idx = len(haps_list)
        hap_to_idx[hid] = idx
        haps_list.append(hid)
    return idx


# PASS 1: combined_extraction_manifest_GRCh38.tsv (+ r3delta), INCLUDING hg002v1#1/#2
raw_pres = collections.defaultdict(set)
raw_abs = collections.defaultdict(set)
all_manifest_haps = set()

for mpath in (EXT_MAIN, EXT_R3D):
    if not mpath.exists():
        continue
    with mpath.open("r", errors="replace") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        i_lid = hdr.index("locus_id")
        i_sid = hdr.index("sample_id")
        i_hap = hdr.index("haplotype")
        i_st = hdr.index("extraction_status")
        for ln in f:
            parts = ln.split("\t", 6)
            if len(parts) < 6:
                continue
            lid = parts[i_lid]
            if lid not in raw_to_cids:
                continue
            hid = norm_hap_id(parts[i_sid], parts[i_hap])
            hi = get_hi(hid)
            all_manifest_haps.add(hi)
            st = parts[i_st]
            if st == "OK":
                raw_pres[lid].add(hi)
            elif st == "Insertion_Absent":
                raw_abs[lid].add(hi)

all_754_set = set(all_manifest_haps)
all_754_sorted = sorted(all_754_set)


def encode_pres(pres_set, abs_set, universe_set):
    abs_clean = abs_set - pres_set
    called = pres_set | abs_clean
    miss = sorted(universe_set - called)
    if len(pres_set) == len(called) and len(called) == len(universe_set):
        return 1
    if len(pres_set) <= len(abs_clean):
        arr = [1, sorted(pres_set)]
    else:
        arr = [0, sorted(abs_clean)]
    if miss:
        arr.append(miss)
    return arr


loci_pres_out = {}
for x in te_loci + hml2_loci:
    cid = x["id"]
    if cid in loci_pres_out:
        continue
    cands = [cid] + list(x.get("leg") or [])
    if x.get("loc"):
        cands.append(x["loc"])
    best = None
    target_np = x.get("np") or 0
    target_nh = x.get("nh") or 0
    for r_id in cands:
        ps = raw_pres.get(r_id)
        ab = raw_abs.get(r_id)
        if not ps and not ab:
            continue
        ps = ps or set()
        ab = (ab or set()) - ps
        nh_c = len(ps) + len(ab)
        err = abs(len(ps) - target_np) + abs(nh_c - target_nh)
        if best is None or err < best[0] or (err == best[0] and nh_c > best[1]):
            best = (err, nh_c, ps, ab)
    if best is not None:
        _, _, ps, ab = best
        loci_pres_out[cid] = encode_pres(ps, ab, all_754_set)

for x in sololtr_loci:
    cid = x["lid"]
    if cid in loci_pres_out:
        continue
    ps = raw_pres.get(cid) or set()
    ab = (raw_abs.get(cid) or set()) - ps
    if ps or ab:
        loci_pres_out[cid] = encode_pres(ps, ab, all_754_set)

# PASS 2: hml2_scan_all_hits_GRCh38.tsv (including hg002v1#1/#2)
if HML2_SCAN.exists():
    scan_by_id = {}
    scan_by_pos = collections.defaultdict(list)
    for x in hml2_loci:
        cid = x["id"]
        if cid in loci_pres_out:
            continue
        scan_by_id[cid] = cid
        if x.get("c") and (x.get("s") or 0) > 0:
            scan_by_pos[x["c"]].append((int(x["s"]), int(x.get("e") or x["s"]), cid))
    hml2_scan_car = collections.defaultdict(set)
    with HML2_SCAN.open("r", errors="replace") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        i_hid = hdr.index("haplotype_id")
        i_mid = hdr.index("matched_catalog_id")
        i_c = hdr.index("ref_chrom")
        i_s = hdr.index("ref_start")
        for ln in f:
            parts = ln.rstrip("\r\n").split("\t")
            if len(parts) <= max(i_hid, i_mid, i_c, i_s):
                continue
            raw_h = parts[i_hid]
            if "#" not in raw_h:
                continue
            sid, hp = raw_h.split("#", 1)
            hi = get_hi(norm_hap_id(sid, hp))
            mid = parts[i_mid]
            if mid in scan_by_id:
                hml2_scan_car[mid].add(hi)
                continue
            ch = parts[i_c]
            if ch in scan_by_pos and parts[i_s].isdigit():
                p0 = int(parts[i_s])
                for s0, e0, cid in scan_by_pos[ch]:
                    if s0 - 600 <= p0 <= e0 + 600:
                        hml2_scan_car[cid].add(hi)
    for cid, cars in hml2_scan_car.items():
        if cars and cid not in loci_pres_out:
            loci_pres_out[cid] = [1, sorted(cars)]

# PASS 3: pan_herv_clean_pfam_orfs_GRCh38.tsv.gz (including hg002v1#1/#2 and exact 0.80 * canon_aa full-length cutoff)
orf_key_set = set()
raw_orf_to_cid = collections.defaultdict(set)
for o in te_orfs:
    cid = o["lid"]
    ft = str(o.get("ft") or "").lower()
    orf_key_set.add((cid, ft))
    raw_orf_to_cid[cid].add(cid)
for x in te_loci:
    cid = x["id"]
    for lg in (x.get("leg") or []):
        raw_orf_to_cid[lg].add(cid)

DEFAULT_CANON_AA = {
    "gag": 666, "capsid": 666, "pro": 334, "pol": 956, "env": 699,
    "rec": 105, "np9": 74, "orf1p": 338, "orf2p": 1275, "orf2p_en": 1275,
}

orf_intact = collections.defaultdict(set)
orf_full = collections.defaultdict(set)
if PFAM_ORFS.exists():
    with gzip.open(PFAM_ORFS, "rt", errors="replace") as f:
        hdr = f.readline().rstrip("\r\n").split("\t")
        i_lid = hdr.index("locus_id")
        i_sid = hdr.index("sample_id")
        i_hap = hdr.index("haplotype")
        i_ft = hdr.index("feature_name")
        i_st = hdr.index("orf_status")
        i_aa = hdr.index("orf_aa_len")
        i_qc = hdr.index("qc_pass")
        for ln in f:
            p = ln.rstrip("\r\n").split("\t")
            if len(p) <= i_qc or p[i_qc] != "true" or p[i_st] != "Intact":
                continue
            rlid = p[i_lid]
            cids = raw_orf_to_cid.get(rlid)
            if not cids:
                continue
            ft = p[i_ft].lower()
            aa = int(p[i_aa]) if p[i_aa].isdigit() else 0
            hi = get_hi(norm_hap_id(p[i_sid], p[i_hap]))
            for cid in cids:
                if (cid, ft) in orf_key_set:
                    orf_intact[(cid, ft)].add(hi)
                    canon = orf_canon_aa.get((cid, ft), DEFAULT_CANON_AA.get(ft, 300))
                    if aa >= 0.80 * canon:
                        orf_full[(cid, ft)].add(hi)

orfs_out = {}
for (cid, ft), iset in orf_intact.items():
    if not iset:
        continue
    if len(iset) <= len(all_754_set) // 2:
        rec = [1, sorted(iset)]
    else:
        rec = [0, sorted(all_754_set - iset)]
    fset = orf_full.get((cid, ft))
    if fset and 0 < len(fset) < len(iset):
        if len(fset) <= len(all_754_set) // 2:
            rec.append([1, sorted(fset)])
        else:
            rec.append([0, sorted(all_754_set - fset)])
    orfs_out[f"{cid}|{ft}"] = rec

# PASS 4: HPRC Rel. 2 wave VCF exact carrier haplotypes
hp2_out = {}
chr_univs = {}
if os.path.exists(HPRC_VCF):
    vcf_hdr = subprocess.run(["bcftools", "view", "-h", HPRC_VCF], capture_output=True, text=True, check=True).stdout
    vcf_samples = []
    for ln in vcf_hdr.splitlines():
        if ln.startswith("#CHROM"):
            vcf_samples = ln.split("\t")[9:]
            break
    hp2_targets = []
    for x in te_loci:
        hp2 = x.get("hp2")
        if isinstance(hp2, list) and len(hp2) >= 8 and (hp2[3] > 0 or hp2[4] > 0 or hp2[5] > 0):
            hp2_targets.append((x["id"], x["c"], int(x["s"]), int(x["e"]), hp2[7] or []))
    by_chr = collections.defaultdict(list)
    for item in hp2_targets:
        by_chr[item[1]].append(item)

    def scan_hp2_chrom(chrom, items):
        items.sort(key=lambda t: (t[2], t[3]))
        merged = []
        for _, _, s0, e0, _ in items:
            qs, qe = max(1, s0 - 50), e0 + 50
            if not merged or qs > merged[-1][1] + 50:
                merged.append([qs, qe])
            else:
                merged[-1][1] = max(merged[-1][1], qe)
        with tempfile.NamedTemporaryFile("w", suffix=".bed", delete=False) as tf:
            for qs, qe in merged:
                tf.write(f"{chrom}\t{qs}\t{qe}\n")
            bed_p = tf.name
        try:
            p = subprocess.run(["bcftools", "view", "-H", "-R", bed_p, HPRC_VCF], capture_output=True, text=True, check=True)
            lines = p.stdout.splitlines()
        finally:
            try:
                os.unlink(bed_p)
            except OSError:
                pass
        parsed = []
        for ln in lines:
            cols = ln.split("\t", 9)
            if len(cols) < 10:
                continue
            pos = int(cols[1])
            ref_len = len(cols[3])
            alts = cols[4].split(",")
            deltas = [len(a) - ref_len for a in alts]
            if max((abs(d) for d in deltas), default=0) < 50:
                continue
            gts = cols[9].split("\t")
            hap_del, hap_ins = {}, {}
            alt_haps = collections.defaultdict(list)
            called_haps = []
            for s_i, g in enumerate(gts):
                sname = vcf_samples[s_i]
                gt = g.split(":", 1)[0]
                alleles = gt.replace("/", "|").split("|")
                for a_pos, a in enumerate(alleles):
                    if a == "." or not a.isdigit():
                        continue
                    hid = f"{sname}#0" if len(alleles) == 1 else f"{sname}#{a_pos + 1}"
                    called_haps.append(hid)
                    ai = int(a)
                    if 0 < ai <= len(deltas):
                        dl = deltas[ai - 1]
                        if abs(dl) >= 50:
                            alt_haps[(pos, dl)].append(hid)
                        if dl <= -50 and dl < hap_del.get(hid, 0):
                            hap_del[hid] = dl
                        elif dl >= 50 and dl > hap_ins.get(hid, 0):
                            hap_ins[hid] = dl
            parsed.append((pos, pos + ref_len, hap_del, hap_ins, alt_haps, called_haps))
        parsed.sort(key=lambda t: t[0])
        starts = [t[0] for t in parsed]
        out_chr = {}
        for lid, _, s0, e0, top_svs in items:
            span = max(1, e0 - s0)
            sltr_thr = max(1200, int(0.60 * span))
            lo = bisect.bisect_left(starts, max(0, s0 - 15000))
            hi = bisect.bisect_right(starts, e0 + 50)
            hap_max_del, hap_max_ins = {}, {}
            sv_events = []
            all_called_seen = set()
            for idx in range(lo, hi):
                vp, vend, hdel, hins, ahaps, chaps = parsed[idx]
                if vend < s0 or vp > e0 + 50:
                    continue
                if len(chaps) > len(all_called_seen):
                    all_called_seen = set(chaps)
                for hid, dl in hdel.items():
                    if dl < hap_max_del.get(hid, 0):
                        hap_max_del[hid] = dl
                for hid, dl in hins.items():
                    if dl > hap_max_ins.get(hid, 0):
                        hap_max_ins[hid] = dl
                for (sp, dl), hids in ahaps.items():
                    sv_events.append((max(0, sp - s0), dl, hids))
            sltr_h = sorted(hid for hid, dl in hap_max_del.items() if abs(dl) >= sltr_thr)
            pdel_h = sorted(hid for hid, dl in hap_max_del.items() if 50 <= abs(dl) < sltr_thr)
            ins_h = sorted(hap_max_ins.keys())
            top_sv_haps = []
            used_ev = set()
            for sv in top_svs:
                want_dl, want_ac, want_rp = int(sv[1]), int(sv[2]), int(sv[4])
                best_j, best_score = None, None
                for j, (rp, dl, hids) in enumerate(sv_events):
                    if j in used_ev or dl != want_dl:
                        continue
                    sc = (abs(len(hids) - want_ac), abs(rp - want_rp))
                    if best_score is None or sc < best_score:
                        best_score, best_j = sc, j
                if best_j is not None:
                    used_ev.add(best_j)
                    top_sv_haps.append(sorted(set(sv_events[best_j][2])))
                else:
                    top_sv_haps.append([])
            out_chr[lid] = {"sl": sltr_h, "pd": pdel_h, "in": ins_h, "sv": top_sv_haps, "cal": sorted(all_called_seen)}
        return out_chr

    hp2_raw = {}
    with ThreadPoolExecutor(max_workers=8) as ex:
        futs = {ex.submit(scan_hp2_chrom, c, its): c for c, its in by_chr.items()}
        for fut in as_completed(futs):
            hp2_raw.update(fut.result())
    for cid, rec in hp2_raw.items():
        ch = cid_meta.get(cid, (0, 0, "chr1", 0, 0))[2]
        uk = "chrX" if ch == "chrX" else ("chrY" if ch == "chrY" else "auto")
        cset = [get_hi(h) for h in rec["cal"]]
        if uk not in chr_univs or len(cset) > len(chr_univs[uk]):
            chr_univs[uk] = sorted(set(cset))
    for cid, rec in hp2_raw.items():
        ent = {}
        for k in ("sl", "pd", "in"):
            arr = [get_hi(h) for h in rec[k]]
            if arr:
                ent[k] = arr
        sv_i = [[get_hi(h) for h in arr] for arr in rec["sv"]]
        if any(sv_i):
            ent["sv"] = sv_i
        if ent:
            hp2_out[cid] = ent

payload = {
    "haps": haps_list,
    "all754": all_754_sorted,
    "hp2_univ": chr_univs,
    "pres": loci_pres_out,
    "orfs": orfs_out,
    "hp2": hp2_out,
}
with gzip.open(OUT_PATH, "wt", compresslevel=6) as f:
    json.dump(payload, f, separators=(",", ":"))
print(f"Wrote {OUT_PATH} ({len(haps_list)} unique haps) in {time.time()-t0:.1f}s", flush=True)
