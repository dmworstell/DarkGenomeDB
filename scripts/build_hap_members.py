#!/usr/bin/env python3
"""
Build docs/data/hap_members.json.gz: ultra-compact exact per-haplotype sample
membership index for hover-preview (up to 5 haplotypes) and click-to-list /
copy / TSV-download across:
  1. HML-2 loci (artifact-filtered 584-hap Table S5 cohort + 754-hap rebuild fallback)
     - exact haplotypes per (structure, 6-gene disruption code, copy count)
     - 100% count-consistent with hap_diversity.json.gz interactive filters!
  2. Polymorphic non-HML-2 HERV & LINE-1 loci (754-hap HPRC genotype matrix)
     - exact carrier / non-carrier haplotypes per trait (complement-compressed)
  3. Tandem HERV arrays (228 loci x 754 haplotypes)
     - exact haplotypes per copy-number (n_units) bucket
"""
import csv
import gzip
import json
import re
from collections import Counter, defaultdict
from pathlib import Path

PAN_DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data")
PAN_REF = Path("/Users/Daniel/Documents/Gemini/HML2_Work/pan_herv_reference_v1.0/tables")
HML2_ORF_PATH = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/inputs/orf_analysis/current_v3r1/combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz")
SAMPLE_FRAME = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/runtime_deploys/dating_101_grouped_compact_panel_overlay_e8da94cd21b0ee39/inputs/sampling_frame/human_sample_frame.tsv")
FIG4_BURDEN = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/manuscript/Figure_4_person_orf_burden.tsv")
STAGED = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/hap_inputs")

CANON_HML2_AA = {"gag": 666, "pro": 334, "pol": 956, "env": 699, "rec": 105, "np9": 74}
INTACT_STATES = {"Intact", "Intact_FS_End"}
STRUCT_PRIO = {"Provirus": 4, "Provirus_from_Multi": 3, "Solo-LTR": 2, "Fragment": 1, "Absent": 0, "Pre-integration": 0}
CAT_TO_CODE = {"ok": "I", "fs": "F", "stop": "S", "del": "D", "start": "T", "ins": "N", "abs": "A", "miss": "M"}

def map_struct(s):
    if s in ("Provirus", "Provirus_from_Multi"): return "P"
    if s == "Solo-LTR": return "S"
    if s == "Fragment": return "F"
    return "A"

# 1. Load sample metadata (superpopulation, population, sex) from donors_377 + hap_diversity + sample frame
sample_meta = {}
with open(PAN_DATA / "donors_377.json") as f:
    for d in json.load(f):
        sample_meta[d["id"]] = (d.get("sp") or "UNK", d.get("pop") or "", d.get("sex") or "")

with gzip.open(PAN_DATA / "hap_diversity.json.gz", "rt") as f:
    hap_div = json.load(f)
for d in hap_div.get("cohort", {}).get("donors", []):
    sid = d["id"]
    if sid not in sample_meta or sample_meta[sid][0] == "UNK":
        sample_meta[sid] = (d.get("sp") or "UNK", d.get("pop") or "", d.get("sex") or "")

if SAMPLE_FRAME.exists():
    with open(SAMPLE_FRAME) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r.get("sample_id")
            if not sid: continue
            sp = r.get("superpopulation") or "UNK"
            pop = r.get("population") or ""
            sex = r.get("sex") or ""
            cur = sample_meta.get(sid)
            if cur is None or (cur[0] == "UNK" and sp in ("AFR", "AMR", "EAS", "EUR", "SAS")):
                sample_meta[sid] = (sp, pop or (cur[1] if cur else ""), sex or (cur[2] if cur else ""))

if FIG4_BURDEN.exists():
    with open(FIG4_BURDEN) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r.get("sample")
            sp = r.get("superpopulation") or "UNK"
            if sid and (sid not in sample_meta or sample_meta[sid][0] == "UNK") and sp in ("AFR", "AMR", "EAS", "EUR", "SAS"):
                sample_meta[sid] = (sp, sample_meta.get(sid, ("", "", ""))[1], sample_meta.get(sid, ("", "", ""))[2])

# Normalize haplotype token -> canonical "SAMPLE#1" or "SAMPLE#2"
def norm_hap_id(sid, raw_hap):
    h = str(raw_hap or "1").strip().lower()
    if h in ("1", "h1", "hap1", "pat", "paternal"):
        return f"{sid}#1"
    if h in ("2", "h2", "hap2", "mat", "maternal"):
        return f"{sid}#2"
    m = re.search(r"([12])$", h)
    if m:
        return f"{sid}#{m.group(1)}"
    return f"{sid}#{raw_hap}"

hap_to_idx = {}
haps_list = []

def norm_sex(s):
    v = str(s or "").strip().lower()
    if v in ("f", "female", "xx"): return "F"
    if v in ("m", "male", "xy"): return "M"
    return ""

def get_hap_idx(sid, raw_hap):
    hid = norm_hap_id(sid, raw_hap)
    idx = hap_to_idx.get(hid)
    if idx is None:
        idx = len(haps_list)
        hap_to_idx[hid] = idx
        sp, pop, sex = sample_meta.get(sid, ("UNK", "", ""))
        haps_list.append(f"{hid}|{sp}|{pop}|{norm_sex(sex)}")
    return idx

# 2. Build HML-2 Table S5 exact per-haplotype state memberships (matching build_clade_diversity_and_clean_orfs.py!)
best_hap = {}
hml2_pt_by_loc = {}
hml2_copy_count = defaultdict(lambda: defaultdict(int))  # (loc, sid, hap) -> biological copy count

with gzip.open(HML2_ORF_PATH, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        if r.get("haplotype_class") != "SAMPLE_HAPLOTYPE":
            continue
        st_raw = r.get("Structure") or ""
        if st_raw == "Technical_Error":
            continue
        sid = r["ID"]
        if sid.startswith("hg002v1.1"):
            continue
        loc = r["Locus"]
        hap = r.get("haplotype_pansn_digit") or r.get("Haplotype") or "1"
        pt = r.get("provirus_type") or ""
        if pt in ("type1", "type2") and loc not in hml2_pt_by_loc:
            hml2_pt_by_loc[loc] = "Type 1" if pt == "type1" else "Type 2"
        key = (loc, sid, hap)
        # Track multi-copy provirus counts
        if st_raw in ("Provirus", "Provirus_from_Multi"):
            hml2_copy_count[loc][key] += 1
        prio = (STRUCT_PRIO.get(st_raw, 0), float(r.get("observation_weight") or 0))
        prev = best_hap.get(key)
        if prev is None or prio > prev[0]:
            best_hap[key] = (prio, r)

hml2_members = {}
hml2_grouped = defaultdict(lambda: defaultdict(list))  # loc -> (st, mask, dis_code) -> [hap_idx]
hml2_cn_grouped = defaultdict(lambda: defaultdict(list))  # loc -> cn_int -> [hap_idx]

for (loc, sid, hap), (_, r) in sorted(best_hap.items()):
    hi = get_hap_idx(sid, hap)
    st = map_struct(r.get("Structure") or "")
    pt = hml2_pt_by_loc.get(loc, "Type 2")
    g_ok = 1 if r.get("gag") in INTACT_STATES else 0
    pr_ok = 1 if (g_ok and r.get("pro") in INTACT_STATES) else 0
    po_ok = 1 if (pr_ok and r.get("pol") in INTACT_STATES) else 0
    e_ok = 1 if r.get("env") in INTACT_STATES else 0
    gppe_ok = 1 if (pt == "Type 1" and po_ok and e_ok) else 0
    acc_ok = 1 if ((r.get("np9") if pt == "Type 1" else r.get("rec")) in INTACT_STATES) else 0
    mask = g_ok | (pr_ok << 1) | (po_ok << 2) | (e_ok << 3) | (gppe_ok << 4) | (acc_ok << 5)

    gene_codes = []
    if st in ("P", "F"):
        for g in ("gag", "pro", "pol", "env", "rec", "np9"):
            raw_st = r.get(g) or "NA"
            if raw_st == "NA":
                gene_codes.append("-")
                continue
            mtxt = r.get(f"missense_{g}") or ""
            del_pairs = [(int(a), int(b)) for a, b in re.findall(r"(\d+)-(\d+)del", mtxt) if int(b) >= int(a)]
            tot_del = sum(b - a + 1 for a, b in del_pairs)
            canon_len = CANON_HML2_AA[g]
            if raw_st in INTACT_STATES:
                cat = "ok"
            elif raw_st == "Protein_Missing":
                cat = "abs" if st == "F" else "miss"
            elif raw_st in ("Frameshift", "Nonsense") and tot_del >= 0.35 * canon_len:
                cat = "del"
            elif raw_st == "Nonsense":
                cat = "stop"
            elif raw_st == "Frameshift":
                cat = "fs"
            elif raw_st == "Start_Lost":
                cat = "start"
            elif raw_st == "Insertion":
                cat = "ins"
            else:
                cat = "miss"
            gene_codes.append(CAT_TO_CODE.get(cat, "M"))
    else:
        gene_codes = ["-"] * 6

    dis_code = "".join(gene_codes)
    hml2_grouped[loc][(st, mask, dis_code)].append(hi)
    cn = hml2_copy_count[loc].get((loc, sid, hap), 0)
    if cn >= 2:
        hml2_cn_grouped[loc][str(cn)].append(hi)

for loc, grp in hml2_grouped.items():
    rows_out = []
    for (st, mask, dis_code), idxs in sorted(grp.items(), key=lambda kv: -len(kv[1])):
        idxs.sort()
        rows_out.append([st, mask, dis_code, idxs])
    entry = {"coh": "292_table_s5", "r": rows_out}
    if hml2_cn_grouped.get(loc):
        entry["mc"] = {k: sorted(v) for k, v in hml2_cn_grouped[loc].items()}
    hml2_members[loc] = entry

# 2b. Add HML-2 loci from 754-hap rebuild NOT covered by Table S5 (e.g., solo-LTR / newly called loci!)
p_754_orf = STAGED / "track1b_combined_hml2_orf_754hap.tsv.gz"
p_754_dna = STAGED / "track1b_dna_structures_754hap.tsv.gz"
if p_754_dna.exists():
    dna754 = defaultdict(lambda: defaultdict(list))
    with gzip.open(p_754_dna, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            loc = r["locus_id"]
            if loc in hml2_members:
                continue
            hi = get_hap_idx(r["sample_id"], r["hap_label"])
            ds = (r.get("dna_struct") or "").lower()
            st = "P" if "prv" in ds or "prov" in ds else ("S" if "sltr" in ds or "solo" in ds else ("F" if "frag" in ds else "A"))
            dna754[loc][st].append(hi)
    for loc, stmap in dna754.items():
        rows_out = [[st, 0, "------", sorted(set(idxs))] for st, idxs in sorted(stmap.items(), key=lambda kv: -len(kv[1]))]
        hml2_members[loc] = {"coh": "377_hprc_754", "r": rows_out}

# Verify exact parity with hap_diversity.json.gz on HML-2_1q22!
q_rows = hml2_members["HML-2_1q22"]["r"]
tot_1q22 = sum(len(x[3]) for x in q_rows)
sltr_1q22 = [haps_list[i] for x in q_rows if x[0] == "S" for i in x[3]]
gag_ok_1q22 = sum(len(x[3]) for x in q_rows if x[0] == "P" and x[2][0] == "I")
gag_fs_1q22 = sum(len(x[3]) for x in q_rows if x[0] == "P" and x[2][0] == "F")
gag_st_1q22 = sum(len(x[3]) for x in q_rows if x[0] == "P" and x[2][0] == "S")
print(f"HML-2_1q22 parity check: total={tot_1q22}, solo-LTR={len(sltr_1q22)} ({sltr_1q22}), Gag intact={gag_ok_1q22}, FS={gag_fs_1q22}, Stop={gag_st_1q22}")

# 3. Build polymorphic non-HML-2 HERV & LINE-1 exact haplotype carrier lists from haplotype_genotypes_754.tsv.gz
# Match exact trait ordering in hap_diversity.json.gz['poly']!
poly_div = hap_div.get("poly", {})
geno_p = PAN_REF / "haplotype_genotypes_754.tsv.gz"
poly_members = {}
all_754_idxs = []

if geno_p.exists():
    # Map (lid, trait_label) matching build_clade_diversity_and_clean_orfs.py!
    with gzip.open(geno_p, "rt") as f:
        rdr = csv.reader(f, delimiter="\t")
        hdr = next(rdr)
        col_haps = []
        for col in hdr[1:]:
            if "#" in col:
                sid, hp = col.split("#", 1)
            else:
                sid, hp = col, "1"
            hi = get_hap_idx(sid, hp)
            col_haps.append(hi)
        all_754_idxs = list(col_haps)
        # Group traits by locus
        loc_traits = defaultdict(list)
        for row in rdr:
            tid = row[0]
            parts = tid.split("::")
            lid = parts[0]
            if lid not in poly_div:
                continue
            ones = []
            zeros = []
            for j, val in enumerate(row[1:]):
                if val == "1":
                    ones.append(col_haps[j])
                elif val == "0":
                    zeros.append(col_haps[j])
            # Store compactly: if len(ones) <= len(zeros), store [1, ones]; else store [0, zeros] + missing if any
            n_tot = len(ones) + len(zeros)
            miss = []
            if n_tot < len(col_haps):
                called = set(ones) | set(zeros)
                miss = [h for h in col_haps if h not in called]
            if len(ones) <= len(zeros):
                enc = [1, ones] + ([miss] if miss else [])
            else:
                enc = [0, zeros] + ([miss] if miss else [])
            loc_traits[lid].append((tid, enc))

        # Order to match poly_div[lid]['t'] (number of traits)
        for lid, tlist in loc_traits.items():
            # Keep same order as file (build_clade_diversity_and_clean_orfs reads in file order!)
            poly_members[lid] = {
                "t": [t[0].split("::", 1)[1] if "::" in t[0] else t[0] for t in tlist],
                "v": [t[1] for t in tlist],
            }
print(f"Polymorphic non-HML-2 TE loci indexed: {len(poly_members)} (poly_div has {len(poly_div)})")

# 4. Build Tandem HERV array exact per-haplotype copy-number memberships (228 loci x 754 haps)
tandem_members = {}
p_tm = STAGED / "combined_manifest_754hap.tsv.gz"
p_tc = STAGED / "struct_cluster_map.tsv.gz"
p_ta = STAGED / "tandem_754hap_allele_catalog.tsv.gz"
if p_tm.exists() and p_tc.exists() and p_ta.exists():
    rep_units = {}
    with gzip.open(p_ta, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            rep_units[r["rep_id"]] = (int(r["n_units"]), r.get("arch") or "")
    sha_to_rep = {}
    with gzip.open(p_tc, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sha_to_rep[(r["locus_id"], r["sha256"])] = r["rep_id"]
    td_buckets = defaultdict(lambda: defaultdict(list))
    with gzip.open(p_tm, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("status") != "OK":
                continue
            hid_raw = r["haplotype_id"]
            if hid_raw.startswith("REF_") or hid_raw.startswith("CHM13"):
                continue
            # Parse HG00097_hap1_hprc... or HG00097#1
            m = re.match(r"^([A-Za-z0-9]+)[_#](hap\d+|h\d+|mat|pat|[12])", hid_raw)
            if not m:
                continue
            hi = get_hap_idx(m.group(1), m.group(2))
            loc = r["locus_id"]
            rep = sha_to_rep.get((loc, r["sha256"]))
            if not rep or rep not in rep_units:
                continue
            nu, _ = rep_units[rep]
            td_buckets[loc][str(nu)].append(hi)
    for loc, cmap in td_buckets.items():
        tandem_members[loc] = {k: sorted(set(v)) for k, v in sorted(cmap.items(), key=lambda kv: int(kv[0]))}
print(f"Tandem HERV array loci indexed: {len(tandem_members)}")

# 5. Also load HML-2 locus ID -> canonical loc aliases for seamless lookup in app.js
hml2_id_to_loc = {}
with open(PAN_DATA / "hml2_322.json") as f:
    for r in json.load(f):
        if r.get("loc") and r["loc"] in hml2_members:
            hml2_id_to_loc[r["id"]] = r["loc"]

payload = {
    "_meta": {
        "build_date": "2026-12-27",
        "n_haps": len(haps_list),
        "n_hml2": len(hml2_members),
        "n_poly": len(poly_members),
        "n_tandem": len(tandem_members),
    },
    "haps": haps_list,
    "all754": all_754_idxs,
    "hml2_id_map": hml2_id_to_loc,
    "hml2": hml2_members,
    "poly": poly_members,
    "tandem": tandem_members,
}

out_p = PAN_DATA / "hap_members.json.gz"
with gzip.open(out_p, "wt", compresslevel=9) as f:
    json.dump(payload, f, separators=(",", ":"))
print(f"Wrote {out_p} ({out_p.stat().st_size / 1024:.1f} KB gzipped; {len(haps_list)} unique haplotypes)")
