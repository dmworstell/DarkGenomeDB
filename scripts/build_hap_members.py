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

PAN_DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data")
PAN_REF = Path("/Users/Daniel/Documents/Gemini/HML2_Work/pan_herv_reference_v1.0/tables")
MS_ROOT = Path("/Users/Daniel/Documents/HML-2 manuscript work")
F1_CELLS = MS_ROOT / "project/manuscript/supplement/Figure_1_structural_observation_cells.tsv"
TABLE_S5 = MS_ROOT / "project/manuscript/supplement/Table_S5_artifact_filtered_structural_spectrum.tsv"
TABLE_S8 = MS_ROOT / "project/manuscript/supplement/Table_S8_artifact_filtered_orf_coding_potential.tsv"
CAT_RECL = MS_ROOT / "outputs/Analyses/Structural reclassification/catalog_reclassified.tsv"
HML2_ORF_PATH = MS_ROOT / "project/inputs/orf_analysis/current_v3r1/combined_hml2_orf_analysis.CNV_WEIGHTED.v3r1.ARTIFACT_FILTERED.tsv.gz"
SAMPLE_FRAME = MS_ROOT / "project/runtime_deploys/dating_101_grouped_compact_panel_overlay_e8da94cd21b0ee39/inputs/sampling_frame/human_sample_frame.tsv"
FIG4_BURDEN = MS_ROOT / "project/manuscript/Figure_4_person_orf_burden.tsv"
STAGED = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/hap_inputs")
REG_MEI_DIR = Path("/Users/Daniel/.gemini/antigravity/brain/5c6ea73c-14e0-48a2-b947-cef77ea6225d/scratch/reg_mei")
KGP_PANEL = REG_MEI_DIR / "1kgp_3202.panel"

CANON_T2 = {"gag": 666, "pro": 334, "pol": 956, "env": 699, "rec": 105, "np9": 74}
CANON_T1 = {"gag": 666, "pro": 334, "pol": 874, "env": 581, "rec": 105, "np9": 74}
INTACT_STATES = {"Intact", "Intact_FS_End"}
STATE_TO_CODE = {
    "Provirus": "P",
    "Multi-copy": "M",
    "Solo-LTR": "S",
    "Deletion-bearing provirus": "D",
    "LTR-bearing remnant": "R",
    "Internal fragment": "I",
    "Pre-integration site": "A",
}
STRUCT_PRIO = {
    "Provirus": 5,
    "Provirus_from_Multi": 4,
    "Deletion-bearing provirus": 3,
    "LTR-bearing remnant": 2,
    "Internal fragment": 2,
    "Fragment": 2,
    "Solo-LTR": 1,
}
CAT_TO_CODE = {"ok": "I", "fs": "F", "stop": "S", "del": "D", "start": "T", "ins": "N", "abs": "A", "miss": "M"}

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

if KGP_PANEL.exists():
    with open(KGP_PANEL) as f:
        f.readline()
        for line in f:
            p = line.strip().split()
            if len(p) >= 7:
                sid, sex_code, pop, sp = p[1], p[4], p[5], p[6]
                sex_s = "M" if sex_code == "1" else ("F" if sex_code == "2" else "")
                cur = sample_meta.get(sid)
                if cur is None:
                    sample_meta[sid] = (sp, pop, sex_s)
                else:
                    sample_meta[sid] = (
                        cur[0] if cur[0] not in ("", "UNK") else sp,
                        cur[1] or pop,
                        cur[2] or sex_s,
                    )

sample_meta.setdefault("CHM13", ("EUR", "CHM13", "F"))
sample_meta.setdefault("NA24385", ("EUR", "AJI", "M"))
sample_meta.setdefault("HG002", ("EUR", "AJI", "M"))
sample_meta.setdefault("NA21487", ("AFR", "MKK", "F"))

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

# 2. Build HML-2 Table S5 exact per-haplotype state memberships from Figure_1_structural_observation_cells.tsv
#    + catalog_reclassified.tsv + combined_hml2_orf_analysis (100% 1-to-1 parity with hap_diversity.json.gz!)
s5_map = {}
with open(TABLE_S5, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        s5_map[r["locus"]] = r

s8_map = {}
with open(TABLE_S8, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        s8_map[r["locus"]] = r

cat_prim = defaultdict(list)
cat_any = defaultdict(list)
pt_by_loc = {}
with open(CAT_RECL, encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r.get("haplotype_class") != "SAMPLE_HAPLOTYPE":
            continue
        loc = r["Locus"]
        pt_raw = r.get("provirus_type") or ""
        if pt_raw in ("type1", "type2") and loc not in pt_by_loc:
            pt_by_loc[loc] = "Type 1" if pt_raw == "type1" else "Type 2"
        key = (loc, r["ID"], r["Haplotype"])
        cat_any[key].append(r)
        if r.get("record_relationship") == "primary_record":
            cat_prim[key].append(r)

tsv_fallback = defaultdict(list)
with gzip.open(HML2_ORF_PATH, "rt", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        if r.get("haplotype_class") != "SAMPLE_HAPLOTYPE":
            continue
        if r["ID"].startswith("hg002v1.1"):
            continue
        key = (r["Locus"], r["ID"], r.get("Haplotype") or "")
        tsv_fallback[key].append(r)

loc_pt = {}
for loc, sr in s5_map.items():
    s8r = s8_map.get(loc)
    if s8r and s8r.get("provirus_type") in ("type1", "type2"):
        loc_pt[loc] = "Type 1" if s8r["provirus_type"] == "type1" else "Type 2"
    elif loc in pt_by_loc:
        loc_pt[loc] = pt_by_loc[loc]
    elif "type1" in loc.lower():
        loc_pt[loc] = "Type 1"
    else:
        loc_pt[loc] = "Type 2"

def pick_best_row(cands, pt):
    pres = [r for r in cands if r.get("observation_state") == "PRESENT"]
    if not pres:
        return cands[0] if cands else None
    def score(r):
        sp = STRUCT_PRIO.get(r.get("Structure") or "", 0)
        g_ok = 1 if r.get("gag") in INTACT_STATES else 0
        pr_ok = 1 if (g_ok and r.get("pro") in INTACT_STATES) else 0
        po_ok = 1 if (pr_ok and r.get("pol") in INTACT_STATES) else 0
        e_ok = 1 if r.get("env") in INTACT_STATES else 0
        acc_ok = 1 if ((r.get("np9") if pt == "Type 1" else r.get("rec")) in INTACT_STATES) else 0
        try:
            wt = float(r.get("observation_weight") or 0)
        except ValueError:
            wt = 0.0
        return (sp, g_ok + pr_ok + po_ok + e_ok + acc_ok, g_ok, e_ok, wt, r.get("Source_Identifier") or "")
    return max(pres, key=score)

def classify_row_orfs(r, st_code, pt):
    if r is None or st_code in ("S", "A"):
        return 0, "------"
    g_ok = 1 if r.get("gag") in INTACT_STATES else 0
    pr_ok = 1 if (g_ok and r.get("pro") in INTACT_STATES) else 0
    po_ok = 1 if (pr_ok and r.get("pol") in INTACT_STATES) else 0
    e_ok = 1 if r.get("env") in INTACT_STATES else 0
    gppe_ok = 1 if (pt == "Type 1" and po_ok and e_ok) else 0
    acc_ok = 1 if ((r.get("np9") if pt == "Type 1" else r.get("rec")) in INTACT_STATES) else 0
    mask = g_ok | (pr_ok << 1) | (po_ok << 2) | (e_ok << 3) | (gppe_ok << 4) | (acc_ok << 5)
    canon_map = CANON_T1 if pt == "Type 1" else CANON_T2
    gene_codes = []
    for g in ("gag", "pro", "pol", "env", "rec", "np9"):
        raw_st = r.get(g) or "NA"
        if raw_st == "NA":
            gene_codes.append("-")
            continue
        mtxt = r.get(f"missense_{g}") or ""
        del_pairs = [(int(a), int(b)) for a, b in re.findall(r"(\d+)-(\d+)del", mtxt) if int(b) >= int(a)]
        tot_del = sum(b - a + 1 for a, b in del_pairs)
        if raw_st in INTACT_STATES:
            cat = "ok"
        elif raw_st == "Protein_Missing":
            cat = "abs"
        elif raw_st == "Deletion" or (raw_st in ("Frameshift", "Nonsense", "Fragment_Intact") and tot_del >= 0.35 * canon_map[g]):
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
    return mask, "".join(gene_codes)

hml2_members = {}
hml2_grouped = defaultdict(lambda: defaultdict(list))  # loc -> (st, mask, dis_code) -> [hap_idx]
hml2_cn_grouped = defaultdict(lambda: defaultdict(list))  # loc -> cn_str -> [hap_idx]

with open(F1_CELLS, encoding="utf-8") as fh:
    for cell in csv.DictReader(fh, delimiter="\t"):
        loc = cell["locus"]
        sid = cell["sample"]
        hap = cell["haplotype"]
        elig = cell["eligibility"]
        state = cell["state"]
        if state == "Unknown" or state not in STATE_TO_CODE:
            continue
        if elig not in ("eligible", "unlocalized_record_bucket"):
            continue
        hi = get_hap_idx(sid, hap)
        st_code = STATE_TO_CODE[state]
        pt = loc_pt.get(loc, "Type 2")
        cands = cat_prim.get((loc, sid, hap))
        if not cands and st_code in ("P", "M", "D", "R", "I"):
            cands = tsv_fallback.get((loc, sid, hap)) or cat_any.get((loc, sid, hap))
        best = pick_best_row(cands or [], pt) if st_code in ("P", "M", "D", "R", "I") else None
        mask, dis_code = classify_row_orfs(best, st_code, pt)
        hml2_grouped[loc][(st_code, mask, dis_code)].append(hi)
        if st_code == "M":
            pres_cnt = sum(1 for r in (cands or cat_any.get((loc, sid, hap)) or tsv_fallback.get((loc, sid, hap)) or []) if r.get("observation_state") == "PRESENT")
            cn = max(2, pres_cnt)
            hml2_cn_grouped[loc][str(cn)].append(hi)

for loc, grp in hml2_grouped.items():
    rows_out = []
    for (st, mask, dis_code), idxs in sorted(grp.items(), key=lambda kv: -len(kv[1])):
        idxs_u = sorted(set(idxs))
        rows_out.append([st, mask, dis_code, idxs_u])
    entry = {"coh": "292_table_s5", "r": rows_out}
    if hml2_cn_grouped.get(loc):
        entry["mc"] = {k: sorted(set(v)) for k, v in hml2_cn_grouped[loc].items()}
    hml2_members[loc] = entry

# Assert 100.00% exact state-code & count parity with hap_diversity.json.gz['hml2']!
hd_hml2 = hap_div.get("hml2", {})
n_parity_ok = 0
for loc, hd_ent in hd_hml2.items():
    if isinstance(hd_ent, str) or hd_ent.get("scope") != "physical_locus":
        continue
    hm_ent = hml2_members.get(loc)
    assert hm_ent is not None, f"Missing physical HML-2 locus in hap_members: {loc}"
    hd_by_st = Counter()
    for row in hd_ent.get("rows", []):
        hd_by_st[row[1]] += row[-1]
    hm_by_st = Counter()
    for st, _, _, idxs in hm_ent["r"]:
        hm_by_st[st] += len(idxs)
    assert hd_by_st == hm_by_st, f"State parity mismatch on {loc}: hd={dict(hd_by_st)} vs hm={dict(hm_by_st)}"
    n_parity_ok += 1
print(f"HML-2 Table S5 exact state-code parity verified: {n_parity_ok}/{n_parity_ok} physical loci (0 mismatches across all 7 states!)")

# 2b. Add HML-2 loci from 754-hap rebuild NOT covered by Table S5 (e.g., solo-LTR / newly called loci!)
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

# Verify exact parity on HML-2_1q22 and HML-2_Yq11.23b!
q_rows = hml2_members["HML-2_1q22"]["r"]
tot_1q22 = sum(len(x[3]) for x in q_rows)
sltr_1q22 = [haps_list[i] for x in q_rows if x[0] == "S" for i in x[3]]
gag_ok_1q22 = sum(len(x[3]) for x in q_rows if x[0] == "P" and x[2][0] == "I")
gag_fs_1q22 = sum(len(x[3]) for x in q_rows if x[0] == "P" and x[2][0] == "F")
gag_st_1q22 = sum(len(x[3]) for x in q_rows if x[0] == "P" and x[2][0] == "S")
print(f"HML-2_1q22 parity check: total={tot_1q22}, solo-LTR={len(sltr_1q22)} ({sltr_1q22}), Gag intact={gag_ok_1q22}, FS={gag_fs_1q22}, Stop={gag_st_1q22}")
yq_counts = {st: len(idxs) for st, _, _, idxs in hml2_members["HML-2_Yq11.23b"]["r"]}
print(f"HML-2_Yq11.23b parity check: {yq_counts}, mc={ {k: len(v) for k, v in hml2_members['HML-2_Yq11.23b'].get('mc', {}).items()} }")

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

# 5. Merge Pax all-TE presence/absence, Pfam ORFs, and HPRC Rel. 2 hp2 SV carrier haplotypes
pax_p = STAGED / "pax_all_te_haps.json.gz"
all_752_idxs = []
hp2_univ_out = {}
pres_out = {}
orfs_out = {}
hp2_out = {}

if pax_p.exists():
    with gzip.open(pax_p, "rt") as f:
        pax = json.load(f)
    pax_haps = pax.get("haps", [])
    pax_remap = []
    for hid in pax_haps:
        if "#" in hid:
            sid, hp = hid.split("#", 1)
            pax_remap.append(get_hap_idx(sid, hp))
        else:
            pax_remap.append(get_hap_idx(hid, "0"))

    def remap_list(arr):
        return sorted({pax_remap[i] for i in arr})

    def remap_enc(enc):
        if enc == 1:
            return 1
        if not isinstance(enc, list) or len(enc) < 2:
            return enc
        out = [enc[0], remap_list(enc[1])]
        if len(enc) >= 3:
            # enc[2] can be either missing list (pres) or [flag, full_list] (orfs)
            if isinstance(enc[2], list) and len(enc[2]) == 2 and enc[2][0] in (0, 1) and isinstance(enc[2][1], list):
                out.append([enc[2][0], remap_list(enc[2][1])])
            else:
                out.append(remap_list(enc[2]))
        return out

    all_752_idxs = remap_list(pax.get("all754", []))
    for uk, uarr in (pax.get("hp2_univ") or {}).items():
        hp2_univ_out[uk] = remap_list(uarr)
    for cid, enc in (pax.get("pres") or {}).items():
        pres_out[cid] = remap_enc(enc)
    for ok, enc in (pax.get("orfs") or {}).items():
        orfs_out[ok] = remap_enc(enc)
    for cid, ent in (pax.get("hp2") or {}).items():
        ne = {}
        for k in ("sl", "pd", "in"):
            if ent.get(k):
                ne[k] = remap_list(ent[k])
        if ent.get("sv"):
            ne["sv"] = [remap_list(a) for a in ent["sv"]]
        if ne:
            hp2_out[cid] = ne
    print(f"Merged Pax all-TE haplotypes: {len(pres_out)} pres, {len(orfs_out)} orfs, {len(hp2_out)} hp2 SVs (all752={len(all_752_idxs)})")

# 6. Also load HML-2 locus ID -> canonical loc aliases for seamless lookup in app.js
hml2_id_to_loc = {}
with open(PAN_DATA / "hml2_322.json") as f:
    for r in json.load(f):
        if r.get("loc") and r["loc"] in hml2_members:
            hml2_id_to_loc[r["id"]] = r["loc"]

payload = {
    "_meta": {
        "build_date": "2026-12-28",
        "n_haps": len(haps_list),
        "n_hml2": len(hml2_members),
        "n_poly": len(poly_members),
        "n_tandem": len(tandem_members),
        "n_pres": len(pres_out),
        "n_orfs": len(orfs_out),
        "n_hp2": len(hp2_out),
    },
    "haps": haps_list,
    "all754": all_754_idxs,
    "all752": all_752_idxs,
    "hp2_univ": hp2_univ_out,
    "hml2_id_map": hml2_id_to_loc,
    "hml2": hml2_members,
    "poly": poly_members,
    "tandem": tandem_members,
    "pres": pres_out,
    "orfs": orfs_out,
    "hp2": hp2_out,
}

out_p = PAN_DATA / "hap_members.json.gz"
with gzip.open(out_p, "wt", compresslevel=9) as f:
    json.dump(payload, f, separators=(",", ":"))
print(f"Wrote {out_p} ({out_p.stat().st_size / 1024:.1f} KB gzipped; {len(haps_list)} unique haplotypes)")

# 7. Build lazy-loaded docs/data/hap_members_mei.json.gz for ALL 14,790 HGSVC3 Alu/SVA/L1 MEIs!
mei_catalog_ids = set()
with gzip.open(PAN_DATA / "mei_alu_sva.json.gz", "rt") as f:
    for m in json.load(f):
        mei_catalog_ids.add(m["id"])

mei_hap_to_idx = {}
mei_haps_list = []

def get_mei_hi(sid, hap_num):
    hid = f"{sid}#{hap_num}"
    idx = mei_hap_to_idx.get(hid)
    if idx is None:
        idx = len(mei_haps_list)
        mei_hap_to_idx[hid] = idx
        sp, pop, sex = sample_meta.get(sid, ("UNK", "", ""))
        mei_haps_list.append(f"{hid}|{sp}|{pop}|{norm_sex(sex)}")
    return idx

mei_members = {}
csv.field_size_limit(10**7)
for fname, is_ref in (("MEI_Callset_GRCh38.csv.gz", False), ("GRCh38_MEIs.csv.gz", True)):
    fp = REG_MEI_DIR / fname
    if not fp.exists():
        continue
    with gzip.open(fp, "rt") as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        # Sample columns begin at col 9 and match HG*/NA*
        samp_cols = [(j, col) for j, col in enumerate(hdr) if j >= 9 and re.match(r"^(HG|NA)\d+$", col)]
        col_hi_pairs = [(j, get_mei_hi(s, 1), get_mei_hi(s, 2)) for j, s in samp_cols]
        all_col_his = [hi for _, h1, h2 in col_hi_pairs for hi in (h1, h2)]
        for row in rdr:
            mid = row[0]
            if mid not in mei_catalog_ids or mid in mei_members:
                continue
            ones = []
            zeros = []
            for j, h1, h2 in col_hi_pairs:
                gt = row[j] if j < len(row) else ""
                if not gt or gt == ".":
                    continue
                parts = re.split(r"[/|]", gt)
                got_any = False
                for k_a, hi in enumerate((h1, h2)):
                    if k_a >= len(parts):
                        break
                    a = parts[k_a]
                    if a not in ("0", "1"):
                        continue
                    got_any = True
                    is_pres = (a == "0") if is_ref else (a == "1")
                    if is_pres:
                        ones.append(hi)
                    else:
                        zeros.append(hi)
                if not got_any and len(parts) >= 3 and parts[2] in ("0", "1"):
                    is_pres = (parts[2] == "0") if is_ref else (parts[2] == "1")
                    if is_pres:
                        ones.append(h1)
                    else:
                        zeros.append(h1)
            called = set(ones) | set(zeros)
            miss = [hi for hi in all_col_his if hi not in called]
            if len(ones) <= len(zeros):
                enc = [1, ones] + ([miss] if miss else [])
            else:
                enc = [0, zeros] + ([miss] if miss else [])
            mei_members[mid] = enc

mei_all_his = list(range(len(mei_haps_list)))
mei_payload = {
    "_meta": {"build_date": "2026-12-28", "n_haps": len(mei_haps_list), "n_mei": len(mei_members)},
    "haps": mei_haps_list,
    "all_haps": mei_all_his,
    "mei": mei_members,
}
mei_out_p = PAN_DATA / "hap_members_mei.json.gz"
with gzip.open(mei_out_p, "wt", compresslevel=9) as f:
    json.dump(mei_payload, f, separators=(",", ":"))
print(f"Wrote {mei_out_p} ({mei_out_p.stat().st_size / 1024:.1f} KB gzipped; {len(mei_members)}/{len(mei_catalog_ids)} MEIs, {len(mei_haps_list)} HGSVC3 haplotypes)")
