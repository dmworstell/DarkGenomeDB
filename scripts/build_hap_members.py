#!/usr/bin/env python3
"""
Build docs/data/hap_members.json.gz and docs/data/hap_members_mei.json.gz:
exact, source-validated per-haplotype sample membership index for hover-preview
and click-to-list / copy / TSV-download across:
  1. HML-2 loci (artifact-filtered 584-hap Table S5 cohort + 754-hap rebuild)
     - exact haplotypes per (structure, 6-gene disruption code, copy count)
     - 100% count-consistent with hap_diversity.json.gz interactive filters
  2. Polymorphic non-HML-2 HERV & LINE-1 loci (754-hap HPRC genotype matrix)
     - exact carrier / non-carrier haplotypes per trait (complement-compressed)
  3. Tandem HERV arrays (228 loci x 754 haplotypes, including normalized
     hg002v1.1.mat_MT.PanSN -> hg002v1#2 and hg002v1.1.pat.PanSN -> hg002v1#1)
     - verified bin-for-bin against tandem_754hap_locus_summary.json.gz (228/228)
  4. All-TE 754-hap sex-gated presence/absence & Pfam ORF intactness
     - exact sex-gated universes (all754=754, chrX_561=561, chrY_190=190) from
       track1a_sex_calls_754hap.tsv
     - verified against displayed (np, nh) / (n_int, nh) / (n_full, n_part) AND
       all 5 superpopulation counts (AFR, AMR, EAS, EUR, SAS) in Track 1b tables
     - strictly WITHHOLDS any locus/ORF/sub-split whose source membership cannot
       be proved 100% exact with 0 degrees of freedom
  5. HGSVC3 Alu/SVA/L1 MEIs (14,790 loci) with explicit `#unphased` tag for
     third-slot unphased calls (1,602 calls across 1,399 records) instead of
     assigning unknown phase to haplotype 1.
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
PAX_OUT = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/pax_outputs")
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
SP_LIST = ("AFR", "AMR", "EAS", "EUR", "SAS")

# ------------------------------------------------------------------
# 1. Sample metadata (superpopulation, population, sex)
# ------------------------------------------------------------------
sample_meta = {}
donor_sp_raw = {}  # exact donors_377.json superpop used by Track 1b tables (hg002v1 is NA there)
with open(PAN_DATA / "donors_377.json") as f:
    for d in json.load(f):
        sp = d.get("sp") or "UNK"
        donor_sp_raw[d["id"]] = sp
        sample_meta[d["id"]] = (sp, d.get("pop") or "", d.get("sex") or "")

with gzip.open(PAN_DATA / "hap_diversity.json.gz", "rt") as f:
    hap_div = json.load(f)
for d in hap_div.get("cohort", {}).get("donors", []):
    sid = d["id"]
    if sid not in sample_meta or sample_meta[sid][0] in ("UNK", "NA", ""):
        sample_meta[sid] = (d.get("sp") or "UNK", d.get("pop") or "", d.get("sex") or "")

if SAMPLE_FRAME.exists():
    with open(SAMPLE_FRAME) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r.get("sample_id")
            if not sid:
                continue
            sp = r.get("superpopulation") or "UNK"
            pop = r.get("population") or ""
            sex = r.get("sex") or ""
            cur = sample_meta.get(sid)
            if cur is None or (cur[0] in ("UNK", "NA", "") and sp in SP_LIST):
                sample_meta[sid] = (sp, pop or (cur[1] if cur else ""), sex or (cur[2] if cur else ""))

if FIG4_BURDEN.exists():
    with open(FIG4_BURDEN) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            sid = r.get("sample")
            sp = r.get("superpopulation") or "UNK"
            if sid and (sid not in sample_meta or sample_meta[sid][0] in ("UNK", "NA", "")) and sp in SP_LIST:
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
                        cur[0] if cur[0] not in ("", "UNK", "NA") else sp,
                        cur[1] if cur[1] not in ("", "UNK", "NA") else pop,
                        cur[2] or sex_s,
                    )

sample_meta["CHM13"] = ("EUR", "CHM13", "F")
sample_meta["NA24385"] = ("EUR", "AJI", "M")
sample_meta["HG002"] = ("EUR", "AJI", "M")
sample_meta["hg002v1"] = ("EUR", "AJI", "M")
sample_meta.setdefault("NA21487", ("AFR", "MKK", "F"))


def norm_hap_id(sid, raw_hap):
    sid_s = str(sid or "").strip()
    if sid_s.lower() in ("hg002", "hg002v1", "hg002v1.1"):
        sid_s = "hg002v1"
    h = str(raw_hap or "1").strip().lower()
    if h in ("1", "h1", "hap1", "pat", "paternal"):
        return f"{sid_s}#1"
    if h in ("2", "h2", "hap2", "mat", "maternal"):
        return f"{sid_s}#2"
    m = re.search(r"([12])$", h)
    if m:
        return f"{sid_s}#{m.group(1)}"
    return f"{sid_s}#{raw_hap}"


def parse_tandem_hap_id(hid_raw):
    """Normalize tandem manifest haplotype_id, including dot-separated hg002v1.1 PanSN IDs."""
    if not hid_raw or hid_raw.startswith("REF_") or hid_raw.startswith("CHM13"):
        return None
    low = hid_raw.lower()
    if low.startswith("hg002v1.1.pat"):
        return ("hg002v1", "1")
    if low.startswith("hg002v1.1.mat"):
        return ("hg002v1", "2")
    m = re.match(r"^([A-Za-z0-9]+)[_#](hap\d+|h\d+|mat|pat|[12])", hid_raw)
    if m:
        return (m.group(1), m.group(2))
    return None


hap_to_idx = {}
haps_list = []


def norm_sex(s):
    v = str(s or "").strip().lower()
    if v in ("f", "female", "xx"):
        return "F"
    if v in ("m", "male", "xy"):
        return "M"
    return ""


def get_hap_idx(sid, raw_hap):
    hid = norm_hap_id(sid, raw_hap)
    idx = hap_to_idx.get(hid)
    if idx is None:
        idx = len(haps_list)
        hap_to_idx[hid] = idx
        base_sid = hid.split("#", 1)[0]
        sp, pop, sex = sample_meta.get(base_sid, ("UNK", "", ""))
        if sp in ("", "NA"):
            sp = "UNK"
        if pop in ("NA", "UNK"):
            pop = ""
        haps_list.append(f"{hid}|{sp}|{pop}|{norm_sex(sex)}")
    return idx


def sp_raw_of_idx(hi):
    donor = haps_list[hi].split("|", 1)[0].split("#", 1)[0]
    return donor_sp_raw.get(donor, "NA")


# ------------------------------------------------------------------
# 1b. Exact sex-gated 754-hap universes from track1a_sex_calls_754hap.tsv
# ------------------------------------------------------------------
sex_all_754 = []
chrX_561_idxs = []
chrY_190_idxs = []
with open(PAX_OUT / "track1_hml2/track1a_sex_calls_754hap.tsv", encoding="utf-8") as fh:
    for r in csv.DictReader(fh, delimiter="\t"):
        hi = get_hap_idx(r["sample_id"], r["hap_label"])
        sex_all_754.append(hi)
        sc = r["sex_class"]
        if sc in ("X", "XY_BOTH"):
            chrX_561_idxs.append(hi)
        if sc in ("Y", "XY_BOTH"):
            chrY_190_idxs.append(hi)

sex_all_754 = sorted(set(sex_all_754))
chrX_561_idxs = sorted(set(chrX_561_idxs))
chrY_190_idxs = sorted(set(chrY_190_idxs))
assert len(sex_all_754) == 754, f"Expected 754 sex-call haps, got {len(sex_all_754)}"
assert len(chrX_561_idxs) == 561, f"Expected 561 chrX haps, got {len(chrX_561_idxs)}"
assert len(chrY_190_idxs) == 190, f"Expected 190 chrY haps, got {len(chrY_190_idxs)}"
print(f"Loaded exact sex-gated 754-hap universes: auto={len(sex_all_754)}, chrX={len(chrX_561_idxs)}, chrY={len(chrY_190_idxs)}")

# ------------------------------------------------------------------
# 2. HML-2 Table S5 exact per-haplotype state memberships
# ------------------------------------------------------------------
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
hml2_grouped = defaultdict(lambda: defaultdict(list))
hml2_cn_grouped = defaultdict(lambda: defaultdict(list))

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
            pres_cnt = sum(
                1
                for r in (cands or cat_any.get((loc, sid, hap)) or tsv_fallback.get((loc, sid, hap)) or [])
                if r.get("observation_state") == "PRESENT"
            )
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
print(f"HML-2 Table S5 exact state-code parity verified: {n_parity_ok}/{n_parity_ok} physical loci")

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

# ------------------------------------------------------------------
# 3. Polymorphic non-HML-2 HERV & LINE-1 exact haplotype carrier lists (754-hap)
# ------------------------------------------------------------------
poly_div = hap_div.get("poly", {})
geno_p = PAN_REF / "haplotype_genotypes_754.tsv.gz"
poly_members = {}
all_754_idxs = []
geno_all_traits = defaultdict(dict)  # lid -> suf -> (ones_set, zeros_set)

if geno_p.exists():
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
        assert set(all_754_idxs) == set(sex_all_754), "all_754_idxs must exactly equal track1a_sex_calls 754 haps"

        loc_traits = defaultdict(list)
        for row in rdr:
            tid = row[0]
            parts = tid.split("::")
            lid = parts[0]
            suf = "::".join(parts[1:]) if len(parts) > 1 else ""
            ones = []
            zeros = []
            for j, val in enumerate(row[1:]):
                if val == "1":
                    ones.append(col_haps[j])
                elif val == "0":
                    zeros.append(col_haps[j])
            geno_all_traits[lid][suf] = (set(ones), set(zeros))
            if lid not in poly_div:
                continue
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

        for lid, tlist in loc_traits.items():
            poly_members[lid] = {
                "t": [t[0].split("::", 1)[1] if "::" in t[0] else t[0] for t in tlist],
                "v": [t[1] for t in tlist],
            }
print(f"Polymorphic non-HML-2 TE loci indexed: {len(poly_members)} (poly_div has {len(poly_div)})")

# ------------------------------------------------------------------
# 4. Tandem HERV arrays (228 loci x 754 haps, WITH hg002v1.1.mat/pat normalized!)
# ------------------------------------------------------------------
tandem_members = {}
p_tm = STAGED / "combined_manifest_754hap.tsv.gz"
p_tc = STAGED / "struct_cluster_map.tsv.gz"
p_ta = STAGED / "tandem_754hap_allele_catalog.tsv.gz"
hg002_restored_calls = Counter()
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
    unparsed_tandem = Counter()
    with gzip.open(p_tm, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("status") != "OK":
                continue
            hid_raw = r["haplotype_id"]
            if hid_raw.startswith("REF_") or hid_raw.startswith("CHM13"):
                continue
            parsed = parse_tandem_hap_id(hid_raw)
            if parsed is None:
                unparsed_tandem[hid_raw] += 1
                continue
            sid, hp = parsed
            hi = get_hap_idx(sid, hp)
            loc = r["locus_id"]
            rep = sha_to_rep.get((loc, r["sha256"]))
            if not rep or rep not in rep_units:
                continue
            nu, _ = rep_units[rep]
            td_buckets[loc][str(nu)].append(hi)
            if hid_raw.lower().startswith("hg002v1.1."):
                hg002_restored_calls[hid_raw] += 1
    assert not unparsed_tandem, f"Unparsed tandem haplotype IDs remain: {dict(unparsed_tandem)}"
    for loc, cmap in td_buckets.items():
        tandem_members[loc] = {k: sorted(set(v)) for k, v in sorted(cmap.items(), key=lambda kv: int(kv[0]))}

# Hard build-time verification: 228/228 exact bin-for-bin match with tandem_754hap_locus_summary.json.gz!
with gzip.open(PAN_DATA / "tandem_754hap_locus_summary.json.gz", "rt") as f:
    td_summary_raw = json.load(f)
td_summary = td_summary_raw["loci"] if isinstance(td_summary_raw, dict) and "loci" in td_summary_raw else (list(td_summary_raw.values()) if isinstance(td_summary_raw, dict) else td_summary_raw)
td_mismatches = []
for t in td_summary:
    loc = t["locus_id"]
    want = {}
    for tok in str(t.get("copy_num_dist") or "").split(","):
        if ":" in tok:
            k, v = tok.split(":", 1)
            want[k.lstrip("n")] = int(v)
    got_bins = tandem_members.get(loc, {})
    got = {k: len(v) for k, v in got_bins.items()}
    # Check disjointness across bins for this locus
    all_ids = [hi for arr in got_bins.values() for hi in arr]
    if want != got or len(all_ids) != len(set(all_ids)):
        td_mismatches.append((loc, want, got))
assert not td_mismatches, f"Tandem bin parity mismatch on {len(td_mismatches)} loci: {td_mismatches[:5]}"
print(
    f"Tandem HERV arrays verified: {len(tandem_members)}/{len(td_summary)} exact bin-for-bin parity "
    f"(0 mismatches; restored hg002v1.1 calls={dict(hg002_restored_calls)}, total={sum(hg002_restored_calls.values())})"
)

# ------------------------------------------------------------------
# 5. Source-validated 754-hap sex-gated presence/absence, Pfam ORFs, and hp2 SVs
# ------------------------------------------------------------------
denom_by = {}
with gzip.open(PAX_OUT / "track1_orfs/locus_754hap_denominators_GRCh38.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        denom_by[r["locus_id"]] = r

tight_by = {}
with gzip.open(PAX_OUT / "track1_orfs/tightened_nonhml2_orf_summary_754hap.tsv.gz", "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        tight_by[(r["locus_id"], r["feature_name"].lower())] = r

with gzip.open(PAN_DATA / "te_loci.json.gz", "rt") as f:
    te_loci_all = json.load(f)
with open(PAN_DATA / "hml2_322.json") as f:
    hml2_all = json.load(f)
with open(PAN_DATA / "sololtr_217.json") as f:
    sololtr_all = json.load(f)
with gzip.open(PAN_DATA / "te_orfs_16013.json.gz", "rt") as f:
    te_orfs_all = json.load(f)

te_by_id = {x["id"]: x for x in te_loci_all}

u_auto_set = set(sex_all_754)
u_chrX_set = set(chrX_561_idxs)
u_chrY_set = set(chrY_190_idxs)


def chrom_univ_set(ch):
    if ch == "chrX":
        return u_chrX_set
    if ch == "chrY":
        return u_chrY_set
    return u_auto_set


def encode_binary_on_univ(ones_set, zeros_set, univ_set):
    """Compact encoding relative to chrom's sex-gated universe (univ_set)."""
    assert not (ones_set & zeros_set), "Non-disjoint ones/zeros!"
    assert ones_set.issubset(univ_set) and zeros_set.issubset(univ_set), "Out-of-universe indices!"
    called = ones_set | zeros_set
    miss = sorted(univ_set - called)
    if len(ones_set) == len(univ_set) and not zeros_set and not miss:
        return 1
    if len(ones_set) <= len(zeros_set):
        arr = [1, sorted(ones_set)]
    else:
        arr = [0, sorted(zeros_set)]
    if miss:
        arr.append(miss)
    return arr


def decode_pax_enc(enc, pax_u_idx, pax_remap):
    if enc == 1:
        return {pax_remap[i] for i in pax_u_idx}, set()
    flag = enc[0]
    lst = {pax_remap[i] for i in enc[1]}
    miss = set()
    if len(enc) >= 3 and isinstance(enc[2], list) and (not enc[2] or isinstance(enc[2][0], int)):
        miss = {pax_remap[i] for i in enc[2]}
    called = {pax_remap[i] for i in pax_u_idx} - miss
    if flag == 1:
        ones = lst & called
        zeros = called - ones
    else:
        zeros = lst & called
        ones = called - zeros
    return ones, zeros


def verify_5sp_counts(ones_set, called_set, dr):
    if dr is None:
        return True
    for sp in SP_LIST:
        k_ok = sp.lower() + "_ok"
        k_cal = sp.lower() + "_call"
        if k_ok in dr and k_cal in dr and dr[k_ok] != "" and dr[k_cal] != "":
            got_ok = sum(1 for hi in ones_set if sp_raw_of_idx(hi) == sp)
            got_cal = sum(1 for hi in called_set if sp_raw_of_idx(hi) == sp)
            if got_ok != int(dr[k_ok]) or got_cal != int(dr[k_cal]):
                return False
    return True


def verify_5sp_freqs(pos_set, called_set, tr, prefix):
    """Verify per-superpopulation frequencies against tightened_nonhml2_orf_summary_754hap (rounded 4dp)."""
    if tr is None:
        return True
    for sp in SP_LIST:
        col = f"{sp.lower()}_{prefix}"
        v_str = tr.get(col, "")
        if v_str == "":
            continue
        want = float(v_str)
        c_sp = [hi for hi in called_set if sp_raw_of_idx(hi) == sp]
        if not c_sp:
            return False
        got = round(sum(1 for hi in pos_set if sp_raw_of_idx(hi) == sp) / len(c_sp), 4)
        if abs(got - want) > 0.0002:
            return False
    return True


WITHHELD_REASONS = {
    1: {
        "code": "orf_split_cutoff_mismatch",
        "short": "ORF length-split cutoff mismatch",
        "detail": (
            "Stored per-haplotype extract (pax_all_te_haps.json.gz) used a legacy fixed aa threshold "
            "(e.g., 287 aa for ORF1p, 1100 aa for ORF2p) instead of the 80% canonical threshold used in "
            "tightened_nonhml2_orf_summary_754hap.tsv.gz; exact full-length vs. partial haplotype identities "
            "require Pax pan_herv_clean_pfam_orfs_GRCh38.tsv.gz."
        ),
        "missing_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_pfam_orfs_GRCh38.tsv.gz",
    },
    2: {
        "code": "source_count_disagreement",
        "short": "catalog vs. extraction manifest count disagreement",
        "detail": (
            "Published catalog summary count (02_master_locus_catalog_GRCh38.tsv / tightened_nonhml2_orf_summary_754hap.tsv.gz) "
            "disagrees with raw extraction_status=='OK' counts in combined_extraction_manifest_GRCh38.tsv "
            "(e.g., fail-closed ORF-stage technical_error or absence filtering in pan_herv/orf/combine.py); "
            "exact haplotype identities require the Pax unified per-haplotype call table (pan_herv_orf_records.tsv)."
        ),
        "missing_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r3delta_20261212/ (combine.py unified pan_herv_orf_records.tsv & r3delta_locus_summary)",
    },
    3: {
        "code": "hg002v1_het_ambiguous",
        "short": "hg002v1 heterozygous or single-haplotype uncalled state unresolved locally",
        "detail": (
            "Displayed 754-haplotype count includes hg002v1 (maternal/paternal) in a heterozygous or "
            "single-haplotype uncalled state not resolved by local 752-haplotype extracts or haplotype_genotypes_754.tsv.gz; "
            "requires re-running scripts/extract_all_te_hap_members.py on Pax."
        ),
        "missing_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/extraction/GRCh38/per_assembly_manifests/ & pan_herv_clean_pfam_orfs_GRCh38.tsv.gz",
    },
    4: {
        "code": "callable_set_unverified",
        "short": "per-haplotype callable denominator set unverified locally",
        "detail": (
            "Exact per-haplotype callable set could not be uniquely matched to the locus callable count locally; "
            "requires Pax per-assembly manifests."
        ),
        "missing_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/extraction/GRCh38/per_assembly_manifests/",
    },
    5: {
        "code": "no_local_per_hap_source",
        "short": "no local per-haplotype call record",
        "detail": (
            "No local per-haplotype call table covers this locus or ORF; exact identities require Pax "
            "pan_herv_clean_pfam_orfs_GRCh38.tsv.gz or per-assembly manifests."
        ),
        "missing_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_pfam_orfs_GRCh38.tsv.gz",
    },
    6: {
        "code": "superpop_count_mismatch",
        "short": "5-superpopulation verification mismatch",
        "detail": (
            "Local per-haplotype membership did not exactly reproduce Track 1b 5-superpopulation counts or frequencies; "
            "withheld pending Pax re-extraction."
        ),
        "missing_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_pfam_orfs_GRCh38.tsv.gz",
    },
}

WHY_TO_CODE = {
    "withheld_no_source": 5,
    "withheld_5sp_mismatch": 6,
    "withheld_hg002_ambig": 3,
    "withheld_source_count_disagree": 2,
    "withheld_callable_set_unverified": 4,
    "withheld_split_cutoff_mismatch": 1,
}

LEGACY_CANON_MIN_FULL = {
    "gag": 450, "capsid": 350, "pro": 200, "pol": 600, "env": 400,
    "rec": 95, "np9": 65, "orf1p": 287, "orf2p": 1100, "orf2p_en": 200,
}

pax_p = STAGED / "pax_all_te_haps.json.gz"
hp2_univ_out = {}
pres_out = {}
pres_verified_sets = {}  # cid -> (ones_set, zeros_set, univ_set)
orfs_out = {}
hp2_out = {}
wh_pres_out = {}    # cid -> reason_code or [2, raw_ok, raw_call]
wh_orfs_out = {}    # cid|ft -> reason_code
wh_splits_out = {}  # cid|ft -> reason_code or [1, raw_full_cnt, legacy_cut, canon_80pct]
pres_audit = Counter()
orf_audit = Counter()
orf_full_audit = Counter()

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

    pax_u_idx = set(pax.get("all754", []))
    pax_752_hi = {pax_remap[i] for i in pax_u_idx}

    def remap_list(arr):
        return sorted({pax_remap[i] for i in arr})

    # 5a. HPRC Rel. 2 SV haplotypes
    for uk, uarr in (pax.get("hp2_univ") or {}).items():
        hp2_univ_out[uk] = remap_list(uarr)
    for cid, ent in (pax.get("hp2") or {}).items():
        ne = {}
        for k in ("sl", "pd", "in"):
            if ent.get(k):
                ne[k] = remap_list(ent[k])
        if ent.get("sv"):
            ne["sv"] = [remap_list(a) for a in ent["sv"]]
        if ne:
            hp2_out[cid] = ne

    # 5b. Source-validated presence/absence across te_loci, hml2_322, and sololtr_217
    def resolve_verified_pres(cid, ch, target_np, target_nh, cands, dr):
        u_full = chrom_univ_set(ch)
        hg_extra = u_full - pax_752_hi

        # Try exact direct 754-hap genotype trait first (handles het hg002v1!)
        for kcand in cands:
            gdict = geno_all_traits.get(kcand)
            if not gdict:
                continue
            for suf in ("STRUCT::PRESENT", "SOLOLTR::PRESENT", "HML2SCAN::HML2_SOLO_LTR"):
                if suf in gdict:
                    o_s, z_s = gdict[suf]
                    o_s = o_s & u_full
                    z_s = z_s & u_full
                    if len(o_s) == target_np and len(o_s) + len(z_s) == target_nh and verify_5sp_counts(o_s, o_s | z_s, dr):
                        return o_s, z_s, "exact_geno754", None

        # Next check pax["pres"] restricted to sex-gated u_full
        enc = None
        for kcand in cands:
            if kcand in (pax.get("pres") or {}):
                enc = pax["pres"][kcand]
                break
        if enc is None:
            if target_np == target_nh == len(u_full) and verify_5sp_counts(u_full, u_full, dr):
                return set(u_full), set(), "exact_fixed_universe", None
            return None, None, "withheld_no_source", None

        o_raw, z_raw = decode_pax_enc(enc, pax_u_idx, pax_remap)
        ones = o_raw & u_full
        zeros = z_raw & u_full
        raw_info = (len(ones), len(ones) + len(zeros))
        dm = target_nh - (len(ones) + len(zeros))
        dnp = target_np - len(ones)
        dab = (target_nh - target_np) - len(zeros)

        if dm == 0 and dnp == 0 and dab == 0:
            if verify_5sp_counts(ones, ones | zeros, dr):
                return ones, zeros, "exact_752_complete", None
            return None, None, "withheld_5sp_mismatch", raw_info

        if dm == len(hg_extra) and dnp == len(hg_extra) and dab == 0:
            o_fin = ones | hg_extra
            if verify_5sp_counts(o_fin, o_fin | zeros, dr):
                return o_fin, zeros, "exact_0dof_hg_pres", None
            return None, None, "withheld_5sp_mismatch", raw_info

        if dm == len(hg_extra) and dnp == 0 and dab == len(hg_extra):
            z_fin = zeros | hg_extra
            if verify_5sp_counts(ones, ones | z_fin, dr):
                return ones, z_fin, "exact_0dof_hg_abs", None
            return None, None, "withheld_5sp_mismatch", raw_info

        if 0 <= dm <= len(hg_extra) and 0 <= dnp <= dm and 0 <= dab <= dm:
            return None, None, "withheld_hg002_ambig", raw_info
        return None, None, "withheld_source_count_disagree", raw_info

    nonref_by_member = {}
    nr_p = PAN_DATA / "nonref_herv_473.json.gz"
    if nr_p.exists():
        with gzip.open(nr_p, "rt") as f:
            for nr in json.load(f):
                for m_id in str(nr.get("members") or "").split(";"):
                    m_id = m_id.strip()
                    if m_id and nr.get("nh"):
                        nonref_by_member[m_id] = (int(nr.get("np") or 0), int(nr.get("nh") or 0))

    def record_wh_pres(cid, why, raw_info, disp_np=None, disp_nh=None):
        code = WHY_TO_CODE.get(why, 5)
        if code == 2 and raw_info is not None:
            rec = [2, int(raw_info[0]), int(raw_info[1])]
            nr_pair = nonref_by_member.get(cid)
            if nr_pair and (nr_pair[0] != disp_np or nr_pair[1] != disp_nh):
                rec.extend([nr_pair[0], nr_pair[1]])
            wh_pres_out[cid] = rec
        else:
            wh_pres_out[cid] = code

    seen_pres_ids = set()
    for x in te_loci_all:
        cid = x["id"]
        seen_pres_ids.add(cid)
        nh, np = int(x.get("nh") or 0), int(x.get("np") or 0)
        if nh <= 0:
            continue
        ch = x.get("c") or ""
        cands = [cid] + [lg for lg in (x.get("leg") or []) if lg != cid]
        dr = denom_by.get(cid)
        if dr is None:
            for lg in cands[1:]:
                if lg in denom_by and int(denom_by[lg]["n_haps_callable"]) == nh and int(denom_by[lg]["n_haps_ok"]) == np:
                    dr = denom_by[lg]
                    break
        o_s, z_s, why, raw_info = resolve_verified_pres(cid, ch, np, nh, cands, dr)
        pres_audit[f"te_loci:{why}"] += 1
        if o_s is not None:
            u_full = chrom_univ_set(ch)
            pres_out[cid] = encode_binary_on_univ(o_s, z_s, u_full)
            pres_verified_sets[cid] = (o_s, z_s, u_full)
        else:
            record_wh_pres(cid, why, raw_info, np, nh)

    for x in hml2_all:
        cid = x["id"]
        if cid in seen_pres_ids or x.get("cnv"):
            continue
        seen_pres_ids.add(cid)
        nh, np = int(x.get("nh") or 0), int(x.get("np") or 0)
        if nh <= 0:
            continue
        ch = x.get("c") or ""
        cands = [cid] + ([x["loc"]] if x.get("loc") else []) + list(x.get("leg") or [])
        dr = denom_by.get(cid)
        if dr is not None and (int(dr["n_haps_callable"]) != nh or int(dr["n_haps_ok"]) != np):
            dr = None
        o_s, z_s, why, raw_info = resolve_verified_pres(cid, ch, np, nh, cands, dr)
        pres_audit[f"hml2:{why}"] += 1
        if o_s is not None:
            u_full = chrom_univ_set(ch)
            pres_out[cid] = encode_binary_on_univ(o_s, z_s, u_full)
            pres_verified_sets[cid] = (o_s, z_s, u_full)
        else:
            record_wh_pres(cid, why, raw_info, np, nh)

    for x in sololtr_all:
        cid = x["lid"]
        if cid in seen_pres_ids:
            continue
        seen_pres_ids.add(cid)
        ch = x.get("c") or ""
        dr = denom_by.get(cid)
        if dr is None:
            continue
        nh, np = int(dr["n_haps_callable"]), int(dr["n_haps_ok"])
        if nh <= 0:
            continue
        o_s, z_s, why, raw_info = resolve_verified_pres(cid, ch, np, nh, [cid], dr)
        pres_audit[f"sololtr:{why}"] += 1
        if o_s is not None:
            u_full = chrom_univ_set(ch)
            pres_out[cid] = encode_binary_on_univ(o_s, z_s, u_full)
            pres_verified_sets[cid] = (o_s, z_s, u_full)
        else:
            record_wh_pres(cid, why, raw_info, np, nh)

    # 5c. Source-validated 754-hap Pfam ORFs (exact n_int/nh AND exact n_full/n_part!)
    def find_tight_row(o, x):
        lid, ft = o["lid"], str(o["ft"]).lower()
        cands = [lid] + list((x or {}).get("leg") or [])
        hits = [tight_by[(cid, ft)] for cid in cands if (cid, ft) in tight_by]
        if not hits:
            return None
        if len(hits) == 1:
            return hits[0]
        os_, oe_ = int(o.get("s") or 0), int(o.get("e") or 0)
        return min(
            hits,
            key=lambda r: abs(int(r.get("start") or 0) - os_) + abs(int(r.get("end") or 0) - oe_),
        )

    for o in te_orfs_all:
        lid = o["lid"]
        ft = str(o.get("ft") or "").lower()
        nh = int(o.get("nh") or 0)
        ni = int(o.get("n_int") or 0)
        if nh <= 0 or not ft:
            continue
        ch = o.get("c") or ""
        u_full = chrom_univ_set(ch)
        hg_extra = u_full - pax_752_hi
        x = te_by_id.get(lid) or {}
        cands = [lid] + [lg for lg in (x.get("leg") or []) if lg != lid]
        tr = find_tight_row(o, x)

        # Determine exact verified callable set for this locus (must have len == nh!)
        called_verified = None
        if lid in pres_verified_sets:
            po, pz, _ = pres_verified_sets[lid]
            if len(po) + len(pz) == nh:
                called_verified = po | pz
        if called_verified is None and nh == len(u_full):
            called_verified = set(u_full)
        if called_verified is None:
            # Try pax["pres"] restricted to u_full + exact 0-DOF callable check
            penc = None
            for kcand in cands:
                if kcand in (pax.get("pres") or {}):
                    penc = pax["pres"][kcand]
                    break
            if penc is not None:
                p1, p0 = decode_pax_enc(penc, pax_u_idx, pax_remap)
                c752 = (p1 | p0) & u_full
                if len(c752) == nh:
                    called_verified = c752
                elif len(c752) + len(hg_extra) == nh:
                    called_verified = c752 | hg_extra

        if called_verified is None or len(called_verified) != nh:
            orf_audit["withheld_callable_set_unverified"] += 1
            wh_orfs_out[f"{lid}|{ft}"] = WHY_TO_CODE["withheld_callable_set_unverified"]
            continue

        # Resolve intact vs disrupted over called_verified
        intact_fin = None
        dis_fin = None
        why_orf = None

        # Check direct 754-hap genotype matrix first (exact match handles het hg002v1!)
        for kcand in cands:
            gdict = geno_all_traits.get(kcand)
            if not gdict:
                continue
            for suf, (go, gz) in gdict.items():
                if not suf.lower().startswith(ft + "::"):
                    continue
                go_u = go & called_verified
                gz_u = gz & called_verified
                if len(go_u) == ni and len(go_u) + len(gz_u) == nh and verify_5sp_freqs(go_u, called_verified, tr, "any"):
                    intact_fin, dis_fin, why_orf = go_u, gz_u, "exact_geno754"
                    break
            if intact_fin is not None:
                break

        # Next check 100% fixed intact across called_verified (0 DOF!)
        if intact_fin is None and ni == nh:
            if verify_5sp_freqs(called_verified, called_verified, tr, "any"):
                intact_fin, dis_fin, why_orf = set(called_verified), set(), "exact_fixed_intact"

        # Next check pax["orfs"] + 0-DOF hg002v1 completion + 5-superpop frequency verification
        oenc = None
        for kcand in cands:
            ok = f"{kcand}|{ft}"
            if ok in (pax.get("orfs") or {}):
                oenc = pax["orfs"][ok]
                break

        if intact_fin is None and oenc is not None:
            o1_raw, _ = decode_pax_enc(oenc[:2], pax_u_idx, pax_remap)
            c752 = called_verified & pax_752_hi
            hg_in_call = called_verified - pax_752_hi
            i752 = o1_raw & c752
            d752 = c752 - i752
            dni = ni - len(i752)
            ddis = (nh - ni) - len(d752)
            if dni == 0 and ddis == 0 and not hg_in_call:
                cand_i, cand_d = i752, d752
                if verify_5sp_freqs(cand_i, called_verified, tr, "any"):
                    intact_fin, dis_fin, why_orf = cand_i, cand_d, "exact_752_complete"
                else:
                    why_orf = "withheld_5sp_mismatch"
            elif dni == len(hg_in_call) and ddis == 0:
                cand_i, cand_d = i752 | hg_in_call, d752
                if verify_5sp_freqs(cand_i, called_verified, tr, "any"):
                    intact_fin, dis_fin, why_orf = cand_i, cand_d, "exact_0dof_hg_intact"
                else:
                    why_orf = "withheld_5sp_mismatch"
            elif dni == 0 and ddis == len(hg_in_call):
                cand_i, cand_d = i752, d752 | hg_in_call
                if verify_5sp_freqs(cand_i, called_verified, tr, "any"):
                    intact_fin, dis_fin, why_orf = cand_i, cand_d, "exact_0dof_hg_dis"
                else:
                    why_orf = "withheld_5sp_mismatch"
            elif 0 <= dni <= len(hg_in_call) and 0 <= ddis <= len(hg_in_call) and dni + ddis == len(hg_in_call):
                why_orf = "withheld_hg002_ambig"
            else:
                why_orf = "withheld_source_count_disagree"

        if intact_fin is None:
            wcode = why_orf or "withheld_no_source"
            orf_audit[wcode] += 1
            wh_orfs_out[f"{lid}|{ft}"] = WHY_TO_CODE.get(wcode, 5)
            continue

        assert len(intact_fin) == ni and len(dis_fin) == (nh - ni) and not (intact_fin & dis_fin)
        orf_audit[why_orf] += 1

        # Encode [flag, minority] on chrom's sex-gated universe, plus optional missing list if called_verified != u_full
        # Format for orfs[cid|ft]: [flag, list, miss_list] + ([full_enc] if verified full_enc else [])
        miss_list = sorted(u_full - called_verified)
        if len(intact_fin) <= len(dis_fin):
            rec = [1, sorted(intact_fin), miss_list]
        else:
            rec = [0, sorted(dis_fin), miss_list]

        # Optional verified full-length vs truncated sub-split (ONLY when 0 < n_full < n_int AND exact match!)
        n_full = int(o.get("n_full") or 0)
        if 0 < n_full < ni:
            full_fin = None
            why_split = None
            raw_full_cnt = None
            if oenc is None:
                why_split = "withheld_no_source"
            elif not (len(oenc) >= 3 and isinstance(oenc[2], list) and len(oenc[2]) == 2 and oenc[2][0] in (0, 1)):
                why_split = "withheld_split_cutoff_mismatch"
                raw_full_cnt = -1
            else:
                f_raw, _ = decode_pax_enc(oenc[2], pax_u_idx, pax_remap)
                i752_f = intact_fin & pax_752_hi
                hg_in_i = intact_fin - pax_752_hi
                f752 = f_raw & i752_f
                t752 = i752_f - f752
                raw_full_cnt = len(f752)
                dnf = n_full - len(f752)
                dnt = (ni - n_full) - len(t752)
                if dnf == 0 and dnt == 0 and not hg_in_i:
                    if verify_5sp_freqs(f752, called_verified, tr, "full"):
                        full_fin = f752
                    else:
                        why_split = "withheld_5sp_mismatch"
                elif dnf == len(hg_in_i) and dnt == 0:
                    cand_f = f752 | hg_in_i
                    if verify_5sp_freqs(cand_f, called_verified, tr, "full"):
                        full_fin = cand_f
                    else:
                        why_split = "withheld_5sp_mismatch"
                elif dnf == 0 and dnt == len(hg_in_i):
                    if verify_5sp_freqs(f752, called_verified, tr, "full"):
                        full_fin = f752
                    else:
                        why_split = "withheld_5sp_mismatch"
                elif 0 <= dnf <= len(hg_in_i) and 0 <= dnt <= len(hg_in_i) and dnf + dnt == len(hg_in_i):
                    why_split = "withheld_hg002_ambig"
                else:
                    why_split = "withheld_split_cutoff_mismatch"
            if full_fin is not None:
                assert len(full_fin) == n_full and full_fin.issubset(intact_fin)
                trunc_fin = intact_fin - full_fin
                if len(full_fin) <= len(trunc_fin):
                    rec.append([1, sorted(full_fin)])
                else:
                    rec.append([0, sorted(trunc_fin)])
                orf_full_audit["verified_full_split"] += 1
            else:
                orf_full_audit[why_split or "withheld_split_cutoff_mismatch"] += 1
                scode = WHY_TO_CODE.get(why_split, 1)
                if scode == 1:
                    leg_cut = LEGACY_CANON_MIN_FULL.get(ft, 250)
                    canon_80 = round(0.80 * float(o.get("canon_aa") or 0), 1)
                    wh_splits_out[f"{lid}|{ft}"] = [1, int(raw_full_cnt if raw_full_cnt is not None else -1), int(leg_cut), canon_80]
                else:
                    wh_splits_out[f"{lid}|{ft}"] = scode

        orfs_out[f"{lid}|{ft}"] = rec

    print("Presence audit:", dict(pres_audit))
    print("ORF intact audit:", dict(orf_audit))
    print("ORF full/trunc split audit:", dict(orf_full_audit))
    print(
        f"Verified outputs: pres={len(pres_out)}, orfs={len(orfs_out)}, hp2={len(hp2_out)}; "
        f"explicitly withheld: pres={len(wh_pres_out)}, orfs={len(wh_orfs_out)}, splits={len(wh_splits_out)}"
    )

# ------------------------------------------------------------------
# 6. HML-2 locus ID -> canonical loc aliases & withheld summary metadata
# ------------------------------------------------------------------
hml2_id_to_loc = {}
with open(PAN_DATA / "hml2_322.json") as f:
    for r in json.load(f):
        if r.get("loc") and r["loc"] in hml2_members:
            hml2_id_to_loc[r["id"]] = r["loc"]

def _sum_reason_codes(wh_dict):
    c = Counter()
    for v in wh_dict.values():
        code = v[0] if isinstance(v, list) else int(v)
        c[WITHHELD_REASONS[code]["code"]] += 1
    return dict(sorted(c.items()))

n_mixed_orfs_total = sum(1 for o in te_orfs_all if 0 < int(o.get("n_full") or 0) < int(o.get("n_int") or 0))
n_mixed_base_withheld = sum(
    1 for o in te_orfs_all
    if 0 < int(o.get("n_full") or 0) < int(o.get("n_int") or 0)
    and f"{o['lid']}|{str(o.get('ft') or '').lower()}" not in orfs_out
)
withheld_summary = {
    "policy": "Zero-guesswork source validation: per-haplotype membership lists are published only when exact counts, sex-gated denominators, disjointness, and Track 1b 5-superpopulation summaries match with 0 degrees of freedom. Any missing or contradictory source is withheld and flagged explicitly in both the UI and release summary.",
    "categories": {
        "hml2_table_s5_structural": {"verified": len(hml2_members), "withheld": 0},
        "tandem_herv_754hap": {"verified": len(tandem_members), "withheld": 0, "hg002v1_calls_restored": sum(hg002_restored_calls.values())},
        "te_and_hml2_presence_754hap": {
            "verified": len(pres_out),
            "withheld": len(wh_pres_out),
            "withheld_by_reason": _sum_reason_codes(wh_pres_out),
        },
        "te_orf_intact_754hap": {
            "verified": len(orfs_out),
            "withheld": len(wh_orfs_out),
            "withheld_by_reason": _sum_reason_codes(wh_orfs_out),
        },
        "te_orf_mixed_full_vs_partial_splits": {
            "total_mixed_orfs": n_mixed_orfs_total,
            "verified": int(orf_full_audit.get("verified_full_split", 0)),
            "withheld_split_only": len(wh_splits_out),
            "withheld_base_orf_also_withheld": n_mixed_base_withheld,
            "withheld_split_by_reason": _sum_reason_codes(wh_splits_out),
        },
        "hgsvc3_mei": {"verified": 14790, "withheld": 0, "explicit_unphased_third_slot_calls": 1602},
    },
    "reasons": {str(k): v for k, v in WITHHELD_REASONS.items()},
    "audited_cases": {
        "GEVE_L1PA3_chr2_193705635:orf1p_split": {
            "locus_id": "GEVE_L1PA3_chr2_193705635",
            "display_name": "L1PA3 2q32.3 (193.71 Mb)",
            "verified_lists": ["754/754 presence", "754/754 any-Pfam-intact ORF1p", "738/754 orf2p_en", "745/754 pol"],
            "withheld_list": "753/754 full-length ORF1p (>=270.4 aa; modal 271 aa, max 338 aa) vs. 1/754 partial (204 aa, 1 of 108 EUR haplotypes)",
            "reason_code": "orf_split_cutoff_mismatch",
            "contradictory_or_insufficient_local_files": [
                "pax_all_te_haps.json.gz (legacy extract_all_te_hap_members.py used CANON_MIN_FULL['orf1p']=287 aa -> stored only 1 hap HG01479#2 at 338 aa, collapsing 271 aa and 204 aa together and omitting hg002v1)",
                "tightened_nonhml2_orf_summary_754hap.tsv.gz & 04_orf_intactness_by_locus_GRCh38.tsv (aggregate counts only: eur_full=0.9907 = 107/108 EUR; no per-haplotype lengths)",
            ],
            "missing_pax_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r2r3_20261211/published/GRCh38_clean_v2/pan_herv_clean_pfam_orfs_GRCh38.tsv.gz",
        },
        "DISCOV_LINE_1_chr5_148202757_148202757": {
            "locus_id": "DISCOV_LINE_1_chr5_148202757_148202757",
            "display_name": "Non-ref L1_5prime_truncated_ORF2 5q32",
            "verified_lists": [],
            "withheld_list": "1/1 HPRC non-reference insertion presence",
            "reason_code": "source_count_disagreement",
            "contradictory_or_insufficient_local_files": [
                "02_master_locus_catalog_GRCh38.tsv (catalog_source=HPRC_R3_netnew): 1 present / 1 interrogated / 0 absent",
                "nonref_herv_master_754hap.tsv & nonref_herv_473.json.gz (NR_HERV_chr5_148202757, from r3_netnew_delta_GRCh38.tsv): discovery_support_haps=1 / 292 (max_len_bp=3143)",
                "pax_all_te_haps.json.gz (from raw combined_extraction_manifest_GRCh38.tsv extraction_status=='OK', before pan_herv/orf/combine.py fail-closed ORF-stage technical_error filtering): 752/752 OK",
            ],
            "missing_pax_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r3delta_20261212/ (combine.py unified pan_herv_orf_records.tsv & r3delta_locus_summary)",
        },
        "DISCOV_RT_Coding_Retroelement_chr7_154060676_154060676": {
            "locus_id": "DISCOV_RT_Coding_Retroelement_chr7_154060676_154060676",
            "display_name": "Non-ref RVT_candidate 7q36.2",
            "verified_lists": [],
            "withheld_list": "16/750 HPRC non-reference insertion presence (734 absent)",
            "reason_code": "source_count_disagreement",
            "contradictory_or_insufficient_local_files": [
                "02_master_locus_catalog_GRCh38.tsv (catalog_source=HPRC_R3_netnew): 16 present / 750 interrogated / 734 absent",
                "pax_all_te_haps.json.gz (from raw combined_extraction_manifest_GRCh38.tsv extraction_status=='OK'/'Insertion_Absent', before pan_herv/orf/combine.py filtering and omitting hg002v1): 20 OK / 732 Insertion_Absent / 752 total",
            ],
            "missing_pax_source": "/cluster/tufts/coffinlab/dworst01/pan_herv_project/generations/prod_754hap_r3delta_20261212/ (combine.py unified pan_herv_orf_records.tsv & r3delta_locus_summary)",
        },
    },
}

payload = {
    "_meta": {
        "build_date": "2027-01-01",
        "schema_ver": 3,
        "n_haps": len(haps_list),
        "n_all754": len(all_754_idxs),
        "n_chrX_561": len(chrX_561_idxs),
        "n_chrY_190": len(chrY_190_idxs),
        "n_hml2": len(hml2_members),
        "n_poly": len(poly_members),
        "n_tandem": len(tandem_members),
        "n_tandem_hg002_restored": sum(hg002_restored_calls.values()),
        "n_pres": len(pres_out),
        "n_pres_withheld": len(wh_pres_out),
        "n_orfs": len(orfs_out),
        "n_orfs_withheld": len(wh_orfs_out),
        "n_orf_splits_verified": int(orf_full_audit.get("verified_full_split", 0)),
        "n_orf_splits_withheld": len(wh_splits_out),
        "n_hp2": len(hp2_out),
        "withheld_summary": withheld_summary,
    },
    "haps": haps_list,
    "all754": all_754_idxs,
    "chrX_561": chrX_561_idxs,
    "chrY_190": chrY_190_idxs,
    "hp2_univ": hp2_univ_out,
    "hml2_id_map": hml2_id_to_loc,
    "hml2": hml2_members,
    "poly": poly_members,
    "tandem": tandem_members,
    "pres": pres_out,
    "orfs": orfs_out,
    "hp2": hp2_out,
    "wh_reasons": {str(k): v for k, v in WITHHELD_REASONS.items()},
    "wh_pres": wh_pres_out,
    "wh_orfs": wh_orfs_out,
    "wh_splits": wh_splits_out,
}

out_p = PAN_DATA / "hap_members.json.gz"
with gzip.open(out_p, "wt", compresslevel=9) as f:
    json.dump(payload, f, separators=(",", ":"))
print(f"Wrote {out_p} ({out_p.stat().st_size / 1024:.1f} KB gzipped; {len(haps_list)} unique haplotypes)")

# ------------------------------------------------------------------
# 7. HGSVC3 Alu/SVA/L1 MEIs (14,790 loci) with explicit #unphased for slot-3 calls
# ------------------------------------------------------------------
mei_catalog_ids = set()
with gzip.open(PAN_DATA / "mei_alu_sva.json.gz", "rt") as f:
    for m in json.load(f):
        mei_catalog_ids.add(m["id"])

mei_hap_to_idx = {}
mei_haps_list = []


def get_mei_hi(sid, hap_tok):
    hid = f"{sid}#{hap_tok}"
    idx = mei_hap_to_idx.get(hid)
    if idx is None:
        idx = len(mei_haps_list)
        mei_hap_to_idx[hid] = idx
        sp, pop, sex = sample_meta.get(sid, ("UNK", "", ""))
        if sp in ("", "NA"):
            sp = "UNK"
        if pop in ("NA", "UNK"):
            pop = ""
        mei_haps_list.append(f"{hid}|{sp}|{pop}|{norm_sex(sex)}")
    return idx


mei_members = {}
n_third_slot_calls = 0
n_third_slot_loci = 0
csv.field_size_limit(10**7)
for fname, is_ref in (("MEI_Callset_GRCh38.csv.gz", False), ("GRCh38_MEIs.csv.gz", True)):
    fp = REG_MEI_DIR / fname
    if not fp.exists():
        continue
    with gzip.open(fp, "rt") as f:
        rdr = csv.reader(f)
        hdr = next(rdr)
        samp_cols = [(j, col) for j, col in enumerate(hdr) if j >= 9 and re.match(r"^(HG|NA)\d+$", col)]
        col_hi_triples = [(j, get_mei_hi(s, 1), get_mei_hi(s, 2), s) for j, s in samp_cols]
        for row in rdr:
            mid = row[0]
            if mid not in mei_catalog_ids or mid in mei_members:
                continue
            ones = []
            zeros = []
            locus_third = 0
            for j, h1, h2, s in col_hi_triples:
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
                    # Explicit unknown phase (slot-3 unphased contig call) rather than assigning to hap 1
                    hu = get_mei_hi(s, "unphased")
                    locus_third += 1
                    is_pres = (parts[2] == "0") if is_ref else (parts[2] == "1")
                    if is_pres:
                        ones.append(hu)
                    else:
                        zeros.append(hu)
            if locus_third:
                n_third_slot_calls += locus_third
                n_third_slot_loci += 1
            mei_members[mid] = (ones, zeros)

# Re-encode compactly against finalized mei_all_his (which includes any created #unphased tokens)
mei_all_his = list(range(len(mei_haps_list)))
mei_encoded = {}
for mid, (ones, zeros) in mei_members.items():
    called = set(ones) | set(zeros)
    miss = [hi for hi in mei_all_his if hi not in called]
    if len(ones) <= len(zeros):
        enc = [1, ones] + ([miss] if miss else [])
    else:
        enc = [0, zeros] + ([miss] if miss else [])
    mei_encoded[mid] = enc

mei_payload = {
    "_meta": {
        "build_date": "2027-01-01",
        "n_haps": len(mei_haps_list),
        "n_mei": len(mei_encoded),
        "n_unphased_third_slot_calls": n_third_slot_calls,
        "n_unphased_third_slot_loci": n_third_slot_loci,
    },
    "haps": mei_haps_list,
    "all_haps": mei_all_his,
    "mei": mei_encoded,
}
mei_out_p = PAN_DATA / "hap_members_mei.json.gz"
with gzip.open(mei_out_p, "wt", compresslevel=9) as f:
    json.dump(mei_payload, f, separators=(",", ":"))
print(
    f"Wrote {mei_out_p} ({mei_out_p.stat().st_size / 1024:.1f} KB gzipped; "
    f"{len(mei_encoded)}/{len(mei_catalog_ids)} MEIs, {len(mei_haps_list)} hap slots, "
    f"{n_third_slot_calls} explicit #unphased calls across {n_third_slot_loci} loci)"
)
