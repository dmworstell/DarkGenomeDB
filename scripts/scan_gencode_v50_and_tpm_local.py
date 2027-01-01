#!/usr/bin/env python3
"""
Local scan across ALL 9,941 GRCh38 catalog TEs (HERV proviruses, fragments,
solo-LTRs, LINE-1s, Alus, SVAs, tandem HERV arrays):
  1. Intersect against ALL ~380k GENCODE v50 transcripts to separate:
       - HOST_PC_EXONIZED (genuine host protein-coding gene exonization)
       - HOST_LNCRNA_EXONIZED (genuine host lncRNA / pseudogene exonization)
       - SELF_ANNOTATED_TE_TX (GENCODE annotation OF the TE/provirus itself)
       - HOST_INTRONIC (intronic sense / antisense without exonization)
  2. Bind each TE to its OWN source feature in the 111-group recount3 GTEx v8 +
     TCGA TPM atlas (hml2_1259_full_111grp + features_{ltr,line,sine,sva,genes})
     using:
       - Exact 3-segment piecewise-linear uint16 TPM decoder identical to
         docs/js/expr.js::decodeU16Tpm (NOT exponential!)
       - Deterministic class/family/interval identity binding (NEVER max(TPM)
         over overlapping repeats, so an embedded SVA/Alu/LINE cannot hijack
         a parent HERV!)
       - Full source-feature provenance (fid, fname, fc, fs, fe, ffam, unit)
       - Exact peak GTEx somatic tissue name verified against g/*.bin.gz
       - Separate ov_rep list for high-expression nested/overlapping non-parent
         repeats (presented separately, never replacing the parent signal).
"""
import argparse
import bisect
import csv
import gzip
import json
import re
import struct
from collections import Counter, defaultdict
from pathlib import Path

PAN_DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data")
MECH_DIR = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/mech_work")
GENCODE_GTF = Path("/Users/Daniel/Documents/HML-2 manuscript work/HML2_ProjectResources/data/ref/gencode/v50/gencode.v50.primary_assembly.annotation.gtf.gz")

SELF_ERV_NAME_RE = re.compile(
    r"^(ERV[A-Z0-9_-]*|HERV[A-Z0-9_-]*|PCAT14|ESRG|SCHLAP1|LINC-ROR|HPAT\d+|ROOR|LTR\d+[A-Z0-9_-]*|RTL\d+|PEG10|PNMA\d+|NYNRIN|LDOC1)$",
    re.I,
)


def decode_u16_tpm(u):
    """Exact 3-segment piecewise-linear decoder matching docs/js/expr.js::decodeU16Tpm."""
    if not u or u <= 0:
        return 0.0
    if u <= 10000:
        return u / 100.0
    if u <= 55000:
        return 100.0 + (u - 10000) / 10.0
    return 4600.0 + (u - 55000)


def target_allowed_classes(x):
    kind = x.get("kind") or ""
    cls = x.get("cls") or ""
    et = x.get("et") or ""
    if et == "empty_site" or (x["e"] - x["s"]) <= 5:
        return set()
    if kind in ("hml2", "sololtr", "tandem_herv"):
        return {"LTR"}
    if cls in ("HERV_Retroviridae", "Other_LTR_Retroelement"):
        return {"LTR"}
    if cls == "LTR_Retrotransposon_Metaviridae":
        return {"GENE", "LTR"} if et == "host_gene" else {"LTR"}
    if cls == "NonLTR_Retrotransposon_LINE1":
        return {"GENE", "LINE"} if et == "host_gene" else {"LINE"}
    if kind == "mei" and cls == "Alu":
        return {"SINE"}
    if kind == "mei" and cls == "SVA":
        return {"Retroposon"}
    if cls == "Other_Retrotransposon":
        return {"LTR", "LINE", "SINE", "Retroposon", "PLE"}
    return {"LTR", "LINE", "SINE", "Retroposon", "PLE"}


def family_token_match(x, fname, ffam, fsub):
    """Return 2 for strong subfamily/prefix match, 1 for family match, 0 otherwise."""
    want_tokens = set()
    for field in (x.get("sub") or "", x.get("fam") or "", x.get("loc") or ""):
        for tok in re.split(r"[^A-Za-z0-9]+", field.upper()):
            if len(tok) >= 3 and tok not in ("INT", "HERV", "LINE", "NONREF", "CURATED", "GEVE", "THE"):
                want_tokens.add(tok)
    if (x.get("kind") == "hml2") or ("HML-2" in (x.get("sub") or "").upper()):
        want_tokens.update({"HERVK", "LTR5", "LTR5HS", "LTR5A", "LTR5B", "HML2"})
    hay = f"{fname} {ffam} {fsub}".upper()
    fn_prefix = fname.split("__", 1)[0].upper().replace("-INT", "").replace("_", "")
    for tok in want_tokens:
        if fn_prefix and (tok == fn_prefix or fn_prefix.startswith(tok) or tok.startswith(fn_prefix)):
            return 2
    for tok in want_tokens:
        if tok in hay:
            return 1
    return 0


def bind_candidate_rank(x, cand):
    """
    Deterministic identity-only binding rank (TPM is NEVER used to pick the source feature!).
    Returns None if candidate is not eligible to represent target x.
    """
    allowed = target_allowed_classes(x)
    top_cls = cand["top_cls"]
    if top_cls not in allowed:
        return None

    ts, te = x["s"], x["e"]
    fs, fe = cand["fs"], cand["fe"]
    ov = min(te, fe) - max(ts, fs)
    if ov <= 0:
        return None
    t_len = max(1, te - ts)
    f_len = max(1, fe - fs)
    cov_t = ov / t_len
    cov_f = ov / f_len
    jacc = ov / max(1, max(te, fe) - min(ts, fs))

    kind = x.get("kind") or ""
    et = x.get("et") or ""

    if top_cls == "GENE":
        # Domesticated host_gene targets (e.g. CURATED_RTL1 -> ENSG00000254656) require tight span identity
        if et != "host_gene" or jacc < 0.65:
            return None
    elif kind == "tandem_herv":
        # Multi-unit tandem array: require repeat unit contained in array covering a substantial share
        if cov_f < 0.70 or cov_t < 0.15:
            return None
    else:
        # Standard TE locus: require genuine reciprocal interval identity so a tiny nested repeat
        # (e.g. 88 bp SVA inside 9.6 kb HML-2, or 1 kb LTR13 inside 5.8 kb HML-2) can NEVER bind!
        if not ((cov_t >= 0.35 and cov_f >= 0.35) or (cov_f >= 0.80 and cov_t >= 0.45)):
            return None

    is_hml2_target = (kind == "hml2") or ("HML-2" in (x.get("sub") or "").upper())
    is_hml2_src = 1 if (is_hml2_target and cand["src"] == "hml2_1259") else 0
    prefer_te = 1 if (et != "host_gene" and top_cls != "GENE") else (1 if (et == "host_gene" and top_cls == "GENE") else 0)
    fam_match = family_token_match(x, cand["fname"], cand["ffam"], cand["fsub"])
    st_x = x.get("st") or ""
    st_f = cand.get("fst") or ""
    strand_ok = 1 if (st_x in ("+", "-") and st_f in ("+", "-") and st_x == st_f) else 0

    # Purely identity-based tuple: NEVER uses TPM!
    return (is_hml2_src, prefer_te, fam_match, strand_ok, round(jacc, 4), round(min(cov_t, cov_f), 4), ov, -cand["fid"])


def run_gencode_v50_scan(targets, by_chr, chr_starts):
    def find_ov(c, a, b):
        arr = by_chr.get(c)
        if not arr:
            return []
        i0 = bisect.bisect_left(chr_starts[c], a - 45000)
        out = []
        for i in range(max(0, i0), len(arr)):
            x = arr[i]
            if x["s"] > b:
                break
            if x["e"] >= a and x["s"] <= b:
                out.append(x)
        return out

    re_gid = re.compile(r'gene_id "([^"]+)"')
    re_gn = re.compile(r'gene_name "([^"]+)"')
    re_gt = re.compile(r'gene_type "([^"]+)"')
    re_tid = re.compile(r'transcript_id "([^"]+)"')
    re_tn = re.compile(r'transcript_name "([^"]+)"')

    genes_by_chr = defaultdict(list)
    tx_ex_bp = defaultdict(int)
    tx_n_ex = defaultdict(int)
    tx_bounds = {}
    tx_cds = {}
    tx_info = {}
    gene_max_ex = defaultdict(int)
    gene_spans = {}
    raw_hits = []

    print("Parsing GENCODE v50 GTF...", flush=True)
    with gzip.open(GENCODE_GTF, "rt") as f:
        for ln in f:
            if not ln or ln[0] == "#":
                continue
            p = ln.split("\t", 9)
            if len(p) < 9:
                continue
            feat = p[2]
            if feat not in ("gene", "exon", "CDS"):
                continue
            c = p[0]
            if c not in by_chr:
                continue
            s, e, st, attr = int(p[3]), int(p[4]), p[6], p[8]
            if feat == "gene":
                m_id = re_gid.search(attr)
                m_gn = re_gn.search(attr)
                m_gt = re_gt.search(attr)
                if m_id and m_gn:
                    gid = m_id.group(1).split(".")[0]
                    gene_spans[gid] = [c, s, e, st, m_gn.group(1), m_gt.group(1) if m_gt else "gene"]
            elif feat == "exon":
                m_tid = re_tid.search(attr)
                if not m_tid:
                    continue
                tid = m_tid.group(1).split(".")[0]
                elen = e - s + 1
                tx_ex_bp[tid] += elen
                tx_n_ex[tid] += 1
                b = tx_bounds.get(tid)
                if b is None:
                    tx_bounds[tid] = [s, e]
                else:
                    if s < b[0]:
                        b[0] = s
                    if e > b[1]:
                        b[1] = e
                if tid not in tx_info:
                    m_gid = re_gid.search(attr)
                    m_gn = re_gn.search(attr)
                    m_gt = re_gt.search(attr)
                    m_tn = re_tn.search(attr)
                    gid = m_gid.group(1).split(".")[0] if m_gid else ""
                    tx_info[tid] = (
                        c,
                        st,
                        m_gn.group(1) if m_gn else gid,
                        m_gt.group(1) if m_gt else "",
                        m_tn.group(1) if m_tn else tid,
                        gid,
                    )
                for x in find_ov(c, s, e):
                    ov = min(x["e"], e) - max(x["s"], s) + 1
                    if ov >= 15:
                        raw_hits.append((tid, x["id"], s, e, ov))
            elif feat == "CDS":
                m_tid = re_tid.search(attr)
                if not m_tid:
                    continue
                tid = m_tid.group(1).split(".")[0]
                cb = tx_cds.get(tid)
                if cb is None:
                    tx_cds[tid] = [s, e]
                else:
                    if s < cb[0]:
                        cb[0] = s
                    if e > cb[1]:
                        cb[1] = e

    for tid, ebp in tx_ex_bp.items():
        gid = tx_info[tid][5]
        if ebp > gene_max_ex[gid]:
            gene_max_ex[gid] = ebp

    for gid, (c, s, e, st, sym, bt) in gene_spans.items():
        genes_by_chr[c].append((s, e, st, sym, bt, gene_max_ex.get(gid, 0), gid))
    for c in genes_by_chr:
        genes_by_chr[c].sort(key=lambda x: x[0])
    g_starts = {c: [x[0] for x in arr] for c, arr in genes_by_chr.items()}

    per_te_tx = defaultdict(lambda: defaultdict(lambda: [0, False, False, False, 0]))
    for tid, te_id, es, ee, ov in raw_hits:
        c, st, gname, gtype, tname, gid = tx_info[tid]
        bmin, bmax = tx_bounds[tid]
        is_first = (es == bmin) if st == "+" else (ee == bmax)
        is_last = (ee == bmax) if st == "+" else (es == bmin)
        cb = tx_cds.get(tid)
        tx_x = targets[te_id]
        ov_cds = bool(cb and min(tx_x["e"], ee, cb[1]) >= max(tx_x["s"], es, cb[0]))
        acc = per_te_tx[te_id][tid]
        acc[0] += ov
        if is_first:
            acc[1] = True
        if is_last:
            acc[2] = True
        if ov_cds:
            acc[3] = True
        acc[4] += 1

    gc50_res = {}
    cnt_pc = cnt_nc = cnt_self = cnt_intron = 0
    for te_id, x in targets.items():
        c, s, e, st = x["c"], x["s"], x["e"], x["st"]
        te_len = e - s
        host_pc, host_nc, self_tx = {}, {}, {}

        for tid, (ov_bp, is_first, is_last, ov_cds, n_ov) in per_te_tx.get(te_id, {}).items():
            _, tst, gname, gtype, tname, gid = tx_info[tid]
            tot_ex = max(1, tx_ex_bp[tid])
            nex = tx_n_ex[tid]
            non_te = max(0, tot_ex - ov_bp)
            te_frac = ov_bp / tot_ex
            orient = ("sense" if tst == st else "antisense") if st in ("+", "-") else tst
            gspan = gene_spans.get(gid)
            gspan_bp = (gspan[2] - gspan[1]) if gspan else tot_ex

            is_erv_sym = bool(SELF_ERV_NAME_RE.match(gname))
            is_ensg_self = gname.startswith("ENSG") and (
                (gspan_bp <= max(te_len * 2.2, 16000) and te_frac >= 0.25) or (nex <= 2 and te_frac >= 0.30)
            )
            is_self = (
                is_erv_sym
                or is_ensg_self
                or (te_frac >= 0.50)
                or (non_te < 200)
                or (nex == 1 and (te_frac >= 0.25 or gtype == "TEC"))
            )
            if nex == 1:
                role = "single_exon"
            elif ov_cds:
                role = "CDS"
            elif is_first:
                role = "alt_TSS"
            elif is_last:
                role = "alt_TES"
            else:
                role = "internal_exon"

            rec = {"g": gname, "gt": gtype, "tx": tname, "o": orient, "r": role, "tf": round(te_frac, 2), "nt": non_te, "nex": nex}
            if is_self:
                prev = self_tx.get(gname)
                if prev is None or te_frac > prev["tf"]:
                    self_tx[gname] = rec
            elif gtype == "protein_coding":
                prev = host_pc.get(gname)
                prio = {"CDS": 4, "alt_TSS": 3, "internal_exon": 2, "alt_TES": 1, "single_exon": 0}
                if prev is None or prio.get(role, 0) > prio.get(prev["r"], 0):
                    host_pc[gname] = rec
            else:
                prev = host_nc.get(gname)
                prio = {"alt_TSS": 3, "internal_exon": 2, "alt_TES": 1, "single_exon": 0}
                if prev is None or prio.get(role, 0) > prio.get(prev["r"], 0):
                    host_nc[gname] = rec

        for sg in list(self_tx.keys()):
            if sg.startswith("ENSG") or SELF_ERV_NAME_RE.match(sg):
                host_pc.pop(sg, None)
                host_nc.pop(sg, None)

        host_intron = None
        arr = genes_by_chr.get(c)
        if arr:
            i0 = bisect.bisect_left(g_starts[c], s - 2_500_000)
            cand = []
            for i in range(max(0, i0), len(arr)):
                gs, ge, gst, sym, bt, max_ex, gid = arr[i]
                if gs > e:
                    break
                if ge >= s and gs <= e:
                    if sym in self_tx:
                        continue
                    if SELF_ERV_NAME_RE.match(sym) and (ge - gs) <= te_len * 2.5:
                        continue
                    if (ge - gs) <= te_len * 1.35 and sym.startswith("ENSG"):
                        continue
                    is_pc = 1 if bt == "protein_coding" else 0
                    full_in = 1 if (gs <= s and ge >= e) else 0
                    ov = min(ge, e) - max(gs, s)
                    cand.append((is_pc, full_in, ov, sym, bt, "sense" if gst == st else ("antisense" if st in ("+", "-") else gst)))
            if cand:
                cand.sort(reverse=True)
                _, full_in, _, sym, bt, orient = cand[0]
                host_intron = {"g": sym, "bt": bt, "o": orient, "in": bool(full_in)}

        if host_pc:
            cnt_pc += 1
        if host_nc:
            cnt_nc += 1
        if self_tx:
            cnt_self += 1
        if host_intron:
            cnt_intron += 1
        gc50_res[te_id] = {
            "pc": list(host_pc.values())[:4],
            "nc": list(host_nc.values())[:4],
            "self": list(self_tx.values())[:3],
            "host": host_intron,
        }

    print(
        f"GENCODE v50 scan across {len(targets)} GRCh38 TEs: "
        f"host_pc={cnt_pc}, host_nc={cnt_nc}, self={cnt_self}, host_intron={cnt_intron}",
        flush=True,
    )
    return gc50_res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reuse-gc50", action="store_true", help="Reuse cached gc50 dict from existing local_gc50_and_tpm_9676.json.gz")
    args = ap.parse_args()

    targets = {}
    by_chr = defaultdict(list)
    with open(MECH_DIR / "all_grch38_te_targets.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            r["s"], r["e"] = int(r["s"]), int(r["e"])
            targets[r["id"]] = r
            by_chr[r["c"]].append(r)
    for c in by_chr:
        by_chr[c].sort(key=lambda x: x["s"])
    chr_starts = {c: [x["s"] for x in arr] for c, arr in by_chr.items()}

    def find_ov(c, a, b):
        arr = by_chr.get(c)
        if not arr:
            return []
        i0 = bisect.bisect_left(chr_starts[c], a - 60000)
        out = []
        for i in range(max(0, i0), len(arr)):
            x = arr[i]
            if x["s"] > b:
                break
            if x["e"] >= a and x["s"] <= b:
                out.append(x)
        return out

    out_p = MECH_DIR / "local_gc50_and_tpm_9676.json.gz"
    if args.reuse_gc50 and out_p.exists():
        print("Reusing cached GENCODE v50 exonization table from", out_p, flush=True)
        gc50_res = json.loads(gzip.decompress(out_p.read_bytes()))["gc50"]
    else:
        gc50_res = run_gencode_v50_scan(targets, by_chr, chr_starts)

    # ------------------------------------------------------------------
    # 2. Identity-bound 111-group recount3 TPM extraction (exact decoder!)
    # ------------------------------------------------------------------
    groups_meta = json.loads((PAN_DATA / "expr/groups_111.json").read_text())["groups"]
    vocab = json.loads((PAN_DATA / "expr/vocab.json").read_text())
    chroms_v = vocab["chrom"]
    top_cls_v = vocab["top_class"]
    fam_v = vocab["family"]
    subfam_v = vocab["subfamily"]
    tiers_v = vocab["tier"]

    g_tum_ids = [g["id"] for g in groups_meta if g["source"] == "tcga_tumor" and not g.get("exclude_from_default_cs_tier")]
    g_som_ids = [g["id"] for g in groups_meta if g["source"] == "gtex" and g.get("category") == "somatic"]
    g_tes_id = next((g["id"] for g in groups_meta if g["code"] == "GTEX::Testis"), -1)
    g_pit_id = next((g["id"] for g in groups_meta if g["code"] == "GTEX::Pituitary"), -1)

    best_bound = {}  # tid -> (rank_tuple, cand_dict)
    ov_repeats = defaultdict(list)  # tid -> list of overlapping non-GENE repeat cand_dicts

    def consider_cand(x, cand):
        tid = x["id"]
        rk = bind_candidate_rank(x, cand)
        if rk is not None:
            prev = best_bound.get(tid)
            if prev is None or rk > prev[0]:
                best_bound[tid] = (rk, cand)
        # Also collect overlapping TE repeats (for separate ov_rep display if NOT chosen as parent)
        if cand["top_cls"] != "GENE":
            ov = min(x["e"], cand["fe"]) - max(x["s"], cand["fs"])
            if ov >= 50 and max(cand["tum"], cand["som"], cand["tes"], cand["pit"]) >= 0.5:
                ov_repeats[tid].append((ov, cand))

    # 2a. HML-2 1,259 full 111-group table (exact floats + exact somatic tissue name!)
    h111 = json.loads(gzip.decompress((PAN_DATA / "expr/hml2_1259_full_111grp.json.gz").read_bytes()))
    for loc in h111["loci"]:
        c, ls, le = loc["chrom"], int(loc["start"]), int(loc["end"])
        med = loc.get("med") or []
        if not med:
            continue
        ov_hits = find_ov(c, ls, le)
        if not ov_hits:
            continue
        mx_tum, top_tc = 0.0, ""
        for gid in g_tum_ids:
            if gid < len(med) and med[gid] > mx_tum:
                mx_tum = med[gid]
                top_tc = groups_meta[gid]["project"]
        mx_som, top_som = 0.0, ""
        for gid in g_som_ids:
            if gid < len(med) and med[gid] > mx_som:
                mx_som = med[gid]
                top_som = groups_meta[gid]["label"]
        tes = med[g_tes_id] if 0 <= g_tes_id < len(med) else 0.0
        pit = med[g_pit_id] if 0 <= g_pit_id < len(med) else 0.0
        cand = {
            "src": "hml2_1259",
            "fid": int(loc["f_id"]),
            "fname": loc["id"],
            "fc": c,
            "fs": ls,
            "fe": le,
            "fst": loc.get("strand") or "",
            "top_cls": "LTR",
            "ffam": "LTR/ERVK",
            "fsub": loc.get("sub") or "HML-2",
            "tum": round(mx_tum, 2),
            "tc": top_tc if mx_tum > 0 else "",
            "som": round(mx_som, 2),
            "ts": top_som if mx_som > 0 else "",
            "tes": round(tes, 2),
            "pit": round(pit, 2),
            "tier": loc.get("tier") or "",
            "u_som": None,
        }
        for x in ov_hits:
            consider_cand(x, cand)

    # 2b. Sharded features (LTR, LINE, SINE, SVA/PLE, plus GENES strictly for domesticated host_gene targets!)
    shard_files = (
        sorted((PAN_DATA / "expr").glob("features_ltr_*.json.gz"))
        + sorted((PAN_DATA / "expr").glob("features_line_*.json.gz"))
        + sorted((PAN_DATA / "expr").glob("features_sine_*.json.gz"))
        + [PAN_DATA / "expr/features_sva_ple.json.gz", PAN_DATA / "expr/features_genes.json.gz"]
    )
    for sf in shard_files:
        if not sf.exists():
            continue
        arr = json.loads(gzip.decompress(sf.read_bytes()))
        for r in arr:
            if len(r) < 24:
                continue
            c = chroms_v[r[3]] if isinstance(r[3], int) else r[3]
            if c not in by_chr:
                continue
            ls, le = int(r[4]), int(r[5])
            ov_hits = find_ov(c, ls, le)
            if not ov_hits:
                continue
            top_cls = top_cls_v[r[8]] if (isinstance(r[8], int) and 0 <= r[8] < len(top_cls_v)) else str(r[8])
            ffam = fam_v[r[9]] if (isinstance(r[9], int) and 0 <= r[9] < len(fam_v)) else str(r[9])
            fsub = subfam_v[r[11]] if (isinstance(r[11], int) and 0 <= r[11] < len(subfam_v)) else ""
            mx_tum = decode_u16_tpm(r[18])
            mx_som = decode_u16_tpm(r[20])
            tes = decode_u16_tpm(r[22])
            pit = decode_u16_tpm(r[23])
            tg_idx = r[17]
            top_tc = groups_meta[tg_idx]["project"] if (isinstance(tg_idx, int) and 0 <= tg_idx < len(groups_meta) and mx_tum > 0) else ""
            tier = tiers_v[r[16]] if (isinstance(r[16], int) and 0 <= r[16] < len(tiers_v)) else ""
            fst = "+" if r[6] == 1 else ("-" if r[6] == 0 else "")
            cand = {
                "src": sf.name,
                "fid": int(r[0]),
                "fname": r[2],
                "fc": c,
                "fs": ls,
                "fe": le,
                "fst": fst,
                "top_cls": top_cls,
                "ffam": ffam,
                "fsub": fsub,
                "tum": round(mx_tum, 2),
                "tc": top_tc,
                "som": round(mx_som, 2),
                "ts": "",
                "tes": round(tes, 2),
                "pit": round(pit, 2),
                "tier": tier,
                "u_som": int(r[20]),
            }
            for x in ov_hits:
                consider_cand(x, cand)

    # 2c. Lookup exact peak GTEx somatic tissue name `ts` from g/*.bin.gz AND cross-verify uint16 parity!
    need_som_fids = {c["fid"] for _, c in best_bound.values() if c["som"] > 0 and not c["ts"]}
    if need_som_fids:
        som_peak = {fid: (-1, "") for fid in need_som_fids}
        g_dir = PAN_DATA / "expr/g"
        for gid in g_som_ids:
            bp = g_dir / f"{gid:03d}.bin.gz"
            if not bp.exists():
                continue
            buf = gzip.decompress(bp.read_bytes())
            lbl = groups_meta[gid]["label"]
            n_u16 = len(buf) // 2
            for fid in need_som_fids:
                if fid < n_u16:
                    u = struct.unpack_from("<H", buf, fid * 2)[0]
                    if u > som_peak[fid][0]:
                        som_peak[fid] = (u, lbl)
        n_bin_checked = 0
        n_bin_mismatch = 0
        for _, c in best_bound.values():
            if c["fid"] in som_peak:
                u_got, lbl = som_peak[c["fid"]]
                if u_got > 0:
                    c["ts"] = lbl
                if c["u_som"] is not None:
                    n_bin_checked += 1
                    if u_got != c["u_som"]:
                        n_bin_mismatch += 1
        print(f"Verified g/*.bin.gz peak somatic tissue for {n_bin_checked} bound features (uint16 mismatches={n_bin_mismatch})", flush=True)
        assert n_bin_mismatch == 0, f"Binary uint16 mismatch between features_* and g/*.bin.gz: {n_bin_mismatch}"

    # 2d. Assemble final tpm_by_id & separate ov_rep_by_id
    tpm_by_id = {}
    ov_rep_by_id = {}
    for tid, (_, c) in best_bound.items():
        tpm_by_id[tid] = {
            "fid": c["fid"],
            "fname": c["fname"],
            "fc": c["fc"],
            "fs": c["fs"],
            "fe": c["fe"],
            "ffam": c["ffam"],
            "unit": "TPM",
            "tum": c["tum"],
            "tc": c["tc"],
            "som": c["som"],
            "ts": c["ts"],
            "tes": c["tes"],
            "pit": c["pit"],
            "tier": c["tier"],
        }

    for tid, items in ov_repeats.items():
        bound_fid = best_bound[tid][1]["fid"] if tid in best_bound else -1
        # Keep distinct non-parent overlapping TE repeats (never duplicate bound parent!)
        seen_fids = {bound_fid}
        extras = []
        for ov_bp, c in sorted(items, key=lambda kv: -max(kv[1]["tum"], kv[1]["som"], kv[1]["tes"], kv[1]["pit"])):
            if c["fid"] in seen_fids:
                continue
            seen_fids.add(c["fid"])
            extras.append(
                {
                    "fid": c["fid"],
                    "fname": c["fname"],
                    "fam": c["ffam"],
                    "fs": c["fs"],
                    "fe": c["fe"],
                    "ov": ov_bp,
                    "tum": c["tum"],
                    "tc": c["tc"],
                    "som": c["som"],
                    "tes": c["tes"],
                    "pit": c["pit"],
                    "unit": "TPM",
                }
            )
            if len(extras) >= 2:
                break
        if extras:
            ov_rep_by_id[tid] = extras

    # Self-checks on audited examples!
    h9 = tpm_by_id["HERV9N_19q13.11"]
    assert h9["fid"] == 172511 and h9["tum"] == 1.02 and h9["tc"] == "ESCA" and h9["som"] == 1.65, f"HERV9N_19q13.11 bad: {h9}"
    e3 = tpm_by_id["CURATED_ERV3-1"]
    assert e3["fid"] == 278414 and e3["tum"] == 10.13 and e3["tc"] == "ACC" and e3["som"] == 30.07, f"CURATED_ERV3-1 bad: {e3}"
    k6 = tpm_by_id["GEVE_HML-2_chr6_77717861"]
    assert k6["fid"] == 265422 and k6["tum"] == 1.49 and k6["tc"] == "TGCT", f"HML-2 6q14.1 bad: {k6}"
    assert any("SVA_F" in o["fname"] and o["tum"] == 25.86 for o in ov_rep_by_id.get("GEVE_HML-2_chr6_77717861", [])), "6q14.1 nested SVA_F should be separated in ov_rep"
    k19 = tpm_by_id["GEVE_HML-2_chr19_53359343"]
    assert k19["fid"] == 175459 and k19["som"] == 0.90 and k19["tum"] == 0.10, f"HML-2 19q13.42 bad: {k19}"
    rtl = tpm_by_id["CURATED_RTL1"]
    assert rtl["fid"] == 20859 and "L1ME3G" not in rtl["fname"], f"CURATED_RTL1 bad: {rtl}"

    print(
        f"Identity-bound 111-group recount3 TPM for {len(tpm_by_id)} / {len(targets)} GRCh38 TEs "
        f"(separate overlapping nested repeats recorded for {len(ov_rep_by_id)} loci)!",
        flush=True,
    )
    print("  Verified HERV9N_19q13.11:", h9)
    print("  Verified CURATED_ERV3-1 :", e3)
    print("  Verified HML-2 6q14.1   :", k6, "ov_rep=", ov_rep_by_id.get("GEVE_HML-2_chr6_77717861"))
    print("  Verified HML-2 19q13.42 :", k19, "ov_rep=", ov_rep_by_id.get("GEVE_HML-2_chr19_53359343"))
    print("  Verified CURATED_RTL1   :", rtl, "ov_rep=", ov_rep_by_id.get("CURATED_RTL1"))

    with gzip.open(out_p, "wt", compresslevel=6) as f:
        json.dump({"gc50": gc50_res, "tpm": tpm_by_id, "ov_rep": ov_rep_by_id}, f, separators=(",", ":"))
    print(f"Wrote {out_p} ({out_p.stat().st_size / 1024:.1f} KB)", flush=True)


if __name__ == "__main__":
    main()
