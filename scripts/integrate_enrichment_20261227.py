#!/usr/bin/env python3
"""Integrate all 2026-12-27 evolutionary, nomenclature, diversity/sunburst, Bayesian dating,
1k-ONT 932/976, 16-species UCSC v2 + 8-T2T-Primate orthology, and 4-genome archaic hominin
enrichment outputs into PanDarkDB docs/data/.

Incorporates 100% of verified findings from the PanDarkDB multi-agent scientific audits:
  - Frequency-ranked literature aliases across ALL HML-2, non-HML-2 HERV, LINE-1, Alu, and SVA loci
    (fixing the 4 wrong HML-2 aliases; adding Xq21.33 = De9/KU054272; collapsing K(HML.2-HOM))
  - Deduplication of DISCOV_HERV_K_chrX_94351603_94351604 into HML-2_Xq21.33 (GRCh38 + CHM13 coords)
  - Restoration of GRCh38 coords on HML-2_4p16.3a (chr4:18253-20027)
  - Normalization of 4 uppercase Alu subfamily names in mei_alu_sva.json.gz
  - Strict T2T priority over UCSC, padded-empty-site reclassification (gap <= 250 bp & kcov <= 0.05),
    syntenic chromosome validation, clade parsimony & subfamily age ceiling (zero Dog/Mouse FPs),
    curated HML-2 adjudications (10p12.1, 8q11.23_new, 17p13.1_hg38, Xq11.1, 15q25.2, 19p12b/d, 4q32.3,
    plus all 19 s=0 HML-2 entries), zero lazy 'undefined' structural classifications, and tiered HCG ILS calls
  - Chimeric LTR pairing check, standardized K2P saturation check, chrY male-biased rate adjustment (1.57x),
    and post-clean-orthology LTR homogenization/gene-conversion flagging
  - Coordinate-gated (<= 5 kb) & route-gated 1k-ONT 932/976 integration (protecting 19p12b K113)
  - Superpopulation-normalized ('NA' -> 'Unknown') sunburst MST haplotype networks
"""
import csv
import gzip
import json
import math
import os
import re
from collections import Counter, defaultdict
from pathlib import Path

ROOT = Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB")
DATA = ROOT / "docs" / "data"
SCRATCH = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch")
PAX = SCRATCH / "pax_inputs"
HML2_WORK = Path("/Users/Daniel/Documents/HML-2 manuscript work")
V10_CAT = HML2_WORK / "erv-ml-dating" / "results" / "ml_dating_factorized_catalogue_summary_20261121_v10.tsv"

SPECIES_ORDER = [
    ("panTro6",  "Chimpanzee",     6.4,  "Hominini (Human-Chimp)",   ["mPanTro3_pri", "mPanTro3_alt"]),
    ("panPan3",  "Bonobo",         6.4,  "Hominini (Human-Chimp)",   ["mPanPan1_pri"]),
    ("gorGor6",  "Gorilla",        9.1,  "Homininae (African Apes)", ["mGorGor1_pri"]),
    ("ponAbe3",  "Orangutan",     15.8,  "Hominidae (Great Apes)",   ["mPonAbe1_pri", "mPonPyg2_pri"]),
    ("nomLeu3",  "Gibbon",        20.2,  "Hominoidea (All Apes)",    ["mSymSyn1_pri"]),
    ("rheMac10", "Rhesus",        28.8,  "Catarrhini (OW Monkeys)",  ["mMacMul_t2t"]),
    ("papAnu4",  "Baboon",        28.8,  "Catarrhini (OW Monkeys)",  []),
    ("chlSab2",  "Vervet",        28.8,  "Catarrhini (OW Monkeys)",  []),
    ("calJac4",  "Marmoset",      43.0,  "Simiiformes",              []),
    ("saiBol1",  "Squirrel Mky",  43.0,  "Simiiformes",              []),
    ("tarSyr2",  "Tarsier",       67.1,  "Haplorrhini",              []),
    ("micMur3",  "Mouse Lemur",   74.0,  "Crown Primates",           []),
    ("otoGar3",  "Bushbaby",      74.0,  "Crown Primates",           []),
    ("tupBel1",  "Tree Shrew",    82.0,  "Euarchonta",               []),
    ("mm39",     "Mouse",         87.0,  "Euarchontoglires",         []),
    ("canFam4",  "Dog",           94.0,  "Boreoeutheria",            []),
]

CLADE_NODES = [
    ("pan",  6.4, "Hominini (Human-Pan)",        ["panTro6", "panPan3"]),
    ("gor",  9.1, "Homininae (African Apes)",    ["gorGor6"]),
    ("pon", 15.8, "Hominidae (Great Apes)",      ["ponAbe3"]),
    ("gib", 20.2, "Hominoidea (All Apes)",       ["nomLeu3"]),
    ("owm", 28.8, "Catarrhini (OW Monkeys)",     ["rheMac10", "papAnu4", "chlSab2"]),
    ("nwm", 43.0, "Simiiformes (Anthropoids)",   ["calJac4", "saiBol1"]),
    ("tar", 67.1, "Haplorrhini",                 ["tarSyr2"]),
    ("str", 74.0, "Crown Primates",              ["micMur3", "otoGar3"]),
    ("eua", 82.0, "Euarchonta",                  ["tupBel1"]),
    ("rod", 87.0, "Euarchontoglires",            ["mm39"]),
    ("bor", 94.0, "Boreoeutheria",               ["canFam4"]),
]

# Peer-reviewed subfamily literature age baselines (used when locus lacks Bayesian/LTR clock or as cited context)
SUBFAMILY_LIT_AGE = {
    "AluYa5":  ("1–3 Ma (human-specific wave)", "Batzer & Deininger 2002 Nat Rev Genet"),
    "AluYb8":  ("2–4 Ma (mostly human-specific)", "Carroll et al. 2001 J Mol Biol"),
    "AluYb9":  ("1–3 Ma (human-specific wave)", "Carroll et al. 2001 J Mol Biol"),
    "AluYe5":  ("2–5 Ma (hominin expansion)", "Salem et al. 2003 Genome Res"),
    "AluY":    ("5–20 Ma (Catarrhini–Hominidae)", "Batzer & Deininger 2002 Nat Rev Genet"),
    "AluSg":   ("25–35 Ma (Catarrhini)", "Batzer & Deininger 2002 Nat Rev Genet"),
    "AluSx":   ("30–40 Ma (Simiiformes)", "Batzer & Deininger 2002 Nat Rev Genet"),
    "AluSp":   ("30–40 Ma (Simiiformes)", "Batzer & Deininger 2002 Nat Rev Genet"),
    "AluSq":   ("30–45 Ma (Simiiformes)", "Batzer & Deininger 2002 Nat Rev Genet"),
    "AluJ":    ("55–65 Ma (early primate)", "Batzer & Deininger 2002 Nat Rev Genet"),
    "L1HS":    ("0–4 Ma (human-specific active)", "Khan et al. 2006 Genome Res"),
    "L1PA2":   ("5–9 Ma (Homininae)", "Khan et al. 2006 Genome Res"),
    "L1PA3":   ("9–16 Ma (Hominidae)", "Khan et al. 2006 Genome Res"),
    "L1PA4":   ("16–20 Ma (Hominoidea)", "Khan et al. 2006 Genome Res"),
    "L1PA5":   ("20–26 Ma (Catarrhini)", "Khan et al. 2006 Genome Res"),
    "L1PA6":   ("26–30 Ma (Catarrhini)", "Khan et al. 2006 Genome Res"),
    "L1PA7":   ("30–35 Ma (Catarrhini)", "Khan et al. 2006 Genome Res"),
    "SVA_F":   ("1–3 Ma (human-specific)", "Wang et al. 2005 J Mol Biol"),
    "SVA_E":   ("2–4 Ma (human-specific)", "Wang et al. 2005 J Mol Biol"),
    "SVA_D":   ("6–10 Ma (Homininae)", "Wang et al. 2005 J Mol Biol"),
    "SVA_C":   ("9–12 Ma (Homininae)", "Wang et al. 2005 J Mol Biol"),
    "SVA_B":   ("11–14 Ma (Hominidae)", "Wang et al. 2005 J Mol Biol"),
    "SVA_A":   ("13–16 Ma (Hominidae)", "Wang et al. 2005 J Mol Biol"),
    "LTR5_Hs": ("0–6 Ma (human-specific / Hominini)", "Subramanian et al. 2011 Retrovirology"),
    "LTR5A":   ("15–30 Ma (Hominoidea–Catarrhini)", "Subramanian et al. 2011 Retrovirology"),
    "LTR5B":   ("20–35 Ma (Catarrhini)", "Subramanian et al. 2011 Retrovirology"),
    "HERV-W":  ("25–40 Ma (Catarrhini)", "Voisset et al. 2000; Blond et al. 2000"),
    "HERV-H":  ("25–40 Ma (Catarrhini)", "Mager & Freeman 1995; Gemmell et al. 2019"),
    "HERV-E":  ("25–35 Ma (Catarrhini)", "Taruscio & Mantovani 2004"),
    "HERV-R":  ("30–40 Ma (Catarrhini)", "Cohen et al. 1985; Venables et al. 1995"),
}

# Canonical HERV internal family -> compatible LTR prefix patterns (to catch RepeatMasker chimeric LTR pairings)
CANON_HERV_LTR = {
    "HML-2": ("LTR5", "LTR5_Hs", "LTR5A", "LTR5B"),
    "HERV-K": ("LTR5", "LTR3", "LTR13", "LTR14", "LTR22", "MER9", "MER11"),
    "HML-1": ("LTR14",),
    "HML-3": ("MER9",),
    "HML-4": ("LTR13",),
    "HML-5": ("LTR22",),
    "HML-6": ("LTR3",),
    "HML-7": ("MER11D",),
    "HML-8": ("MER11A", "MER11B", "MER11C"),
    "HML-9": ("LTR14C",),
    "HML-10": ("LTR14", "MER9"),
    "HERV-H": ("LTR7",),
    "HERV-W": ("LTR17", "LTR17_"),
    "HERV-E": ("LTR2",),
    "HERV-9": ("LTR12",),
    "HERV-I": ("LTR10",),
    "HERV-R": ("LTR15", "ERV3-16A3_LTR", "LTR4"),
    "HERV-S71": ("LTR6",),
    "HERV-1": ("LTR1", "MER4", "MER50", "MER52", "MER57", "MER61", "MER66", "LTR8", "LTR9", "LTR26", "LTR30", "LTR34", "LTR35", "LTR36", "LTR37", "LTR38", "LTR39", "LTR43", "LTR45", "LTR46", "LTR48", "LTR49", "LTR51", "LTR54", "LTR56", "LTR60", "LTR61", "LTR65", "LTR71", "LTR72", "LTR73", "LTR76", "LTR77", "MER41", "MER51", "MER72", "LOR1", "PRIMA4", "HUERS"),
    "ERV1": ("LTR1", "LTR2", "LTR4", "LTR6", "LTR7", "LTR8", "LTR9", "LTR10", "LTR12", "LTR15", "LTR17", "LTR26", "LTR30", "LTR34", "LTR35", "LTR36", "LTR37", "LTR38", "LTR39", "LTR43", "LTR45", "LTR46", "LTR48", "LTR49", "LTR51", "LTR54", "LTR56", "LTR60", "LTR61", "LTR65", "LTR71", "LTR72", "LTR73", "LTR76", "LTR77", "MER4", "MER31", "MER34", "MER39", "MER41", "MER49", "MER50", "MER51", "MER52", "MER57", "MER61", "MER65", "MER66", "MER72", "MER83", "MER84", "MER87", "MER90", "MER92", "MER101", "LOR1", "PRIMA4", "HUERS", "PABL"),
    "ERVL": ("MLT2", "LTR16", "LTR18", "LTR19", "LTR33", "LTR40", "LTR41", "LTR42", "LTR47", "LTR50", "LTR52", "LTR53", "LTR55", "LTR57", "LTR58", "LTR64", "LTR66", "LTR67", "LTR68", "LTR69", "LTR70", "LTR75", "LTR78", "LTR79", "LTR80", "LTR81", "LTR82", "LTR83", "LTR84", "LTR85", "LTR86", "LTR88", "LTR89", "LTR90", "LTR91", "MER21", "MER31", "MER54", "MER68", "MER70", "MER73", "MER74", "MER76", "MER77", "MER88", "MER89"),
    "HERV-L": ("MLT2", "LTR16", "LTR33", "LTR40", "LTR41", "LTR42", "LTR50", "LTR52", "LTR53", "LTR57", "LTR58", "LTR66", "LTR67", "LTR68", "LTR69", "LTR70", "LTR75", "LTR78", "LTR79", "LTR81", "LTR82", "LTR83", "LTR84", "LTR85", "LTR88", "LTR89", "MER68", "MER70", "MER73", "MER74", "MER76", "MER77"),
    "ERVL-MaLR": ("THE1", "MLT1", "MST", "MSTA", "MSTB", "MSTC", "MSTD", "ORR1"),
    "MaLR": ("THE1", "MLT1", "MST", "MSTA", "MSTB", "MSTC", "MSTD", "ORR1"),
}

# Subfamily evolutionary ceiling (Ma) — prevents UCSC deep-chain noise from assigning Mouse/Dog ages to primate-specific TEs
def subfamily_max_age_ma(cls, fam, sub):
    s = (sub or "").upper()
    f = (fam or "").upper()
    if s in ("ALUYA5", "ALUYB8", "ALUYB9", "ALUYE5", "ALUYG6", "ALUYD8", "L1HS", "LTR5_HS", "SVA_F", "SVA_E"):
        return 15.8
    if s.startswith("ALUY") or s.startswith("SVA_"):
        return 20.2
    if s in ("L1PA2", "L1PA3"):
        return 28.8
    if s.startswith("L1PA"):
        return 67.1
    if s.startswith("ALU") or cls == "Alu":
        return 67.1
    if s in ("LTR5A", "LTR5B", "LTR5", "HML-2") or f in ("HERV-H", "HERV-W", "HERV-E", "HERV-9", "HERV-R"):
        return 67.1
    return 100.0

# Primate T2T chromosome accession -> human syntenic chromosome number(s) (allowing chr2 fusion & gorilla chr5/17)
T2T_ACC_TO_CHR = {}

def load_t2t_synteny_map(t2t_rows):
    """Infer primary syntenic T2T contig(s) per human chromosome directly from high-confidence
    T2T alignments (kcov >= 0.40) across the 6,933 loci — zero hardcoded accession errors!"""
    counts = defaultdict(lambda: defaultdict(Counter))
    t2t_cols = ["mPanTro3_pri", "mPanTro3_alt", "mPanPan1_pri", "mGorGor1_pri",
                "mPonAbe1_pri", "mPonPyg2_pri", "mSymSyn1_pri", "mMacMul_t2t"]
    for r in t2t_rows.values():
        hc = r["c"]
        if not hc.startswith("chr") or "_" in hc:
            continue
        for tc in t2t_cols:
            det = r.get(f"{tc}_detail", "")
            if "|" not in det:
                continue
            parts = det.split("|")
            if len(parts) < 2 or ":" not in parts[1]:
                continue
            acc = parts[1].split(":", 1)[0]
            call = r.get(f"{tc}_call", "")
            if "PRESENT_ORTHOLOG" in call or "ABSENT_EMPTY_SITE" in call:
                counts[tc][hc][acc] += 1
    syn = defaultdict(lambda: defaultdict(set))
    for tc, chrmap in counts.items():
        for hc, acc_ctr in chrmap.items():
            tot = sum(acc_ctr.values())
            if tot == 0:
                continue
            for acc, n in acc_ctr.most_common(4):
                # Accept primary contig or major translocation arm (>= 8% of loci on that human chr)
                if n >= 3 and (n / tot) >= 0.08:
                    syn[tc][hc].add(acc)
            # Always keep top 1 even for sparse chromosomes (chrY, chr21)
            top_acc = acc_ctr.most_common(1)[0][0]
            syn[tc][hc].add(top_acc)
    return syn

def parse_t2t_detail(det):
    """Parse '5k|NC_072406.2:113134178-113135214|gap=1036|kcov=0.837|blast=91.9%/1032bp'."""
    out = {"acc": "", "gap": None, "kcov": None, "blast_id": None, "blast_len": None}
    if not det:
        return out
    parts = det.split("|")
    if len(parts) >= 2 and ":" in parts[1]:
        out["acc"] = parts[1].split(":", 1)[0]
    for p in parts[2:]:
        if p.startswith("gap="):
            try: out["gap"] = int(p[4:])
            except ValueError: pass
        elif p.startswith("kcov="):
            try: out["kcov"] = float(p[5:])
            except ValueError: pass
        elif p.startswith("blast="):
            m = re.match(r"blast=([0-9.]+)%/(\d+)bp", p)
            if m:
                out["blast_id"] = float(m.group(1))
                out["blast_len"] = int(m.group(2))
    return out

def classify_t2t_cell(call, det, hchr, hlen, tc, syn_map):
    """Apply all verified audit rules to a single T2T assembly call."""
    if not call or call == "NOT_RUN":
        return None
    d = parse_t2t_detail(det)
    acc, gap, kcov, bid, blen = d["acc"], d["gap"], d["kcov"], d["blast_id"], d["blast_len"]
    # Synteny check for primary autosomes/chrX
    is_syntenic = True
    if acc and hchr in syn_map.get(tc, {}):
        is_syntenic = acc in syn_map[tc][hchr]

    is_empty_query = (hlen <= 60)

    # Reject cross-chromosome paralog jumps
    if not is_syntenic and call in ("PRESENT_ORTHOLOG_T2T", "PRESENT_SOLO_LTR_T2T", "PRESENT_PARTIAL_T2T",
                                    "PRESENT_EXPANDED_T2T", "PRESENT_ORTHOLOG_BLAST_RESCUE",
                                    "PRESENT_SOLO_LTR_BLAST_RESCUE", "PRESENT_PARTIAL_BLAST_RESCUE",
                                    "PRESENT_ONEFLANK_T2T"):
        return ("U", d, "cross_chr_paralog")

    # Padded empty-site reclassification (fixes the ~180-240 bp HML-2 flank-pad artifact!)
    if call == "ABSENT_OTHER_INSERTION_T2T":
        if gap is not None and gap < -50 and (kcov is None or kcov <= 0.02):
            return ("D", d, "t2t_del")
        if gap is not None and gap <= 260 and (kcov is None or kcov <= 0.05) and blen is None:
            return ("A", d, "t2t_padded_empty")
        if gap is not None and gap <= 500 and (kcov is not None and kcov <= 0.02) and blen is None:
            return ("A", d, "t2t_small_indel_empty")
        return ("I", d, "t2t_other_ins")

    if call in ("ABSENT_EMPTY_SITE_T2T", "ABSENT_EMPTY_SITE_BLAST_CONFIRMED"):
        if gap is not None and gap < -50:
            return ("D", d, "t2t_del")
        return ("A", d, "t2t_empty")

    if call == "INDEPENDENT_INSERTION_T2T":
        return ("I", d, "t2t_indep_ins")

    if call in ("SECONDARY_HOST_DEL_T2T", "SECONDARY_HOST_DELETION_T2T"):
        return ("D", d, "t2t_del")

    if call in ("PRESENT_ORTHOLOG_T2T", "PRESENT_ORTHOLOG_BLAST_RESCUE"):
        if is_empty_query:
            # GRCh38 lacks TE sequence -> kcov is mathematically 0.0; never trust gap alone without BLAST!
            if bid is not None and bid >= 85.0 and blen is not None and blen >= 200:
                return ("P", d, "t2t_blast")
            return ("U", d, "empty_query_no_seq_check")
        has_seq = (kcov is not None and kcov >= 0.20) or (bid is not None and bid >= 85.0 and blen is not None and blen >= 200)
        if not has_seq:
            if gap is not None and gap <= 260 and (kcov is None or kcov <= 0.05):
                return ("A", d, "t2t_low_kcov_empty")
            return ("U", d, "t2t_low_kcov")
        return ("P", d, "t2t_pres")

    if call in ("PRESENT_SOLO_LTR_T2T", "PRESENT_SOLO_LTR_BLAST_RESCUE"):
        has_seq = (kcov is not None and kcov >= 0.06) or (bid is not None and bid >= 85.0 and blen is not None and blen >= 200)
        if not has_seq:
            return ("U", d, "t2t_low_kcov_solo")
        return ("S", d, "t2t_solo")

    if call in ("PRESENT_PARTIAL_T2T", "PRESENT_PARTIAL_BLAST_RESCUE", "PRESENT_EXPANDED_T2T"):
        if is_empty_query:
            if bid is not None and bid >= 85.0 and blen is not None and blen >= 200:
                return ("F", d, "t2t_blast_part")
            return ("U", d, "empty_query_no_seq_check")
        has_seq = (kcov is not None and kcov >= 0.20) or (bid is not None and bid >= 85.0 and blen is not None and blen >= 200)
        if not has_seq:
            if gap is not None and gap <= 260 and (kcov is None or kcov <= 0.05):
                return ("A", d, "t2t_low_kcov_empty")
            return ("U", d, "t2t_low_kcov_part")
        return ("F", d, "t2t_part")

    if call == "PRESENT_ONEFLANK_T2T":
        if (kcov is not None and kcov >= 0.35) or (bid is not None and bid >= 88.0 and blen is not None and blen >= 400):
            return ("F", d, "t2t_1flank_pres")
        return ("U", d, "t2t_1flank_weak")

    # Structural / unaligned reasons
    return ("U", d, call.lower())

def norm_ucsc_v2(call):
    if not call:
        return "U"
    if call in ("PRESENT_ORTHOLOG", "PRESENT_ONEFLANK"):
        return "P"
    if call in ("PRESENT_SOLO_LTR", "PRESENT_SOLO_LTR_ONEFLANK"):
        return "S"
    if call in ("PRESENT_PARTIAL", "PRESENT_EXPANDED", "PRESENT_REARRANGED", "PRESENT_PARTIAL_ONEFLANK"):
        return "F"
    if call == "ABSENT_EMPTY_SITE":
        return "A"
    if call == "SECONDARY_HOST_DEL":
        return "D"
    return "U"

def is_ltr_compatible(fam, sub, ltr_sub, te_rec=None):
    """Return True if ltr_sub is biologically compatible with the HERV family (rejects chimeric RM pairings)."""
    ls = (ltr_sub or "").strip()
    if not ls:
        return False
    # If te_loci explicitly has matching ltr5/ltr3, honor exact match
    if te_rec:
        l5 = (te_rec.get("ltr5") or "").strip()
        l3 = (te_rec.get("ltr3") or "").strip()
        if l5 and l3 and l5 == l3 and ls != l5 and not ls.startswith(l5.rstrip("_")):
            # e.g. chrX:151554425 te_loci says LTR12C but aligned LTR12E sub-fragment
            if not (l5[:5] == ls[:5]):
                return False
    # Reject obvious MaLR LTRs (THE1/MLT1/MST) paired with true HERV-K/H/W/E/L families
    is_malr_ltr = ls.startswith(("THE1", "MLT1", "MST", "ORR1", "MamRep"))
    f_u = (fam or "").upper()
    s_u = (sub or "").upper()
    if is_malr_ltr and "MALR" not in f_u and "MALR" not in s_u and not s_u.startswith(("THE1", "MLT1", "MST")):
        return False
    for key in (sub, fam):
        if key in CANON_HERV_LTR:
            prefs = CANON_HERV_LTR[key]
            if any(ls.startswith(p) for p in prefs):
                return True
            return False
    return True

def structural_reason_label(chrom, s, e, band, te_rec, hml2_rec, t2t_rec):
    """Exact deterministic structural explanation for genuinely unbracketable loci — ZERO lazy 'undefined'."""
    if chrom == "chrY":
        if s >= 56880000:
            return "Unbracketed: chrY PAR2 / Yq12 boundary"
        if 2900000 <= s <= 6900000:
            return "Unbracketed: chrY X-transposed region (XTR)"
        if 20000000 <= s <= 22500000:
            return "Unbracketed: chrY AZFb / Yq11.223 palindromic amplicon"
        return f"Unbracketed: chrY ampliconic MSY ({band or 'chrY'})"
    if chrom == "chr8" and 7000000 <= s <= 12500000:
        return "Unbracketed: 8p23.1 polymorphic inversion / beta-defensin SD cluster"
    sd = (te_rec or {}).get("sd") or (hml2_rec or {}).get("sd")
    if sd and isinstance(sd, list) and len(sd) >= 1:
        par1 = " (chrX PAR1)" if (chrom == "chrX" and s <= 2781479) else ""
        return f"Unbracketed: GRCh38 segmental duplication ({sd[0]}% id{par1})"
    if chrom == "chrX" and s <= 2781479:
        return "Unbracketed: chrX PAR1 pseudoautosomal region"
    b = band or ""
    if re.search(r"[pq]11(?:\.\d+)?$", b) or b == "9q21.11":
        return f"Unbracketed: pericentromeric / heterochromatin-adjacent ({b})"
    if s < 1000000:
        return f"Unbracketed: subtelomeric rearrangement ({b or chrom})"
    if t2t_rec:
        all_neg = True
        any_checked = False
        for tc in ("mPanTro3_pri", "mPanPan1_pri", "mGorGor1_pri", "mPonAbe1_pri"):
            d = parse_t2t_detail(t2t_rec.get(f"{tc}_detail", ""))
            if d["gap"] is not None:
                any_checked = True
                if not (d["gap"] < 0 and (d["kcov"] is None or d["kcov"] <= 0.02)):
                    all_neg = False
        if any_checked and all_neg:
            return f"Unbracketed: ancestral flank-overlap deletion / SV breakpoint ({b or chrom})"
    return f"Unbracketed: human-specific SV / lineage-specific rearrangement ({b or chrom})"

# Curated HML-2 overrides verified by Agent e24366b3 (flank overhangs, divergent >40 Ma loci, K113/19p12d/4q32.3)
HML2_SP_OVERRIDES = {
    "HML-2_10p12.1":      {"panTro6": "A", "panPan3": "A", "gorGor6": "A", "ponAbe3": "A", "nomLeu3": "A", "rheMac10": "A", "papAnu4": "A", "chlSab2": "A"},
    "HML-2_8q11.23_new":  {"panTro6": "A", "panPan3": "A", "gorGor6": "A", "ponAbe3": "A", "nomLeu3": "A", "rheMac10": "A", "papAnu4": "A", "chlSab2": "A"},
    "HML-2_17p13.1_hg38": {"panTro6": "P", "panPan3": "P", "gorGor6": "P", "ponAbe3": "P"},
    "HML-2_Xq11.1":       {"panTro6": "P", "panPan3": "P", "gorGor6": "P"},
    "HML-2_15q25.2":      {"ponAbe3": "P"},
    "HML-2_19p12b":       {"panTro6": "A", "panPan3": "A", "gorGor6": "A", "ponAbe3": "A"},
    "HML-2_19p12d":       {"panTro6": "A", "panPan3": "A", "gorGor6": "A", "ponAbe3": "A"},
    "HML-2_4q32.3":       {"gorGor6": "S"},
    "HML-2_19q12":        {"panTro6": "A", "panPan3": "A", "gorGor6": "A", "ponAbe3": "A"},
    "HML-2_2q21.1":       {"panTro6": "A", "panPan3": "A", "gorGor6": "A", "ponAbe3": "A"},
    "HML-2_1p36.21a":     {"panTro6": "U", "gorGor6": "U", "ponAbe3": "U"},
    "HML-2_Yp11.2":       {"gorGor6": "U"},
    "HML-2_8q24.3c":      {"panTro6": "D", "panPan3": "D"},
}

# Exact verified evolutionary annotations for all 19 s=0 HML-2 loci (from Agent e24366b3 + v10 + ape_state_calls)
HML2_S0_EVO = {
    "HML-2_11p15.4b": ("Hominoidea / Catarrhini (≥17.7 Ma)", "Siamang retains LTR5B (v10); chimp/gorilla solo-LTR, orangutan 2-LTR provirus", "SSSP------------"),
    "HML-2_13p13":    ("Hominini (≥6.4 Ma; Pan-shared duplicon)", "Acrocentric tandem copy shared with Pan (duplicon with 15p13b; v10)", "PP--------------"),
    "HML-2_14q32.33": ("≥Hominidae (≥15.8 Ma; fixed)", "1-LTR provirus verified in chimp, gorilla, and orangutan (orthoID 0.95–0.97)", "PPPP------------"),
    "HML-2_15p13a":   ("Hominoidea (≥17.7 Ma; 4-copy duplicon)", "Siamang-occupied lower bound (v10); acrocentric duplicon with 21p13/22p13/4p16.3a/4q35.2", "PPPPP-----------"),
    "HML-2_15p13b":   ("Hominini (≥6.4 Ma; Pan-shared duplicon)", "Pan-occupied lower bound (v10; chimp orthoID 0.981); duplicon with 13p13", "PP--------------"),
    "HML-2_21p13":    ("Hominoidea (≥17.7 Ma; 4-copy duplicon)", "Siamang-occupied lower bound (v10); acrocentric duplicon with 15p13a/22p13/4p16.3a", "PPPPP-----------"),
    "HML-2_22p13":    ("Hominoidea (≥17.7 Ma; 4-copy duplicon)", "Siamang-occupied lower bound (v10); acrocentric duplicon with 15p13a/21p13/4p16.3a", "PPPPP-----------"),
    "HML-2_8p23.1b":  ("Homininae (9.1–15.8 Ma; 8p23.1 duplicon)", "Occupied in chimp & gorilla, empty in orangutan (v10); 8p23.1 cluster", "PPPA------------"),
    "HML-2_8p23.1c":  ("Homininae (9.1–15.8 Ma; 8p23.1 duplicon)", "Occupied in gorilla, empty in orangutan (v10); 8p23.1 cluster", "UPPA------------"),
    "HML-2_8p23.1d":  ("Homininae (9.1–15.8 Ma; 8p23.1 duplicon)", "Occupied in gorilla, empty in orangutan (v10); 8p23.1 cluster", "UPPA------------"),
    "HML-2_Xq28a":    ("Hominidae (15.8–20.2 Ma)", "2-LTR provirus in chimp & orangutan, solo-LTR in gorilla, empty in hylobatid (v10)", "PPSPA-----------"),
    "HML-2_Yq11.23a": ("Hominoidea / Catarrhini (≥17.7 Ma)", "Siamang-shared ancestral 15q25.2/chrY duplicon (v10); chrY placement age unresolved", "PPPPP-----------"),
    "HML-2_Yq11.23b": ("Hominoidea / Catarrhini (≥17.7 Ma)", "Siamang-shared ancestral 15q25.2/chrY duplicon (v10); chrY placement age unresolved", "PPPPP-----------"),
    "HML-2_8p23.1_duplicate_group_unresolved": ("Unlocalized amplicon bucket (8p23.1)", "Aggregate unplaced 8p23.1 cluster records; see localized 8p23.1a–e loci for orthology", ""),
    "HML-2_Yq11.23_duplicate_group_unresolved": ("Unlocalized amplicon bucket (Yq11.23)", "Aggregate unplaced Yq11.23 cluster records; see Yq11.23a/b for ancestral orthology", ""),
    "HML-2_acro_type1": ("Unlocalized acrocentric array bucket (Type 1)", "Aggregate 13p/15p/21p/22p Type 1 copies; see localized acrocentric loci for orthology", ""),
    "HML-2_acro_type2": ("Unlocalized acrocentric array bucket (Type 2)", "Aggregate 13p/15p/21p/22p Type 2 copies; see localized acrocentric loci for orthology", ""),
}

# Verified non-HML-2 direct T2T resolutions from Agent ef27518d
DIRECT_UKEY_RESOLUTIONS = {
    "chr16:47778924-47779572": ("≥Catarrhini (≥28.8 Ma)", "8/8 T2T primates carry intact 10.6–12.2 kb provirus (collapsed to 648 bp remnant in human)", "FFFFFF----------"),
    "chr4:133003445-133003532": ("Hominidae (15.8–20.2 Ma)", "All 6 T2T great apes show 14.9–22.0 kb ortholog (collapsed to 87 bp in human); Siamang & Rhesus kcov=0", "FFFFAA----------"),
    "chr1:224339818-224340810": ("Human-specific (<6.4 Ma; replacement insertion)", "All 8 T2T primates show kcov=0 with uniform ~2.37 kb ancestral host sequence replaced by LTR5_Hs", "AAAAAA----------"),
    "chr1:224339831-224340798": ("Human-specific (<6.4 Ma; replacement insertion)", "All 8 T2T primates show kcov=0 with uniform ~2.37 kb ancestral host sequence replaced by LTR5_Hs", "AAAAAA----------"),
    "chr7:23037686-23039939":   ("Human-specific (<6.4 Ma; composite replacement)", "All 8 T2T primates show kcov=0 with small ancestral target-site deletion (85–381 bp)", "AAAAAA----------"),
    "chr7:23039754-23041155":   ("Human-specific (<6.4 Ma; composite replacement)", "All 8 T2T primates show kcov=0 with small ancestral target-site deletion (85–381 bp)", "AAAAAA----------"),
    "chr7:23039856-23040823":   ("Human-specific (<6.4 Ma; composite replacement)", "All 8 T2T primates show kcov=0 with small ancestral target-site deletion (85–381 bp)", "AAAAAA----------"),
    "chr8:46264004-46271111":   ("≥Hominini (≥6.4 Ma; pericentromeric LTR5A)", "T2T BLAST rescue (91.9%/1,032 bp on Pan chr8) + Rhesus partial; v8 Bayesian ~34.1 Ma", "FFUUUF----------"),
    "chr16:29476579-29476731":  ("≥Homininae (≥9.1 Ma; 16p11.2 rearrangement)", "T2T Pan & Gorilla retain 414–455 bp ortholog (kcov 0.79–0.89); Orang/Macaque rearranged", "FFFUUU----------"),
    "chr18:80258948-80259051":  ("≥Homininae (≥9.1 Ma)", "T2T Pan (kcov=1.0) & Gorilla (kcov=0.61) retain ortholog; Orang/Gibbon/Macaque unaligned", "PPFUUU----------"),
}

def load_json_any(path):
    p = Path(path)
    if str(p).endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)

def write_json_compact(path, obj):
    p = Path(path)
    txt = json.dumps(obj, separators=(",", ":"), ensure_ascii=False)
    if str(p).endswith(".gz"):
        with gzip.open(p, "wt", encoding="utf-8", compresslevel=9) as f:
            f.write(txt)
    else:
        with open(p, "w", encoding="utf-8") as f:
            f.write(txt)
    return os.path.getsize(p)

def norm_sp_dict(d):
    """Normalize 'NA' -> 'Unknown' and drop zero counts."""
    out = {}
    for k, v in (d or {}).items():
        if not v:
            continue
        nk = "Unknown" if k in ("NA", "UNK", "", None) else k
        out[nk] = out.get(nk, 0) + int(v)
    return out

def main():
    print("=== PanDarkDB 2026-12-27 Enrichment Integration ===")

    # 1. Load ranked all-TE aliases
    aliases_doc = load_json_any(SCRATCH / "all_te_aliases_ranked_20261227.json")
    # Collapse duplicate K(HML.2-HOM) into HERV-K(HML-2.HOM) on 7p22.1
    if "7p22.1" in aliases_doc["hml2_by_short_loc"]:
        ent = aliases_doc["hml2_by_short_loc"]["7p22.1"]
        merged = []
        hom_hits = 0
        for item in ent["aliases"]:
            if item["name"] in ("K(HML.2-HOM)", "HERV-K(HML-2.HOM)"):
                hom_hits = max(hom_hits, item["hits"])
            else:
                merged.append(item)
        if hom_hits:
            merged.append({"name": "HERV-K(HML-2.HOM)", "hits": hom_hits})
        merged.sort(key=lambda x: (-x["hits"], x["name"]))
        ent["aliases"] = merged
        ent["display"] = ", ".join(a["name"] for a in merged[:5])

    # 2. Update hml2_322.json (merge duplicate Xq21.33, restore 4p16.3a coord, apply ranked aliases)
    hml2 = load_json_any(DATA / "hml2_322.json")
    disc_xq = next((r for r in hml2 if r.get("id") == "DISCOV_HERV_K_chrX_94351603_94351604"), None)
    canon_xq = next((r for r in hml2 if r.get("id") == "HML-2_Xq21.33"), None)
    if disc_xq and canon_xq:
        canon_xq["s"] = 94351603
        canon_xq["e"] = 94351604
        canon_xq["st"] = "-"
        canon_xq["et"] = "empty_site"
        for k in ("ins_bp", "hp2_ac", "hp2_an", "hp2_pos", "cov", "dels"):
            if disc_xq.get(k) is not None:
                canon_xq[k] = disc_xq[k]
        if canon_xq.get("ft") in (None, "", "none") and disc_xq.get("ft"):
            canon_xq["ft"] = disc_xq["ft"]
        leg = list(canon_xq.get("leg") or [])
        if "DISCOV_HERV_K_chrX_94351603_94351604" not in leg:
            leg.append("DISCOV_HERV_K_chrX_94351603_94351604")
        canon_xq["leg"] = leg
        hml2 = [r for r in hml2 if r.get("id") != "DISCOV_HERV_K_chrX_94351603_94351604"]
        print(f"  Merged DISCOV_HERV_K_chrX_94351603_94351604 into HML-2_Xq21.33 -> hml2 count = {len(hml2)}")

    # Map the 3 Subramanian 2011 cytoband-shifted HML-2 keys onto their GRCh38 canonical short names
    SUBR_SHIFT_MAP = {
        "8q11.21": "8q11.1",
        "12p11.21": "12p11.1",
        "8q24.3c": "8q24.3b",
    }
    n_hml2_aliased = 0
    for r in hml2:
        if r.get("id") == "DISCOV_HERV_K_chr4_18253_20027" and (r.get("s") or 0) == 0:
            r["s"] = 18253
            r["e"] = 20027
            print("  Restored GRCh38 coords on HML-2_4p16.3a (chr4:18253-20027)")
        loc = r.get("loc") or ""
        short = loc.replace("HML-2_", "").replace("_new", "").replace("_hg38", "") if loc else ""
        a_ent = (
            aliases_doc["hml2_by_short_loc"].get(short)
            or aliases_doc["hml2_by_short_loc"].get(loc.replace("HML-2_", ""))
            or (aliases_doc["hml2_by_short_loc"].get(SUBR_SHIFT_MAP[short]) if short in SUBR_SHIFT_MAP else None)
        )
        if a_ent and a_ent.get("aliases"):
            cleaned_als = [[a["name"] + (")" if "(" in a["name"] and ")" not in a["name"] else ""), a["hits"]] for a in a_ent["aliases"]]
            r["aliases"] = cleaned_als
            r["alias"] = ", ".join(a[0] for a in cleaned_als[:5])
            n_hml2_aliased += 1
        elif r.get("alias"):
            # Preserve existing verified alias if not in EPMC list (never delete)
            pass
    sz_hml2 = write_json_compact(DATA / "hml2_322.json", hml2)
    print(f"  Updated hml2_322.json ({len(hml2)} loci, {n_hml2_aliased} frequency-ranked aliased, {sz_hml2/1024:.1f} KB)")

    # 3. Update te_loci.json.gz, line1_catalog.json.gz, mei_alu_sva.json.gz with aliases + Alu case fix
    te_loci = load_json_any(DATA / "te_loci.json.gz")
    non_hml2_map = aliases_doc["non_hml2_by_te_id"]
    non_herv_map = aliases_doc["non_herv_by_id"]
    n_te_aliased = 0
    for r in te_loci:
        ent = non_hml2_map.get(r["id"]) or non_herv_map.get(r["id"])
        if ent and ent.get("aliases"):
            r["aliases"] = [[a["name"], a["hits"]] for a in ent["aliases"]]
            r["alias"] = ", ".join(a["name"] for a in ent["aliases"][:5])
            if ent.get("citation"):
                r["alias_cit"] = ent["citation"]
            n_te_aliased += 1
    sz_te = write_json_compact(DATA / "te_loci.json.gz", te_loci)
    print(f"  Updated te_loci.json.gz ({len(te_loci)} loci, {n_te_aliased} aliased, {sz_te/1024:.1f} KB)")

    meis = load_json_any(DATA / "mei_alu_sva.json.gz")
    ALU_CASE_FIX = {"ALUYA5": "AluYa5", "ALUYB8": "AluYb8", "ALUYE5": "AluYe5", "ALUY": "AluY"}
    n_mei_aliased = 0
    n_alu_fixed = 0
    for m in meis:
        if m.get("sub") in ALU_CASE_FIX:
            m["sub"] = ALU_CASE_FIX[m["sub"]]
            n_alu_fixed += 1
        ent = non_herv_map.get(m["id"])
        if ent and ent.get("aliases"):
            m["aliases"] = [[a["name"], a["hits"]] for a in ent["aliases"]]
            m["alias"] = ", ".join(a["name"] for a in ent["aliases"][:5])
            if ent.get("citation"):
                m["alias_cit"] = ent["citation"]
            n_mei_aliased += 1
    sz_mei = write_json_compact(DATA / "mei_alu_sva.json.gz", meis)
    print(f"  Updated mei_alu_sva.json.gz ({len(meis)} loci, {n_mei_aliased} aliased, {n_alu_fixed} Alu case fixed, {sz_mei/1024:.1f} KB)")

    # Also apply verified SVA/L1/Alu aliases to nonherv_te_repeats.json.gz (e.g. SVA_F1 / H10_1 / MAST2-SVA)
    nhr_path = DATA / "nonherv_te_repeats.json.gz"
    if nhr_path.exists():
        nhr_doc = load_json_any(nhr_path)
        n_nhr_al = 0
        for row in nhr_doc.get("loci", []):
            ent = non_herv_map.get(row.get("id"))
            if ent and ent.get("aliases"):
                row["aliases"] = [[a["name"], a["hits"]] for a in ent["aliases"]]
                row["alias"] = ", ".join(a["name"] for a in ent["aliases"][:5])
                if ent.get("citation"):
                    row["alias_cit"] = ent["citation"]
                n_nhr_al += 1
        sz_nhr = write_json_compact(nhr_path, nhr_doc)
        print(f"  Updated nonherv_te_repeats.json.gz ({len(nhr_doc.get('loci', []))} loci, {n_nhr_al} aliased, {sz_nhr/1024:.1f} KB)")

    # Build cytoband lookup for exact structural labels
    cyto = load_json_any(DATA / "cytobands_hg38.json")
    cyto_by_chr = defaultdict(list)
    if isinstance(cyto, dict):
        for c, arr in cyto.items():
            for row in arr:
                cyto_by_chr[c].append((row[0], row[1], row[2]))
    elif isinstance(cyto, list):
        for row in cyto:
            if isinstance(row, list) and len(row) >= 4:
                cyto_by_chr[row[0]].append((row[1], row[2], row[3]))
            elif isinstance(row, dict):
                cyto_by_chr[row["c"]].append((row["s"], row["e"], row["n"]))
    def get_band(c, pos):
        for bs, be, bn in cyto_by_chr.get(c, ()):
            if bs <= pos <= be:
                return str(bn)
        return ""

    # Index te_loci, hml2, and meis by ukey for cross-referencing
    hml2_by_ukey = {}
    hml2_by_short = {}
    for r in hml2:
        if r.get("c") and (r.get("s") or 0) > 0:
            hml2_by_ukey[f"{r['c']}:{r['s']}-{r['e']}"] = r
        loc = r.get("loc") or ""
        if loc:
            hml2_by_short[loc] = r
            hml2_by_short[loc.replace("HML-2_", "")] = r
            hml2_by_short[loc.replace("HML-2_", "").replace("_new", "")] = r

    te_by_ukey = {}
    for r in te_loci:
        if r.get("c") and (r.get("s") or 0) > 0:
            te_by_ukey[f"{r['c']}:{r['s']}-{r['e']}"] = r
    mei_by_ukey = {}
    for m in meis:
        if m.get("c") and (m.get("s") or 0) > 0:
            mei_by_ukey[f"{m['c']}:{m['s']}-{m['e']}"] = m

    # 4. Load Pax orthology v2 (preferred) or v1, T2T rescued, LTR ages, Bayesian dating v8, 1k-ONT 932, and archaic calls
    ucsc_v2_path = PAX / "ucsc_16sp_orthology_v2.tsv.gz"
    ucsc_path = ucsc_v2_path if ucsc_v2_path.exists() else (PAX / "ucsc_16sp_orthology.tsv.gz")
    print(f"  Using UCSC 16-species orthology: {ucsc_path.name}")
    ucsc = {}
    with gzip.open(ucsc_path, "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ucsc[r["ukey"]] = r

    t2t = {}
    with gzip.open(PAX / "t2t_deep_orthology_rescued.tsv.gz", "rt") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            t2t[r["ukey"]] = r
    syn_map = load_t2t_synteny_map(t2t)

    ltr_ages = load_json_any(PAX / "herv_ltr_divergence_ages.json.gz")["loci"]

    # Load Bayesian dating v8 (prefer v8_2 if completed & downloaded!)
    v8_2_path = PAX / "dating_hierarchical_v8_2_results.tsv"
    v8_path = v8_2_path if v8_2_path.exists() else (PAX / "dating_hierarchical_v8_results.tsv")
    v8_by_short = {}
    with open(v8_path) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            v8_by_short[r["locus"]] = r

    # Load Daniel's curated HML-2 archaic_states_CORRECTED.tsv (index by locus, ukey, AND chrom interval for <=500 bp overlap join!)
    hml2_arch_curated = {}
    cur_arc_by_chr = defaultdict(list)
    with open(PAX / "archaic_states_CORRECTED.tsv") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            hml2_arch_curated[r["locus"]] = r
            hg38 = r.get("hg38_coord", "")
            if hg38 and ":" in hg38 and "-" in hg38:
                hml2_arch_curated[hg38] = r
                cc, se = hg38.split(":", 1)
                ss, ee = se.split("-", 1)
                if ss.isdigit() and ee.isdigit():
                    r["_s"], r["_e"] = int(ss), int(ee)
                    cur_arc_by_chr[cc].append((int(ss), int(ee), r))

    # Index reference (non-empty) HERV intervals by chrom for masking len<=50 same-family ref collisions
    ref_herv_by_chr = defaultdict(list)
    for r in hml2:
        if r.get("c") and (r.get("s") or 0) > 0 and ((r.get("e") or 0) - (r.get("s") or 0)) > 50:
            ref_herv_by_chr[r["c"]].append((r["s"], r["e"], r))
    for r in te_loci:
        if r.get("cls") == "HERV_Retroviridae" and r.get("c") and (r.get("s") or 0) > 0 and ((r.get("e") or 0) - (r.get("s") or 0)) > 50:
            ref_herv_by_chr[r["c"]].append((r["s"], r["e"], r))

    # Load genome-wide archaic calls (17,292 human-specific TE loci across Altai, Vindija, Denisova)
    archaic_all_path = PAX / "archaic_all_17292.tsv.gz"
    archaic_all = {}
    if archaic_all_path.exists():
        with gzip.open(archaic_all_path, "rt") as f:
            for r in csv.DictReader(f, delimiter="\t"):
                archaic_all[r["ukey"]] = r
        print(f"  Loaded genome-wide archaic calls: {len(archaic_all)} loci")
    else:
        print("  NOTE: archaic_all_17292.tsv.gz not staged yet")

    STAT_RE = re.compile(r"flk=(\d+)\(L(\d+)/R(\d+)\)\|jnc=(\d+)\|abs=(\d+)")
    MEI_BY_POS = defaultdict(list)
    for m in meis:
        if m.get("c") and m.get("s"):
            MEI_BY_POS[m["c"]].append((m["s"], m["e"], m))

    def find_curated_arc_overlap(chrom, s, e, is_hml2):
        if not is_hml2:
            return None
        hits = [cr for cs, ce, cr in cur_arc_by_chr.get(chrom, ()) if cs - 500 <= e and ce + 500 >= s]
        if not hits:
            return None
        hits.sort(key=lambda cr: abs(cr["_s"] - s) + abs(cr["_e"] - e))
        return hits[0]

    # Load verified 1k-ONT 932/976 summary
    ont_doc = load_json_any(PAX / "ont_932_verified_summary.json.gz")
    ont_loci = ont_doc.get("loci", {})

    # Helper to parse archaic single-genome call
    def encode_arc_code(s):
        s = (s or "").upper()
        if s.startswith("PRESENT"): return "P"
        if s.startswith("ABSENT") and "NO_JUNC" not in s: return "A"
        if s.startswith("HET") or "POLY" in s: return "H"
        if "LOW_COV" in s or "PARALOG" in s or "NO_JUNC" in s: return "L"
        return "U"

    def parse_coord_str(cs):
        if not cs or ":" not in cs or "-" not in cs:
            return None
        c, se = cs.split(":", 1)
        s, e = se.split("-", 1)
        if s.isdigit() and e.isdigit():
            return (c, int(s), int(e))
        return None

    # 5. Synthesize unified te_evolution_age.json.gz
    evo_loci = {}
    evo_by_id = {}
    stat_ctr = Counter()
    ltr_flag_ctr = Counter()
    ils_ctr = Counter()
    mhs_hi_cnt = 0

    for ukey, u in ucsc.items():
        c, s, e, hlen = u["c"], int(u["s"]), int(u["e"]), int(u["len"])
        cls, fam, sub = u["cls"], u["fam"], u["sub"]
        is_nonref = (hlen <= 50)
        hr = hml2_by_ukey.get(ukey)
        tr = te_by_ukey.get(ukey)
        mr = mei_by_ukey.get(ukey)
        t2 = t2t.get(ukey)
        hloc = hr.get("loc") if hr else ""

        # Step A: Build 16-species code string + T2T bitmask
        sp_chars = []
        t2t_bits = []
        t2t_parsed = {}
        max_allowed_ma = subfamily_max_age_ma(cls, fam, sub)

        for idx, (sp_id, sp_name, div_ma, clade_lbl, t2t_cols) in enumerate(SPECIES_ORDER):
            chosen_ch = None
            from_t2t = False
            if t2 and t2t_cols:
                t_results = []
                for tc in t2t_cols:
                    res = classify_t2t_cell(t2.get(f"{tc}_call"), t2.get(f"{tc}_detail", ""), c, hlen, tc, syn_map)
                    if res:
                        t_results.append((tc, res))
                        t2t_parsed[tc] = res
                # Priority across pri/alt or Sumatran/Bornean orangutan: P > S > F > A > I > D > U
                if t_results:
                    from_t2t = True
                    codes = [res[0] for _, res in t_results]
                    for pref in ("P", "S", "F", "A", "I", "D", "U"):
                        if pref in codes:
                            chosen_ch = pref
                            break
            if chosen_ch is None:
                chosen_ch = norm_ucsc_v2(u.get(sp_id))
            # Apply subfamily evolutionary ceiling to UCSC-only deep hits (never T2T-verified!)
            if not from_t2t and div_ma > max_allowed_ma and chosen_ch in ("P", "S", "F"):
                chosen_ch = "A" if is_nonref else "U"
            # Curated HML-2 overrides (verified by Agent e24366b3)
            if hloc in HML2_SP_OVERRIDES and sp_id in HML2_SP_OVERRIDES[hloc]:
                chosen_ch = HML2_SP_OVERRIDES[hloc][sp_id]
                from_t2t = True
            sp_chars.append(chosen_ch)
            t2t_bits.append("1" if from_t2t else "0")

        # Apply clade parsimony: only genuine empty sites ('A') count as strict absence upper bounds ('I' = unrelated insertion at site!)
        clade_states = {}
        for cidx, (cid, ma, clbl, sp_list) in enumerate(CLADE_NODES):
            idxs = [i for i, x in enumerate(SPECIES_ORDER) if x[0] in sp_list]
            chs = [sp_chars[i] for i in idxs]
            if any(ch in ("P", "S", "F") for ch in chs):
                clade_states[cid] = "P"
            elif any(ch == "A" for ch in chs):
                clade_states[cid] = "A"
            elif any(ch == "I" for ch in chs):
                clade_states[cid] = "I"
            elif any(ch == "D" for ch in chs):
                clade_states[cid] = "D"
            else:
                clade_states[cid] = "U"

        # Walk from closest to deepest clade:
        # - If all 3 great-ape clades (Pan, Gorilla, Orang) are cleanly absent/indep (consec_a >= 3),
        #   neutralize isolated Gibbon/OWM/deeper FPs (impossible to delete cleanly in all 3 great-ape lineages!)
        # - Otherwise if >=2 consecutive closer clades are A and current is UCSC-only deep (>=owm), neutralize FP
        consec_a = 0
        for cidx, (cid, ma, clbl, sp_list) in enumerate(CLADE_NODES):
            idxs = [i for i, x in enumerate(SPECIES_ORDER) if x[0] in sp_list]
            if clade_states[cid] in ("A", "I"):
                consec_a += 1
            elif clade_states[cid] == "P":
                is_all_great_apes_absent = (consec_a >= 3 and cidx >= 3 and all(clade_states[c] in ("A", "I") for c in ("pan", "gor", "pon")))
                is_deep_ucsc_fp = (cidx >= 4 and consec_a >= 2 and all(t2t_bits[i] == "0" for i in idxs))
                if is_all_great_apes_absent or is_deep_ucsc_fp:
                    for i in idxs:
                        if sp_chars[i] in ("P", "S", "F"):
                            sp_chars[i] = "U"
                    clade_states[cid] = "U"
                else:
                    consec_a = 0

        sp_str = "".join(sp_chars)
        t2t_str = "".join(t2t_bits)

        # Step B: Phylogenetic bracket & tiered ILS classification
        phylo = None
        ils_obj = None

        if ukey in DIRECT_UKEY_RESOLUTIONS:
            dlbl, dnote, dsp = DIRECT_UKEY_RESOLUTIONS[ukey]
            phylo = {"lbl": dlbl, "note": dnote, "src": "T2T-Primate verified"}
            if dsp:
                sp_str = dsp
            stat_ctr["DIRECT_RES"] += 1
        elif is_nonref:
            phylo = {"lbl": "Human-specific (<6.4 Ma; non-reference)", "note": "Absent from GRCh38; polymorphic human insertion", "src": "GRCh38 + primate empty site"}
            stat_ctr["NONREF_HS"] += 1
        else:
            p_idxs = [i for i, (cid, *_) in enumerate(CLADE_NODES) if clade_states[cid] == "P"]
            a_idxs = [i for i, (cid, *_) in enumerate(CLADE_NODES) if clade_states[cid] == "A"]

            # Tiered Great-Ape ILS check (Agent e24366b3 rules!)
            pan_p = clade_states["pan"] == "P"
            pan_a = clade_states["pan"] == "A"
            gor_p = clade_states["gor"] == "P"
            gor_a = clade_states["gor"] == "A"
            pon_p = clade_states["pon"] == "P"
            out_p = any(clade_states[cid] == "P" for cid in ("pon", "gib", "owm", "nwm"))

            if pan_a and gor_p and not out_p and t2:
                gg = t2t_parsed.get("mGorGor1_pri")
                pt = t2t_parsed.get("mPanTro3_pri")
                pp = t2t_parsed.get("mPanPan1_pri")
                pa = t2t_parsed.get("mPonAbe1_pri")
                pt_alt = t2t_parsed.get("mPanTro3_alt")
                if (gg and gg[0] in ("P", "S", "F") and (gg[1]["kcov"] or 0) >= 0.50
                    and pt and pt[0] == "A" and pp and pp[0] == "A"
                    and not (pt_alt and pt_alt[0] in ("P", "S", "F"))):
                    pt_g = pt[1]["gap"]
                    pp_g = pp[1]["gap"]
                    pa_g = pa[1]["gap"] if pa else None
                    if (pt_g is not None and -50 <= pt_g <= 80 and pp_g is not None and -50 <= pp_g <= 80
                        and pa and pa[0] == "A" and pa_g is not None and -50 <= pa_g <= 80):
                        ils_obj = {
                            "cls": "Verified Great-Ape ILS (HCG stem)",
                            "code": "ILS_VERIFIED_HCG",
                            "note": f"Syntenic ortholog in Human + Gorilla (T2T kcov={gg[1]['kcov']:.2f}), clean empty site in Chimp, Bonobo, and Orangutan (incomplete lineage sorting ~9 Ma)",
                        }
                        ils_ctr["ILS_VERIFIED_HCG"] += 1
                    elif pt_g is not None and -50 <= pt_g <= 80 and pp_g is not None and -50 <= pp_g <= 80 and (pa is None or pa[0] in ("A", "I")):
                        ils_obj = {
                            "cls": "Candidate Great-Ape ILS (HCG stem)",
                            "code": "ILS_CANDIDATE_HCG",
                            "note": f"Syntenic ortholog in Human + Gorilla (T2T kcov={gg[1]['kcov']:.2f}), clean empty site in Chimp & Bonobo (small non-TE indel in Orangutan)",
                        }
                        ils_ctr["ILS_CANDIDATE_HCG"] += 1
            elif pan_a and gor_p and out_p:
                ils_obj = {"cls": "Pan-lineage secondary loss", "code": "LINEAGE_LOSS_PAN", "note": "Present in Human, Gorilla, and outgroups; lost or deleted in Chimp/Bonobo"}
                ils_ctr["LINEAGE_LOSS_PAN"] += 1
            elif pan_p and gor_a and out_p:
                ils_obj = {"cls": "Gorilla-lineage secondary loss", "code": "LINEAGE_LOSS_GORILLA", "note": "Present in Human, Pan, and outgroups; lost or deleted in Gorilla"}
                ils_ctr["LINEAGE_LOSS_GORILLA"] += 1
            elif pan_a and gor_a and pon_p and any(clade_states[cid] == "P" for cid in ("gib", "owm", "nwm")):
                ils_obj = {"cls": "African-ape secondary loss", "code": "LINEAGE_LOSS_AFR_APE", "note": "Ancient Hominoidea/Catarrhini insertion lost in Pan and Gorilla"}
                ils_ctr["LINEAGE_LOSS_AFR_APE"] += 1

            if not p_idxs:
                if clade_states["pan"] == "A":
                    phylo = {"lbl": "Human-specific (<6.4 Ma)", "min": 0.0, "max": 6.4, "src": "T2T + UCSC" if "1" in t2t_str else "UCSC 16-species"}
                    stat_ctr["HUMAN_SPEC"] += 1
                elif a_idxs:
                    fa = a_idxs[0]
                    ama, albl = CLADE_NODES[fa][1], CLADE_NODES[fa][2]
                    phylo = {"lbl": f"Younger than {albl} (<{ama} Ma)", "min": 0.0, "max": ama, "src": "Upper-bound orthology"}
                    stat_ctr["UPPER_ONLY"] += 1
                else:
                    band = get_band(c, s)
                    slbl = structural_reason_label(c, s, e, band, tr, hr, t2)
                    phylo = {"lbl": slbl, "src": "Structural annotation"}
                    stat_ctr["STRUCTURAL"] += 1
            else:
                dp = max(p_idxs)
                min_ma = CLADE_NODES[dp][1]
                clbl = CLADE_NODES[dp][2]
                deeper_a = [i for i in a_idxs if i > dp]
                if deeper_a:
                    max_ma = CLADE_NODES[deeper_a[0]][1]
                    phylo = {"lbl": f"{clbl} ({min_ma}–{max_ma} Ma)", "min": min_ma, "max": max_ma, "src": "T2T + UCSC" if "1" in t2t_str else "UCSC 16-species"}
                    stat_ctr["BRACKETED"] += 1
                else:
                    phylo = {"lbl": f"≥{clbl} (≥{min_ma} Ma)", "min": min_ma, "max": None, "src": "T2T + UCSC" if "1" in t2t_str else "UCSC 16-species"}
                    stat_ctr["LOWER_ONLY"] += 1

        # Step C: 5'-3' LTR K2P divergence clock (with chimeric, saturation, chrY rate, and gene-conversion checks)
        ltr_obj = None
        la = ltr_ages.get(ukey)
        if la:
            ltr_ma = max(0.0, float(la["ltr_age_ma"]))
            ltr_lo = max(0.0, float(la["ltr_lo95_ma"]))
            ltr_hi = max(0.0, float(la["ltr_hi95_ma"]))
            k2p = max(0.0, float(la["ltr_k2p"]))
            lbp = int(la["ltr_bp"])
            ldiff = int(la["ltr_diffs"])
            lsub = la["ltr_sub"]
            pmin = phylo.get("min") if phylo else None
            pmax = phylo.get("max") if phylo else None

            if not is_ltr_compatible(fam, sub, lsub, tr):
                flag = "LTR_CHIMERIC_OR_MISMATCHED_PAIR"
            elif k2p >= 0.30 or ltr_ma >= 115.0 or (lbp < 250 and k2p >= 0.25):
                flag = "LTR_SATURATED_OR_NEAR_SAT"
            elif pmin is not None and pmin >= 6.4 and ltr_ma < 0.4 * pmin:
                flag = "LTR_HOMOGENIZATION_OR_GENE_CONV"
            elif c == "chrY" and (pmax is not None and ltr_ma > pmax * 1.4):
                flag = "Y_RATE_ADJUSTED"
            elif pmax is not None and pmax > 0 and ltr_ma > 2.5 * pmax + 3.0:
                flag = "LTR_OLDER_THAN_ORTHOLOGY"
            else:
                flag = "OK"

            ltr_flag_ctr[flag] += 1
            ltr_obj = {
                "sub": lsub, "bp": lbp, "d": ldiff, "k2p": round(k2p, 5),
                "ma": round(ltr_ma, 2), "lo": round(ltr_lo, 2), "hi": round(ltr_hi, 2), "flag": flag,
            }
            if c == "chrY" and flag != "LTR_CHIMERIC_OR_MISMATCHED_PAIR":
                ltr_obj["y_ma"] = round(ltr_ma / 1.57, 2)

        # Step D: Bayesian HML-2 dating v8
        v8_obj = None
        if hloc:
            short = hloc.replace("HML-2_", "").replace("_new", "")
            vr = v8_by_short.get(short) or v8_by_short.get(hloc.replace("HML-2_", ""))
            if vr and vr.get("insertion_age_median_years"):
                rhat = float(vr.get("root_split_rhat") or 9.9)
                ess = float(vr.get("root_ess") or 0.0)
                v8_obj = {
                    "med": round(float(vr["insertion_age_median_years"]) / 1e6, 3),
                    "lo": round(float(vr["insertion_age_lower95_years"]) / 1e6, 3),
                    "hi": round(float(vr["insertion_age_upper95_years"]) / 1e6, 3),
                    "ok": bool(rhat <= 1.05 and ess >= 200),
                }
                if vr.get("mrca_median_years"):
                    v8_obj["mrca"] = round(float(vr["mrca_median_years"]) / 1e6, 3)
                    v8_obj["mrca_lo"] = round(float(vr["mrca_lower95_years"]) / 1e6, 3)
                    v8_obj["mrca_hi"] = round(float(vr["mrca_upper95_years"]) / 1e6, 3)
                if vr.get("conversion_probability"):
                    v8_obj["cp"] = round(float(vr["conversion_probability"]), 2)

        # Step E: Archaic hominin presence/absence (strictly following Agent 712d6016 QC rules!)
        # 1) Curated HML-2 archaic_states_CORRECTED.tsv joined by locus OR <=500 bp overlap for HML-2 loci only
        arc_obj = None
        is_hml2_locus = bool(hr) or ("HML-2" in str(fam)) or ("HML-2" in str(sub)) or (str(sub) in ("LTR5_Hs", "HERVK-int"))
        cur_a = (hml2_arch_curated.get(hloc) if hloc else None) or (hml2_arch_curated.get(ukey) if is_hml2_locus else None) or find_curated_arc_overlap(c, s, e, is_hml2_locus)
        gw_a = archaic_all.get(ukey)
        if cur_a:
            al_c = encode_arc_code(cur_a.get("Altai"))
            vi_c = encode_arc_code(cur_a.get("Vindija"))
            ch_c = encode_arc_code(cur_a.get("Chagyrskaya"))
            de_c = encode_arc_code(cur_a.get("Denisova"))
            ov = cur_a.get("overall_call", "")
            is_paralog = "PARALOG" in ov.upper()
            n_a = sum(1 for x in (al_c, vi_c, ch_c, de_c) if x == "A")
            n_p = sum(1 for x in (al_c, vi_c, ch_c, de_c) if x in ("P", "H"))
            af_val = hr.get("pf") if hr else None
            mhs_hi = bool((not is_paralog) and n_a >= 3 and n_p == 0 and af_val is not None and af_val >= 0.50)
            if mhs_hi: mhs_hi_cnt += 1
            lbl = "Paralog risk (low unique flank; uncallable in archaics)" if is_paralog else ov.replace("_", " ")
            arc_obj = {
                "al": "L" if is_paralog else al_c, "vi": "L" if is_paralog else vi_c,
                "ch": "L" if is_paralog else ch_c, "de": "L" if is_paralog else de_c,
                "al_s": cur_a.get("Altai", ""), "vi_s": cur_a.get("Vindija", ""),
                "ch_s": cur_a.get("Chagyrskaya", ""), "de_s": cur_a.get("Denisova", ""),
                "lbl": lbl, "mhs_hi": mhs_hi, "cur": 1,
            }
        elif gw_a:
            # Verify hg19 liftover consistency (never infer non-ref from collapsed REF_POLY liftover!)
            h19_str = gw_a.get("hg19_coord", "")
            lift_ok = False
            h19span = 0
            if ":" in h19_str and "-" in h19_str:
                h19c, h19se = h19_str.split(":", 1)
                h19s_s, h19e_s = h19se.split("-", 1)
                if h19s_s.isdigit() and h19e_s.isdigit():
                    h19span = int(h19e_s) - int(h19s_s)
                    if h19c == c and ((hlen <= 50) == (h19span <= 50)) and (hlen <= 50 or abs(h19span - hlen) <= max(100, int(0.2 * hlen))):
                        lift_ok = True

            rs_meta = (tr.get("rs") if tr else None) or (mr.get("src") if mr else None) or (hr.get("et") if hr else None) or ""
            is_true_nonref = (hlen <= 50) and (rs_meta not in {"REF_POLY", "provirus", "HML2_PROVIRUS", "HML2_SOLO_LTR", "full_length_line1", "line1_orf", "internal_fragment"})

            # Mask len<=50 same-family nonref_herv points inside reference HERVs (eliminates 14 false-absent collisions!)
            ref_collision = False
            if is_true_nonref and cls == "HERV_Retroviridae":
                in_ref = [x for rs_, re_, x in ref_herv_by_chr.get(c, ()) if rs_ <= e and re_ >= s and (x.get("fam") == fam or "nonref_herv" in gw_a.get("srcs", "") or "rm424_hml2" in gw_a.get("srcs", ""))]
                sl_pur = ((hr or tr or {}).get("sl") or {}).get("pur", "")
                nh_chk = (hr or tr or {}).get("nh") or 0
                if in_ref and not (sl_pur == "CANONICAL_SOLO_LTR_HIGH" and nh_chk >= 50):
                    ref_collision = True

            if lift_ok and not ref_collision:
                # Parse valid genomes (skip Chagyrskaya FETCH_ERR / FETCH_TIMEOUT / UNSUPPORTED_CHR cleanly!)
                g_codes = {}
                g_stats = {}
                n_pres, n_strict_ref_abs, n_nojunc, n_empty_ok, n_empty_lo, has_clip = 0, 0, 0, 0, 0, False
                for g_key, g_name in (("al", "Altai"), ("vi", "Vindija"), ("ch", "Chagyrskaya"), ("de", "Denisova")):
                    raw_c = gw_a.get(f"{g_name}_call", "")
                    raw_s = gw_a.get(f"{g_name}_stats", "")
                    if raw_c in ("FETCH_ERR", "FETCH_TIMEOUT", "UNSUPPORTED_CHR", ""):
                        continue
                    m_st = STAT_RE.search(raw_s)
                    flk, L, R, jnc, ab = map(int, m_st.groups()) if m_st else (0, 0, 0, 0, 0)
                    if not is_true_nonref:
                        if raw_c in ("PRESENT", "HET_OR_POLYMORPHIC"):
                            n_pres += 1
                            g_codes[g_key] = "P" if raw_c == "PRESENT" else "H"
                        elif raw_c == "ABSENT":
                            n_strict_ref_abs += 1
                            g_codes[g_key] = "A"
                        elif raw_c == "ABSENT_NO_JUNC":
                            # Downgrade ABSENT_NO_JUNC under bwa aln (zero clip/DEL proof!)
                            n_nojunc += 1
                            g_codes[g_key] = "L"
                        else:
                            g_codes[g_key] = "L"
                        g_stats[g_key] = raw_s
                    else:
                        if jnc > 0:
                            has_clip = True
                        asym = max(L, R) / max(1, min(L, R))
                        ratio = (ab / flk) if flk > 0 else 0.0
                        r_note = f"{raw_s}|r={ratio:.2f}"
                        if jnc >= 3:
                            g_codes[g_key] = "P"
                        elif ab >= 5 and flk >= 20 and min(L, R) >= 3 and asym <= 4.0 and 0.05 <= ratio <= 0.35:
                            n_empty_ok += 1
                            g_codes[g_key] = "A"
                        elif ab >= 5 and flk >= 40 and ratio < 0.05:
                            n_empty_lo += 1
                            g_codes[g_key] = "H"  # Low empty ratio under bwa aln — possible carrier, needs realignment
                        else:
                            g_codes[g_key] = "L"
                        g_stats[g_key] = r_note

                if not is_true_nonref:
                    if n_pres >= 2: lbl = "Shared with archaics (>550–700 kya)"
                    elif n_pres == 1: lbl = "Detected in 1 archaic genome"
                    elif n_strict_ref_abs >= 2: lbl = "Absent in archaics (breakpoint-supported)"
                    elif n_nojunc >= 1: lbl = "No junction reads under bwa aln (unverified; realignment required)"
                    else: lbl = "Low archaic coverage / paralogous region"
                    mhs_hi = False
                else:
                    # Verify human AF, denominator, segdup, and PF-vs-(prv+sltr)/MEI consistency!
                    af_val = None
                    nh_val = 0
                    sd_ok = not ((hr or {}).get("sd") or (tr or {}).get("sd"))
                    pf_ok = True
                    if hr and hr.get("pf") is not None:
                        af_val, nh_val = float(hr["pf"]), int(hr.get("nh") or 0)
                    elif mr and mr.get("af") is not None:
                        af_val, nh_val = float(mr["af"]), int(mr.get("nh") or 0)
                    elif tr and tr.get("pf") is not None:
                        af_val, nh_val = float(tr["pf"]), int(tr.get("nh") or 0)
                        if nh_val == 0 or (((tr.get("prv") or 0) + (tr.get("sltr") or 0)) / nh_val) < 0.8 * af_val:
                            pf_ok = False
                        # Cross-check overlapping HGSVC3 MEI AF
                        for ms, me, m_ov in MEI_BY_POS.get(c, ()):
                            if abs(ms - s) <= 25 and m_ov.get("af") is not None and float(m_ov["af"]) < 0.5 * af_val:
                                pf_ok = False
                                break
                    mhs_hi = bool((not has_clip) and n_empty_ok >= 3 and sd_ok and nh_val >= 30 and pf_ok and af_val is not None and af_val >= 0.50)
                    if mhs_hi:
                        mhs_hi_cnt += 1
                    if has_clip: lbl = "Archaic breakpoint clip detected"
                    elif n_empty_ok >= 3: lbl = "Empty site at diploid ratio in Altai/Vindija/Denisova (bwa aln: cannot exclude rare 0/1 het)"
                    elif n_empty_ok == 2: lbl = "Empty site in 2 of 3 callable archaics (bwa aln)"
                    elif n_empty_lo >= 1: lbl = "Low empty-site read ratio (<5% of flanks; possible archaic carrier, recheck with bwa mem)"
                    else: lbl = "Low archaic coverage / paralogous region"

                if g_codes:
                    arc_obj = {"lbl": lbl, "mhs_hi": mhs_hi}
                    for gk in ("al", "vi", "ch", "de"):
                        if gk in g_codes:
                            arc_obj[gk] = g_codes[gk]
                            arc_obj[f"{gk}_s"] = g_stats[gk]

        # Step F: Cited literature age fallback
        lit_obj = None
        if hloc:
            short = hloc.replace("HML-2_", "").replace("_new", "").replace("_hg38", "")
            a_ent = aliases_doc["hml2_by_short_loc"].get(short)
            if a_ent and a_ent.get("subr_age_ma"):
                lit_obj = {"age": f"{a_ent['subr_age_ma']} Ma", "cit": "Subramanian et al. 2011 Retrovirology"}
        if not lit_obj:
            for k in (sub, fam):
                if k in SUBFAMILY_LIT_AGE:
                    lit_obj = {"age": SUBFAMILY_LIT_AGE[k][0], "cit": SUBFAMILY_LIT_AGE[k][1]}
                    break

        # Step G: Verified 1k-ONT 932/976 summary (strictly coordinate-matched <= 5 kb!)
        ont_obj = None
        if hloc:
            cand_ont = ont_loci.get(hloc) or ont_loci.get(hloc.replace("_new", ""))
            if cand_ont:
                oc = parse_coord_str(cand_ont.get("grch38", ""))
                coord_ok = (oc is None) or (oc[0] == c and abs(oc[1] - s) <= 5000)
                if coord_ok:
                    routed = str(cand_ont.get("route", "")).startswith("GRCh38_RESOLVED")
                    if routed:
                        ont_obj = {
                            "routed": True, "route": cand_ont["route"],
                            "n_eval": cand_ont["n_eval"], "n_sup": cand_ont["n_supported"],
                            "cf": round(cand_ont["carrier_freq"], 4),
                            "ev_r": cand_ont.get("mean_ev_reads"),
                            "cn": cand_ont.get("mean_cn_carriers"),
                            "max_cn": cand_ont.get("max_cn"),
                            "mc": cand_ont.get("n_multicopy", 0),
                            "chrY": (c == "chrY"),
                            "sp": cand_ont.get("sp_carrier_freq"),
                            "sf": cand_ont.get("struct_frac"),
                        }
                    else:
                        ont_obj = {"routed": False, "route": cand_ont.get("route", "UNRESOLVED_CONTENT_ROUTE")}

        rec = {"phylo": phylo, "sp": sp_str}
        if "1" in t2t_str:
            rec["t2t"] = t2t_str
        if hloc in HML2_SP_OVERRIDES:
            rec["cur"] = 1
        if v8_obj: rec["v8"] = v8_obj
        if ltr_obj: rec["ltr"] = ltr_obj
        if ils_obj: rec["ils"] = ils_obj
        if arc_obj: rec["arc"] = arc_obj
        if lit_obj: rec["lit"] = lit_obj
        if ont_obj: rec["ont"] = ont_obj

        evo_loci[ukey] = rec
        if hr:
            evo_by_id[hr["id"]] = ukey
            if hloc: evo_by_id[hloc] = ukey
        if tr: evo_by_id[tr["id"]] = ukey
        if mr: evo_by_id[mr["id"]] = ukey

    # Add the 17 remaining s=0 HML-2 loci (Xq21.33 and 4p16.3a now have GRCh38 coords!)
    for r in hml2:
        loc = r.get("loc") or ""
        if loc in HML2_S0_EVO and r["id"] not in evo_by_id:
            plbl, pnote, psp = HML2_S0_EVO[loc]
            rec = {"phylo": {"lbl": plbl, "note": pnote, "src": "CHM13 / curated v10"}}
            if psp:
                rec["sp"] = psp
                rec["cur"] = 1
            short = loc.replace("HML-2_", "").replace("_new", "")
            vr = v8_by_short.get(short)
            if vr and vr.get("insertion_age_median_years"):
                rhat = float(vr.get("root_split_rhat") or 9.9)
                ess = float(vr.get("root_ess") or 0.0)
                rec["v8"] = {
                    "med": round(float(vr["insertion_age_median_years"]) / 1e6, 3),
                    "lo": round(float(vr["insertion_age_lower95_years"]) / 1e6, 3),
                    "hi": round(float(vr["insertion_age_upper95_years"]) / 1e6, 3),
                    "ok": bool(rhat <= 1.05 and ess >= 200),
                }
                if vr.get("mrca_median_years"):
                    rec["v8"]["mrca"] = round(float(vr["mrca_median_years"]) / 1e6, 3)
                    rec["v8"]["mrca_lo"] = round(float(vr["mrca_lower95_years"]) / 1e6, 3)
                    rec["v8"]["mrca_hi"] = round(float(vr["mrca_upper95_years"]) / 1e6, 3)
            cand_ont = ont_loci.get(loc)
            if cand_ont:
                routed = str(cand_ont.get("route", "")).startswith("GRCh38_RESOLVED")
                rec["ont"] = {"routed": False, "route": cand_ont.get("route", "UNRESOLVED_CONTENT_ROUTE")} if not routed else {
                    "routed": True, "route": cand_ont["route"],
                    "n_eval": cand_ont["n_eval"], "n_sup": cand_ont["n_supported"],
                    "cf": round(cand_ont["carrier_freq"], 4), "ev_r": cand_ont.get("mean_ev_reads"),
                    "cn": cand_ont.get("mean_cn_carriers"), "max_cn": cand_ont.get("max_cn"),
                    "mc": cand_ont.get("n_multicopy", 0), "chrY": (r.get("c") == "chrY"),
                    "sp": cand_ont.get("sp_carrier_freq"), "sf": cand_ont.get("struct_frac"),
                }
            evo_loci[loc] = rec
            evo_by_id[r["id"]] = loc

    # Also ensure Xq21.33 gets its Bayesian v8 + curated archaic + 1k-ONT status cleanly
    xq_ukey = "chrX:94351603-94351604"
    if xq_ukey in evo_loci:
        evo_by_id["HML-2_Xq21.33"] = xq_ukey
        evo_by_id["DISCOV_HERV_K_chrX_94351603_94351604"] = xq_ukey
        vr = v8_by_short.get("Xq21.33")
        if vr and vr.get("insertion_age_median_years"):
            rhat = float(vr.get("root_split_rhat") or 9.9)
            ess = float(vr.get("root_ess") or 0.0)
            evo_loci[xq_ukey]["v8"] = {
                "med": round(float(vr["insertion_age_median_years"]) / 1e6, 3),
                "lo": round(float(vr["insertion_age_lower95_years"]) / 1e6, 3),
                "hi": round(float(vr["insertion_age_upper95_years"]) / 1e6, 3),
                "ok": bool(rhat <= 1.05 and ess >= 200),
                "mrca": round(float(vr["mrca_median_years"]) / 1e6, 3) if vr.get("mrca_median_years") else None,
                "mrca_lo": round(float(vr["mrca_lower95_years"]) / 1e6, 3) if vr.get("mrca_lower95_years") else None,
                "mrca_hi": round(float(vr["mrca_upper95_years"]) / 1e6, 3) if vr.get("mrca_upper95_years") else None,
            }
        cand_ont = ont_loci.get("HML-2_Xq21.33")
        if cand_ont:
            evo_loci[xq_ukey]["ont"] = {"routed": False, "route": cand_ont.get("route", "UNRESOLVED_CONTENT_ROUTE")}

    evo_out = {
        "_meta": {
            "build_date": "2026-12-27",
            "ucsc_orthology_version": ucsc_path.name,
            "t2t_assemblies": 8,
            "ucsc_species": 16,
            "archaic_genomes": ["Altai (52x)", "Vindija 33.19 (30x)", "Denisova 3 (30x)", "Chagyrskaya 8 (27x; curated HML-2)"],
            "archaic_loci_scored": len(archaic_all),
            "modern_human_specific_high_af": mhs_hi_cnt,
            "ont_932_done": ont_doc.get("n_done_samples", 932),
            "ont_932_total": ont_doc.get("n_total_samples", 976),
            "subfamily_synonyms": aliases_doc.get("subfamily_synonyms", {}),
        },
        "loci": evo_loci,
        "by_id": evo_by_id,
    }
    sz_evo = write_json_compact(DATA / "te_evolution_age.json.gz", evo_out)
    print(f"  Wrote te_evolution_age.json.gz: {len(evo_loci)} loci, {len(evo_by_id)} id maps, {sz_evo/1024:.1f} KB")
    print(f"    Orthology status: {dict(stat_ctr)}")
    print(f"    LTR flags: {dict(ltr_flag_ctr)}")
    print(f"    ILS / lineage loss: {dict(ils_ctr)}")
    print(f"    Modern-human-specific high-AF (AF>=50%) archaic-absent highlights: {mhs_hi_cnt}")

    # 6. Build te_sunburst_nets.json.gz (HML-2 MSAs + 11,003 HPRC Rel. 2 polymorphic TEs, normalizing 'NA' -> 'Unknown')
    hml2_sb = load_json_any(PAX / "hml2_msa_diversity_sunburst.json.gz")["loci"]
    te_sb = load_json_any(PAX / "te_vcf_diversity_sunburst.json.gz")["loci"]
    sb_loci = {}
    sb_by_id = {}

    def clean_sb(entry):
        out = {
            "n_hap": entry["n_hap"], "bp": entry["bp"], "S": entry["S"],
            "pi": entry["pi"], "theta_w": entry["theta_w"],
            "tajima_d": entry.get("tajima_d"), "tmrca_ka": entry.get("tmrca_ka"),
            "max_d_snp": entry.get("max_d_snp"), "src": entry.get("src"),
        }
        net = entry.get("net")
        if net:
            out["net"] = {
                "n_hap": net["n_hap"], "n_uniq": net["n_uniq"],
                "tail_n": net.get("tail_n", 0),
                "nodes": [
                    {"id": nd["id"], "n": nd["n"], "p": nd["p"], "s": nd["s"], "d": nd["d"], "sp": norm_sp_dict(nd.get("sp"))}
                    for nd in net.get("nodes", [])
                ],
            }
        return out

    # Add VCF sunbursts first, then HML-2 MSA sunbursts (higher depth / curated KCON priority)
    for ukey, ent in te_sb.items():
        sb_loci[ukey] = clean_sb(ent)
        if ukey in te_by_ukey: sb_by_id[te_by_ukey[ukey]["id"]] = ukey
        if ukey in mei_by_ukey: sb_by_id[mei_by_ukey[ukey]["id"]] = ukey
        if ukey in hml2_by_ukey: sb_by_id[hml2_by_ukey[ukey]["id"]] = ukey

    # Add HML-2 long-read MSA sunbursts strictly from HPRC long-read assemblies (hml2_kcon_msa) —
    # excluding short-read 1kGP VCF-derived MSAs so every locus uses uniform long-read phased assemblies!
    for k, ent in hml2_sb.items():
        if ent.get("src") != "hml2_kcon_msa":
            continue
        sb_loci[k] = clean_sb(ent)
        hr = hml2_by_short.get(k) or hml2_by_short.get(k.replace("HML-2_", ""))
        if hr:
            for id_k in [hr["id"], hr.get("loc"), f"{hr['c']}:{hr['s']}-{hr['e']}" if (hr.get("c") and (hr.get("s") or 0) > 0) else None]:
                if id_k:
                    sb_by_id[id_k] = k

    sb_out = {
        "_meta": {
            "build_date": "2026-12-27",
            "n_loci": len(sb_loci),
            "hml2_msa_loci": len(hml2_sb),
            "hprc_r2_vcf_loci": len(te_sb),
            "palette": {"AFR": "#E68A39", "AMR": "#8E63A8", "EAS": "#6A9F63", "EUR": "#5583AF", "SAS": "#D8BD4D", "Unknown": "#888888"},
        },
        "loci": sb_loci,
        "by_id": sb_by_id,
    }
    sz_sb = write_json_compact(DATA / "te_sunburst_nets.json.gz", sb_out)
    print(f"  Wrote te_sunburst_nets.json.gz: {len(sb_loci)} loci, {len(sb_by_id)} id maps, {sz_sb/1024:.1f} KB")

if __name__ == "__main__":
    main()
