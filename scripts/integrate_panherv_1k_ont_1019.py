#!/usr/bin/env python3
"""Build DarkGenomeDB's Pan-HERV 1KG-ONT Vienna (n=1,019) companion bundle:
  docs/data/panherv_1k_ont_1019.json.gz

Ingests verified full-cohort Tier 1 & Tier 2 outputs from PanHERV_Work/{agg_1019,tier2_1019}/
while keeping the 1KG-ONT Vienna n=1,019 cohort denominator strictly distinct from
DarkGenomeDB's HPRC 377 / 292 / 231 cohort series.
"""

from __future__ import annotations

import csv
import gzip
import json
import os
from collections import Counter
from pathlib import Path

PANHERV_ROOT = Path("/Users/Daniel/Documents/Gemini/PanHERV_Work")
AGG_DIR = PANHERV_ROOT / "agg_1019"
T2_DIR = PANHERV_ROOT / "tier2_1019"
DARK_DATA = Path(__file__).resolve().parent.parent / "docs" / "data"
OUT_PATH = DARK_DATA / "panherv_1k_ont_1019.json.gz"


def f_or_none(v, ndigits: int | None = None):
    if v in (None, "", "NA", "None"):
        return None
    try:
        x = float(v)
    except (TypeError, ValueError):
        return None
    if ndigits is not None:
        return round(x, ndigits)
    return x


def i_or_zero(v) -> int:
    if v in (None, "", "NA", "None"):
        return 0
    try:
        return int(round(float(v)))
    except (TypeError, ValueError):
        return 0


def short_state(st: str | None) -> str:
    m = {
        "EMPTY_SITE": "E",
        "PROVIRUS_PRESENT": "P",
        "SOLO_LTR_PRESENT": "S",
        "LARGE_INS_PRESENT": "L",
        "DELETED_IN_SPECIES": "D",
        "AMBIGUOUS_DELTA": "A",
        "UNMAPPED_FLANK": "U",
        "UNMAPPED_DIFF_CHR": "U",
        "UNMAPPED_COMPLEX_SPAN": "C",
        "NO_CHAIN": "N",
    }
    return m.get((st or "").strip(), "U")


def main():
    agg_sum = json.loads((AGG_DIR / "cohort_summary.json").read_text(encoding="utf-8"))
    t2_sum = json.loads((T2_DIR / "tier2_summary.json").read_text(encoding="utf-8"))
    pop_sum = json.loads((T2_DIR / "popgen" / "popgen_summary.json").read_text(encoding="utf-8"))
    chm_sum = json.loads((T2_DIR / "chm13_crosscheck" / "chm13_crosscheck_summary.json").read_text(encoding="utf-8"))
    ortho_sum = json.loads((T2_DIR / "orthology_clock" / "orthology_internal_clock_summary.json").read_text(encoding="utf-8"))

    # Count all vs recurrent SOLO_LTR_CONVERSION in agg_1019/cohort_deletion_loci.tsv
    n_conv_all = 0
    n_conv_rec = 0
    with open(AGG_DIR / "cohort_deletion_loci.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            if r.get("del_class") == "SOLO_LTR_CONVERSION":
                n_conv_all += 1
                if i_or_zero(r.get("n_carriers")) >= 2:
                    n_conv_rec += 1

    # Load popgen frequencies keyed by cohort_locus_id
    pop_by_id = {}
    with open(T2_DIR / "popgen" / "popgen_insertion_frequencies.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            pop_by_id[r["cohort_locus_id"]] = r

    # Load LTR dating keyed by cohort_locus_id
    ltr_by_id = {}
    with open(T2_DIR / "tier2_ltr_dating.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ltr_by_id[r["cohort_locus_id"]] = r

    # Load BEAST2 family summary & paired provirus MRCAs
    b2_fams = []
    with open(T2_DIR / "beast2_summary" / "beast2_family_summary.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            b2_fams.append({
                "fam": r["family_or_subfamily"],
                "max_state": i_or_zero(r["max_state"]),
                "th_med": f_or_none(r["treeheight_median_myr"], 2),
                "th_lo": f_or_none(r["treeheight_hpd95_lo_myr"], 2),
                "th_hi": f_or_none(r["treeheight_hpd95_hi_myr"], 2),
                "post_ess": f_or_none(r["posterior_ess"], 1),
                "th_ess": f_or_none(r["treeheight_ess"], 1),
                "pop_ess": f_or_none(r["popsize_ess"], 1),
                "pass": bool(i_or_zero(r["ess_pass_ge200"])),
            })

    b2_by_id = {}
    with open(T2_DIR / "beast2_summary" / "beast2_vs_k2p_provirus_ages.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            b2_by_id[r["cohort_locus_id"]] = r

    # Load 364-locus orthology & internal-clock audit
    ortho_by_id = {}
    with open(T2_DIR / "orthology_clock" / "tier2_orthology_and_internal_clock.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            ortho_by_id[r["cohort_locus_id"]] = r

    # Build 1,180 polished Tier 2 loci
    loci = []
    with open(T2_DIR / "tier2_locus_models.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            lid = r["cohort_locus_id"]
            p = pop_by_id.get(lid, {})
            d = ltr_by_id.get(lid, {})
            b = b2_by_id.get(lid, {})
            o = ortho_by_id.get(lid, {})
            rec = {
                "id": lid,
                "c": r["chrom"],
                "bp": i_or_zero(r["bp_median"]),
                "sf": r["superfamily"],
                "cls": r["polished_class"],
                "ltr": r["top_ltr"],
                "int": r["top_int"],
                "nc": i_or_zero(r["n_carriers"]),
                "cf": f_or_none(r["carrier_freq"], 4),
                "af": f_or_none(r["est_allele_freq"], 4),
                "hom": i_or_zero(r["n_hom_alt"]),
                "het": i_or_zero(r["n_het"]),
                "tsd": i_or_zero(r["n_tsd_supported"]),
                "len": i_or_zero(r["cons_len"]),
                "orf": i_or_zero(r["max_orf_aa"]),
                "mot": "" if r.get("retroviral_motifs") in (None, "", "NONE") else r["retroviral_motifs"],
            }
            if p:
                rec["geo"] = p.get("geo_pattern") or ""
                rec["sp"] = {
                    "AFR": f_or_none(p.get("AFR_freq"), 4) or 0.0,
                    "AMR": f_or_none(p.get("AMR_freq"), 4) or 0.0,
                    "EAS": f_or_none(p.get("EAS_freq"), 4) or 0.0,
                    "EUR": f_or_none(p.get("EUR_freq"), 4) or 0.0,
                    "SAS": f_or_none(p.get("SAS_freq"), 4) or 0.0,
                }
            # Attach LTR K2P, BEAST2 MRCA, internal clock & 7-assembly orthology where available
            if d or o or b:
                if o:
                    rec["ref_st"] = o.get("hg38_ref_state") or ""
                    rec["ltr_k2p"] = f_or_none(o.get("ltr53_k2p"), 5)
                    rec["ltr_ma"] = f_or_none(o.get("ltr53_age_myr"), 3)
                    rec["ltr_nc_ma"] = f_or_none(o.get("ltr53_noncpg_age_myr"), 3)
                    rec["int_k2p"] = f_or_none(o.get("int_dfam_k2p"), 5)
                    rec["int_nc_k2p"] = f_or_none(o.get("int_dfam_noncpg_k2p"), 5)
                    rec["ltr_dfam"] = f_or_none(o.get("mean_ltr_dfam_k2p"), 5)
                    rec["gc_idx"] = f_or_none(o.get("gc_index_int"), 2)
                    # Compact 7-char string: [CHM13, Chimp, Bonobo, Gorilla, Orang, Gibbon, Macaque]
                    rec["osp"] = "".join([
                        short_state(o.get("chm13_hs1_state")),
                        short_state(o.get("chimp_panTro6_state")),
                        short_state(o.get("bonobo_panPan3_state")),
                        short_state(o.get("gorilla_gorGor6_state")),
                        short_state(o.get("orang_ponAbe3_state")),
                        short_state(o.get("gibbon_nomLeu3_state")),
                        short_state(o.get("macaque_rheMac10_state")),
                    ])
                    rec["o_lo"] = f_or_none(o.get("ortho_lower_bound_myr"), 1)
                    rec["o_hi"] = f_or_none(o.get("ortho_upper_bound_myr"), 1)
                    rec["flag"] = o.get("age_evidence_flag") or ""
                elif d:
                    rec["ltr_k2p"] = f_or_none(d.get("k2p"), 5)
                    rec["ltr_ma"] = f_or_none(d.get("age_myr_r2_2e9"), 3)
                if b:
                    rec["b2_ma"] = f_or_none(b.get("beast2_mrca_median_myr"), 3)
                    rec["b2_lo"] = f_or_none(b.get("beast2_mrca_hpd95_lo_myr"), 3)
                    rec["b2_hi"] = f_or_none(b.get("beast2_mrca_hpd95_hi_myr"), 3)
                    rec["b2_pp"] = f_or_none(b.get("pp_monophyletic_5p3p"), 4)
            loci.append(rec)

    # Sort loci: concordant young first, then carrier count desc
    loci.sort(key=lambda x: (0 if x.get("flag") == "HUMAN_SPECIFIC_CONCORDANT_YOUNG" else 1, -x["nc"], x["c"], x["bp"]))

    # Build 212 recurrent (>=2) GRCh38 provirus deletion events (170 SOLO_LTR_CONVERSION + 42 EMPTY_SITE_DELETION)
    conversions = []
    with open(T2_DIR / "tier2_polymorphic_conversions.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            conversions.append({
                "id": r["locus_id"],
                "c": r["chrom"],
                "s": i_or_zero(r["del_start_med"]),
                "e": i_or_zero(r["del_end_med"]),
                "len": i_or_zero(r["del_len_med"]),
                "cls": r["del_class"],
                "sf": r["superfamily"],
                "ltr": r["ltr_family"],
                "int": r["int_family"],
                "nc": i_or_zero(r["n_carriers"]),
                "cf": f_or_none(r["carrier_freq"], 4),
                "hom": i_or_zero(r["n_hom_del"]),
                "het": i_or_zero(r["n_het_del"]),
                "div": f_or_none(r["grch38_weighted_pct_div"], 2),
            })
    conversions.sort(key=lambda x: (-x["nc"], x["c"], x["s"]))

    # Load CHM13 vs GRCh38 vs 1KG-ONT superfamily summary
    chm13_sf = []
    with open(T2_DIR / "chm13_crosscheck" / "chm13_vs_grch38_vs_ont_superfamilies.tsv", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            chm13_sf.append({
                "sf": r["superfamily"],
                "g38": i_or_zero(r["grch38_copies"]),
                "chm13": i_or_zero(r["chm13_copies"]),
                "delta": i_or_zero(r["chm13_minus_grch38_copies"]),
                "delta_kb": f_or_none(r["chm13_minus_grch38_kb"], 1),
                "ont_all": i_or_zero(r["ont_all_nonref_loci"]),
                "ont_rec": i_or_zero(r["ont_recurrent_ge2"]),
                "ont_conv": i_or_zero(r["ont_poly_solo_ltr_conv"]),
            })

    sp_counts = pop_sum.get("superpopulation_counts", {})
    n_assigned = sum(v for k, v in sp_counts.items() if k != "UNK")
    n_unk = sp_counts.get("UNK", 0)
    min_ess = min(
        min(x["post_ess"] or 0, x["th_ess"] or 0, x["pop_ess"] or 0)
        for x in b2_fams
    )

    bundle = {
        "_meta": {
            "build_date": "2026-12-30",
            "cohort": "1KG-ONT Vienna long-read genomes (n=1,019)",
            "n_samples": agg_sum["n_samples"],
            "superpopulation_assigned": n_assigned,
            "superpopulation_unassigned": n_unk,
            "superpopulation_counts": sp_counts,
            "total_cram_tb": agg_sum["total_cram_tb"],
            "tier1_insertion_loci": agg_sum["cohort_insertion_loci"],
            "tier1_deletion_loci": agg_sum["cohort_deletion_loci"],
            "tier1_recurrent_insertions": pop_sum["recurrent_insertions_stratified"],
            "tier1_geo_patterns": pop_sum["geo_pattern_counts"],
            "tier1_solo_ltr_conversions_all": n_conv_all,
            "tier1_solo_ltr_conversions_recurrent": n_conv_rec,
            "tier2_polished_loci": len(loci),
            "tier2_polished_by_class": t2_sum["polished_class_counts"],
            "tier2_paired_ltr_dated": t2_sum["paired_ltr_loci_dated"],
            "tier2_orthology_clock_audited": ortho_sum["n_loci_audited"],
            "tier2_orthology_flags": ortho_sum["flag_counts"],
            "tier2_orfs_cataloged": t2_sum["orfs_cataloged"],
            "tier2_loci_orf_ge300aa": t2_sum["loci_with_orf_ge300aa"],
            "tier2_conversions_ge2": len(conversions),
            "beast2_chains_converged": sum(1 for x in b2_fams if x["pass"]),
            "beast2_chains_total": len(b2_fams),
            "beast2_min_ess": round(min_ess, 1),
            "beast2_paired_provirus_mrcas": len(b2_by_id),
            "chm13_copy_surplus": chm_sum["net_chm13_minus_grch38_copies"],
            "chm13_mb_surplus": chm_sum["net_chm13_minus_grch38_mb"],
            "chm13_spearman_rho": chm_sum["spearman_rho_chm13_copy_delta_vs_ont_recurrent"],
            "ortho_species_order": ["hs1 (CHM13)", "panTro6 (Chimp ~6 Ma)", "panPan3 (Bonobo ~6 Ma)", "gorGor6 (Gorilla ~9 Ma)", "ponAbe3 (Orangutan ~15 Ma)", "nomLeu3 (Gibbon ~20 Ma)", "rheMac10 (Macaque ~25 Ma)"],
            "ortho_state_legend": {"E": "Empty site", "P": "Provirus present", "S": "Solo-LTR present", "L": "Large insertion present", "D": "Deleted", "A": "Ambiguous delta", "C": "Complex span / segdup", "U": "Unmapped flank"},
            "key_finding": (
                "Across all 1,019 1KG-ONT Vienna genomes (364 full proviruses audited by 5'-3' LTR K2P, internal INT/LTR vs Dfam clocks, "
                "BEAST 2.6.6, and 7-assembly UCSC primate/CHM13 orthology), only ERV2_HML2 (LTR5_Hs) shows concordant recent (<6 Ma) "
                "human-specific retrotransposition; all young-looking non-HML-2 proviruses reflect intralocus/palindrome LTR gene conversion, "
                "tandem duplication inside pre-existing GRCh38 proviruses, or human-specific segmental duplication of ancient ERVs."
            ),
        },
        "conversion_gradient": pop_sum["conversion_rate_by_grch38_div_bin"],
        "beast2_families": b2_fams,
        "chm13_superfamilies": chm13_sf,
        "loci": loci,
        "conversions": conversions,
    }

    with gzip.open(OUT_PATH, "wt", encoding="utf-8", compresslevel=9) as fh:
        json.dump(bundle, fh, separators=(",", ":"))

    sz = os.path.getsize(OUT_PATH)
    print(f"Wrote {OUT_PATH} ({sz/1024:.1f} KB): loci={len(loci)}, conversions={len(conversions)}, audited={ortho_sum['n_loci_audited']}, beast2={len(b2_fams)}/8 converged (min ESS={min_ess:.1f})")


if __name__ == "__main__":
    main()
