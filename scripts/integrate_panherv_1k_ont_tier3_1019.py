#!/usr/bin/env python3
"""Build DarkGenomeDB Pan-HERV 1KG-ONT Vienna (n=1,019) Tier 3 Sequence, Multi-State,
Phasing & Probabilistic ORF bundle (`docs/data/panherv_1k_ont_tier3_1019.json.gz`).

Reads verified 1,019-genome Tier 3 (Option B+) cohort tables from
`/Users/Daniel/Documents/Gemini/PanHERV_Work/tier3_1019/` and writes a compact,
browser-ready gzipped JSON bundle strictly separated from HPRC 377/292 cohorts.
"""

import csv
import gzip
import json
import pathlib


def f_opt(v):
    if v is None or v in ("", "NA", "."):
        return None
    try:
        return round(float(v), 4)
    except ValueError:
        return None


def i_opt(v, default=0):
    if v is None or v in ("", "NA", "."):
        return default
    try:
        return int(float(v))
    except ValueError:
        return default


def main():
    src = pathlib.Path("/Users/Daniel/Documents/Gemini/PanHERV_Work/tier3_1019")
    out_path = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data/panherv_1k_ont_tier3_1019.json.gz")

    t3_sum = json.loads((src / "tier3_cohort_summary.json").read_text())
    val91 = json.loads((src / "hprc_91donor_validation_final.json").read_text())

    # 1. Load 6,283 unified Option B+ element multi-state & sequence diversity records
    elements = []
    n_called_ge500 = 0
    n_poly_maf1 = 0
    n_poly_maf5 = 0
    n_multi_ge3_10 = 0
    n_hml2_t1_ge10 = 0
    n_hml2_t2_ge10 = 0

    with (src / "tier3_cohort_element_summary.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            nd = i_opt(r["n_called_donors"])
            mf = f_opt(r["modal_hap_freq"]) or 0.0
            sc = json.loads(r["hap_state_counts_json"]) if r.get("hap_state_counts_json") else {}
            dip = json.loads(r["top_diploid_states_json"]) if r.get("top_diploid_states_json") else {}
            major_states = [k for k, v in sc.items() if v >= 10]
            if nd >= 500:
                n_called_ge500 += 1
                if mf <= 0.99:
                    n_poly_maf1 += 1
                if mf <= 0.95:
                    n_poly_maf5 += 1
                if len(major_states) >= 3:
                    n_multi_ge3_10 += 1
            h2 = i_opt(r["is_hml2"])
            t1d = i_opt(r["hml2_type1_donors"])
            t2d = i_opt(r["hml2_type2_donors"])
            t12d = i_opt(r["hml2_het_t1_t2_donors"])
            if h2 == 1 and t1d >= 10:
                n_hml2_t1_ge10 += 1
            if h2 == 1 and t2d >= 10:
                n_hml2_t2_ge10 += 1

            sp = {k: f_opt(r[f"AF_{k}"]) for k in ("AFR", "AMR", "EAS", "EUR", "SAS")}
            # Keep top 5 haplotype states and top 4 diploid states for compact size
            sc_top = dict(list(sc.items())[:5])
            dip_top = dict(list(dip.items())[:4])

            elements.append({
                "id": r["t3_id"],
                "c": r["chrom"],
                "s": i_opt(r["eval_start"]),
                "e": i_opt(r["eval_end"]),
                "m": r["mode"],
                "f": r["family"],
                "sub": r["subfamily"],
                "h2": h2,
                "v10": r["v10_ids"],
                "t2": r["ont_t2_ids"],
                "nd": nd,
                "nh": i_opt(r["n_called_haps"]),
                "nst": len(major_states) if len(major_states) >= 1 else i_opt(r["n_distinct_states"]),
                "poly": 1 if (nd >= 500 and mf <= 0.99) else 0,
                "multi": 1 if (nd >= 500 and len(major_states) >= 3) else 0,
                "mst": r["modal_hap_state"],
                "mf": mf,
                "paf": f_opt(r["present_af"]),
                "praf": f_opt(r["provirus_af"]),
                "slaf": f_opt(r["sololtr_af"]),
                "eaf": f_opt(r["empty_af"]),
                "taf": f_opt(r["tandem_af"]),
                "sp": sp,
                "fst": f_opt(r["global_Fst"]) or 0.0,
                "mfst": f_opt(r["max_pairwise_Fst"]) or 0.0,
                "mp": r["max_Fst_pair"],
                "t1": t1d,
                "t2d": t2d,
                "t12": t12d,
                "ph": i_opt(r["n_phased_donors"]),
                "ua": i_opt(r["n_unique_alleles"]),
                "ra": i_opt(r["n_recurrent_alleles_ge2"]),
                "qv": f_opt(r["mean_allele_qv"]),
                "snps": f_opt(r["mean_snps_per_allele"]),
                "sc": sc_top,
                "dip": dip_top,
            })

    # 2. Load 5,315 probabilistic ONT-aware ORF intactness records
    orfs = []
    n_clean_poly_orf_maf5 = 0
    n_restored_ge20 = 0
    with (src / "tier3_cohort_orf_summary.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            nh = i_opt(r["n_called_haps"])
            iaf = f_opt(r["intact_af_ont"]) or 0.0
            nr = i_opt(r["n_restored_haps"])
            if r["pin_mode"].startswith("REF_EXACT_ATG") and nh >= 1000 and 0.05 <= iaf <= 0.95:
                n_clean_poly_orf_maf5 += 1
            if nr >= 20:
                n_restored_ge20 += 1
            sp = {k: f_opt(r[f"AF_INTACT_{k}"]) for k in ("AFR", "AMR", "EAS", "EUR", "SAS")}
            orfs.append({
                "oid": r["orf_id"],
                "tid": r["t3_id"],
                "v10": r["v10_locus_id"],
                "cs": r["coord_space"],
                "c": r["chrom"],
                "s": i_opt(r["orf_start"]),
                "e": i_opt(r["orf_end"]),
                "st": r["strand"],
                "ft": r["feature_name"],
                "dom": r["top_domain"],
                "pm": r["pin_mode"],
                "raa": i_opt(r["ref_aa_len"]),
                "eaa": i_opt(r["expected_aa_len"]),
                "oaa": f_opt(r["mean_obs_aa"]),
                "nh": nh,
                "ni": i_opt(r["n_intact_haps"]),
                "iaf": iaf,
                "nr": nr,
                "raf": f_opt(r["restored_af_ont"]) or 0.0,
                "saf": f_opt(r["intact_af_strict"]) or 0.0,
                "haf": f_opt(r["intact_freq_hprc_754"]),
                "ns": i_opt(r["n_nonsense_haps"]),
                "fs": i_opt(r["n_frameshift_ver_haps"]),
                "sl": i_opt(r["n_start_lost_haps"]),
                "dsl": i_opt(r["n_del_sololtr_haps"]),
                "dem": i_opt(r["n_del_empty_haps"]),
                "sp": sp,
                "fst": f_opt(r["global_Fst_intact"]) or 0.0,
                "mfst": f_opt(r["max_pairwise_Fst_intact"]) or 0.0,
                "mp": r["max_Fst_pair_intact"],
                "disr": r["top_disruptors"],
                "mot": r["retroviral_motifs"],
            })

    bundle = {
        "build_date": "2026-12-31",
        "cohort": {
            "name": "1KG-ONT Vienna Pan-HERV Tier 3 (Option B+)",
            "donors": t3_sum["n_samples"],
            "haplotypes": t3_sum["n_samples"] * 2,
            "superpopulations": t3_sum["superpopulation_counts"],
            "note": "Diploid sequence-level polishing, de novo het-SNP Max-Cut phasing, multi-state structural genotyping, HML-2 Type 1/Type 2 classification, and homopolymer-aware probabilistic ORF calling across all 1,019 1KG-ONT Vienna long-read genomes (kept strictly distinct from HPRC 377/292 cohorts).",
        },
        "summary": {
            **t3_sum,
            "n_called_ge500_donors": n_called_ge500,
            "n_struct_poly_maf1pct": n_poly_maf1,
            "n_struct_poly_maf5pct": n_poly_maf5,
            "n_multistate_ge3_ge10haps": n_multi_ge3_10,
            "n_hml2_type1_ge10donors": n_hml2_t1_ge10,
            "n_hml2_type2_ge10donors": n_hml2_t2_ge10,
            "n_clean_poly_orfs_maf5pct": n_clean_poly_orf_maf5,
            "n_restored_orfs_ge20haps": n_restored_ge20,
        },
        "hprc_91donor_validation": val91,
        "elements": elements,
        "orfs": orfs,
    }

    raw = json.dumps(bundle, separators=(",", ":")).encode("utf-8")
    with gzip.open(out_path, "wb", compresslevel=9) as fh:
        fh.write(raw)
    print(f"Wrote {out_path}: {len(elements)} Tier 3 elements, {len(orfs)} Tier 3 ORFs | "
          f"{len(raw)/1e6:.2f} MB raw -> {out_path.stat().st_size/1e3:.1f} KB gz")
    print("Clean summary counts:", json.dumps(bundle["summary"], indent=2))


if __name__ == "__main__":
    main()
