#!/usr/bin/env python3
"""Build DarkGenomeDB 1000 Genomes ONT (n=1,019) diploid HERV structural-state,
sequence diversity, phasing, and ORF bundle (`docs/data/panherv_1k_ont_tier3_1019.json.gz`).

Reads 1,019-genome cohort tables from `/Users/Daniel/Documents/Gemini/PanHERV_Work/tier3_1019/`,
computes both raw and sa_tan-corrected (folding unconfirmed REF_PROVIRUS TANDEM_2x calls)
polymorphism/multi-state counts, embeds ONT's own read-depth CN support (`hdc`),
flags catalog mode-misassignment loci (`mm`) and VNTR-nested solo-LTRs (`vntr`),
and writes a compact gzipped JSON bundle strictly separated from HPRC 377/292 cohorts.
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
    dg_data = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data")
    v10_dir = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/pan_herv_github/reference_v1.0/tables")
    out_path = dg_data / "panherv_1k_ont_tier3_1019.json.gz"

    t3_sum = json.loads((src / "tier3_cohort_summary.json").read_text())
    val91 = json.loads((src / "hprc_91donor_validation_final.json").read_text())

    # Load te_loci ref_state and solo-LTR VNTR purity classes for QC flagging
    te_rs_by_id = {}
    te_span_by_id = {}
    te_loci_path = dg_data / "te_loci.json.gz"
    if te_loci_path.is_file():
        with gzip.open(te_loci_path, "rt", encoding="utf-8") as fh:
            for tx in json.load(fh):
                tid_v = tx.get("id")
                if tid_v:
                    te_rs_by_id[tid_v] = (tx.get("rs") or "").lower()
                    te_span_by_id[tid_v] = max(0, int(tx.get("e") or 0) - int(tx.get("s") or 0))

    vntr_solo_ids = set()
    solo_atlas = v10_dir / "07_polymorphic_sololtr_217_purified_atlas.tsv"
    if solo_atlas.is_file():
        with solo_atlas.open(encoding="utf-8") as fh:
            for sr in csv.DictReader(fh, delimiter="\t"):
                pc = sr.get("purity_class") or ""
                if "CANONICAL" not in pc.upper():
                    lid = sr.get("locus_id") or ""
                    if lid:
                        vntr_solo_ids.add(lid)

    # 1. Load 6,283 unified element multi-state & sequence diversity records
    elements = []
    n_called_ge500 = 0
    n_poly_maf1_raw = 0
    n_poly_maf5_raw = 0
    n_multi_ge3_10_raw = 0
    n_poly_maf1_clean = 0
    n_poly_maf5_clean = 0
    n_multi_ge3_10_clean = 0
    n_refp_poly1_clean = 0
    n_refp_poly5_clean = 0
    n_refp_multi_clean = 0
    n_mode_mismatch = 0
    n_vntr_solo = 0
    n_refp_t2x_zero_hdc = 0
    n_hml2_t1_ge10 = 0
    n_hml2_t2_ge10 = 0

    with (src / "tier3_cohort_element_summary.tsv").open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            nd = i_opt(r["n_called_donors"])
            mf_raw = f_opt(r["modal_hap_freq"]) or 0.0
            sc = json.loads(r["hap_state_counts_json"]) if r.get("hap_state_counts_json") else {}
            dip = json.loads(r["top_diploid_states_json"]) if r.get("top_diploid_states_json") else {}
            mode = r["mode"]
            ev_s = i_opt(r["eval_start"])
            ev_e = i_opt(r["eval_end"])
            ev_span = max(0, ev_e - ev_s)
            hdc = i_opt(r.get("n_high_depth_cn_donors"))
            v10_toks = [tok.strip() for tok in (r["v10_ids"] or "").split(",") if tok.strip()]

            # Flag catalog mode misassignments (to be fixed on Pax re-call)
            mm_flag = ""
            if mode == "NONREF_INSERTION":
                for tok in v10_toks:
                    rs_v = te_rs_by_id.get(tok, "")
                    sp_v = te_span_by_id.get(tok, 0)
                    if rs_v in ("solo_ltr", "provirus", "internal_fragment") and sp_v >= 150:
                        mm_flag = "REF_ELEMENT_IN_NONREF_MODE"
                        break
            elif mode == "REF_SOLO_LTR_WITH_INS" and ev_span < 150:
                mm_flag = "EMPTY_SITE_IN_REF_SOLO_MODE"
            if mm_flag:
                n_mode_mismatch += 1

            is_vntr = 1 if any(tok in vntr_solo_ids for tok in v10_toks) else 0
            if is_vntr:
                n_vntr_solo += 1

            if mode == "REF_PROVIRUS" and sc.get("TANDEM_2x", 0) > 0 and hdc == 0:
                n_refp_t2x_zero_hdc += 1

            # Compute clean non-sa_tan state counts (folding unconfirmed REF_PROVIRUS TANDEM_2x into FULL_PROVIRUS*)
            sc_clean = dict(sc)
            if mode == "REF_PROVIRUS" and "TANDEM_2x" in sc_clean:
                t2_v = sc_clean.pop("TANDEM_2x")
                fp_keys = [k for k in sc_clean if k.startswith("FULL_PROVIRUS")]
                if fp_keys:
                    top_fp = max(fp_keys, key=lambda k: sc_clean[k])
                    sc_clean[top_fp] += t2_v
                else:
                    sc_clean["FULL_PROVIRUS"] = sc_clean.get("FULL_PROVIRUS", 0) + t2_v
            tot_clean = sum(sc_clean.values())
            mf_clean = (max(sc_clean.values()) / tot_clean) if tot_clean > 0 else mf_raw
            major_raw = [k for k, v in sc.items() if v >= 10]
            major_clean = [k for k, v in sc_clean.items() if v >= 10]

            if nd >= 500:
                n_called_ge500 += 1
                if mf_raw <= 0.99:
                    n_poly_maf1_raw += 1
                if mf_raw <= 0.95:
                    n_poly_maf5_raw += 1
                if len(major_raw) >= 3:
                    n_multi_ge3_10_raw += 1
                if not mm_flag:
                    if mf_clean <= 0.99:
                        n_poly_maf1_clean += 1
                        if mode == "REF_PROVIRUS":
                            n_refp_poly1_clean += 1
                    if mf_clean <= 0.95:
                        n_poly_maf5_clean += 1
                        if mode == "REF_PROVIRUS":
                            n_refp_poly5_clean += 1
                    if len(major_clean) >= 3:
                        n_multi_ge3_10_clean += 1
                        if mode == "REF_PROVIRUS":
                            n_refp_multi_clean += 1

            h2 = i_opt(r["is_hml2"])
            t1d = i_opt(r["hml2_type1_donors"])
            t2d = i_opt(r["hml2_type2_donors"])
            t12d = i_opt(r["hml2_het_t1_t2_donors"])
            if h2 == 1 and t1d >= 10:
                n_hml2_t1_ge10 += 1
            if h2 == 1 and t2d >= 10:
                n_hml2_t2_ge10 += 1

            sp = {k: f_opt(r[f"AF_{k}"]) for k in ("AFR", "AMR", "EAS", "EUR", "SAS")}
            sc_top = dict(list(sc.items())[:5])
            dip_top = dict(list(dip.items())[:4])

            rec = {
                "id": r["t3_id"],
                "c": r["chrom"],
                "s": ev_s,
                "e": ev_e,
                "m": mode,
                "f": r["family"],
                "sub": r["subfamily"],
                "h2": h2,
                "v10": r["v10_ids"],
                "t2": r["ont_t2_ids"],
                "nd": nd,
                "nh": i_opt(r["n_called_haps"]),
                "nst": len(major_clean) if len(major_clean) >= 1 else i_opt(r["n_distinct_states"]),
                "poly": 1 if (nd >= 500 and not mm_flag and mf_clean <= 0.99) else 0,
                "multi": 1 if (nd >= 500 and not mm_flag and len(major_clean) >= 3) else 0,
                "mst": r["modal_hap_state"],
                "mf": round(mf_clean, 4),
                "paf": f_opt(r["present_af"]),
                "praf": f_opt(r["provirus_af"]),
                "slaf": f_opt(r["sololtr_af"]),
                "eaf": f_opt(r["empty_af"]),
                "taf": f_opt(r["tandem_af"]),
                "hdc": hdc,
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
            }
            if mm_flag:
                rec["mm"] = mm_flag
            if is_vntr:
                rec["vntr"] = 1
            elements.append(rec)

    # 2. Load 5,315 homopolymer-aware ONT ORF intactness records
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
            "name": "1000 Genomes ONT HERV Structural & ORF Atlas",
            "donors": t3_sum["n_samples"],
            "haplotypes": t3_sum["n_samples"] * 2,
            "superpopulations": t3_sum["superpopulation_counts"],
            "note": "Diploid sequence-level polishing, de novo het-SNP Max-Cut phasing, multi-state structural genotyping, HML-2 Type 1/Type 2 classification, and homopolymer-aware ORF calling across 1,019 1000 Genomes ONT donors (kept strictly distinct from HPRC 377/292 cohorts; unconfirmed REF_PROVIRUS TANDEM_2x split-read artifacts excluded from clean polymorphism/multi-state totals).",
        },
        "summary": {
            **t3_sum,
            "n_called_ge500_donors": n_called_ge500,
            "n_struct_poly_maf1pct": n_poly_maf1_clean,
            "n_struct_poly_maf5pct": n_poly_maf5_clean,
            "n_multistate_ge3_ge10haps": n_multi_ge3_10_clean,
            "n_ref_provirus_poly_maf1pct_clean": n_refp_poly1_clean,
            "n_ref_provirus_poly_maf5pct_clean": n_refp_poly5_clean,
            "n_ref_provirus_multistate_clean": n_refp_multi_clean,
            "n_struct_poly_maf1pct_raw_incl_satan": n_poly_maf1_raw,
            "n_struct_poly_maf5pct_raw_incl_satan": n_poly_maf5_raw,
            "n_multistate_ge3_ge10haps_raw_incl_satan": n_multi_ge3_10_raw,
            "n_ref_provirus_t2x_zero_depth_support": n_refp_t2x_zero_hdc,
            "n_catalog_mode_mismatches_flagged": n_mode_mismatch,
            "n_vntr_nested_sololtrs_flagged": n_vntr_solo,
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
    print(f"Wrote {out_path}: {len(elements)} elements, {len(orfs)} ORFs | "
          f"{len(raw)/1e6:.2f} MB raw -> {out_path.stat().st_size/1e3:.1f} KB gz")
    print("Clean summary counts:", json.dumps(bundle["summary"], indent=2))


if __name__ == "__main__":
    main()
