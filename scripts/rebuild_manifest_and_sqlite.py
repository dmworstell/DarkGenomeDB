#!/usr/bin/env python3
"""
Rebuild DarkGenomeDB summary.json, api/darkgenomedb.sqlite, and dated docs/data/manifest.json
directly from the live static files in docs/data/ (single source of truth).
"""
import gzip
import hashlib
import json
import os
import re
import sqlite3
import subprocess
from collections import Counter

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
DATA = os.path.join(DOCS, "data")
SQLITE_PATH = os.path.join(ROOT, "api", "darkgenomedb.sqlite")
BUILD_DATE = "2026-12-31"


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def load_json(name):
    p = os.path.join(DATA, name)
    if name.endswith(".gz"):
        with gzip.open(p, "rt", encoding="utf-8") as f:
            return json.load(f)
    with open(p, "r", encoding="utf-8") as f:
        return json.load(f)


def compute_release_short_id():
    """Deterministic 8-hex-char release ID covering all data files and UI assets (without circular stamps)."""
    h = hashlib.sha256()
    for fname in sorted(os.listdir(DATA)):
        if fname in ("manifest.json", "summary.json"):
            continue
        fp = os.path.join(DATA, fname)
        if os.path.isfile(fp):
            h.update(f"data/{fname}:{sha256_file(fp)}\n".encode("utf-8"))
    herv_dir = os.path.join(DATA, "shards", "herv")
    if os.path.isdir(herv_dir):
        for fn in sorted(os.listdir(herv_dir)):
            if fn.endswith(".json.gz"):
                fp = os.path.join(herv_dir, fn)
                h.update(f"shards/herv/{fn}:{sha256_file(fp)}\n".encode("utf-8"))
    expr_rec = os.path.join(DATA, "expr", "expr_build_receipt.json")
    if os.path.isfile(expr_rec):
        h.update(f"expr/expr_build_receipt.json:{sha256_file(expr_rec)}\n".encode("utf-8"))
    for rel in ("index.html", os.path.join("css", "style.css"), os.path.join("js", "app.js"), os.path.join("js", "expr.js")):
        fp = os.path.join(DOCS, rel)
        if os.path.isfile(fp):
            with open(fp, "r", encoding="utf-8") as fh:
                txt = fh.read()
            txt = re.sub(r"(\?(?:r=[0-9a-f]{8}|t=[0-9]+))", "?r=__REL__", txt)
            txt = re.sub(r"(const PAN_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])", r"\1__REL__\2", txt)
            h.update(f"ui/{rel}:{hashlib.sha256(txt.encode('utf-8')).hexdigest()}\n".encode("utf-8"))
    return h.hexdigest()[:8]


def stamp_ui_assets(short_id, release_id):
    for rel in ("index.html", os.path.join("js", "app.js"), os.path.join("js", "expr.js")):
        fp = os.path.join(DOCS, rel)
        if not os.path.isfile(fp):
            continue
        with open(fp, "r", encoding="utf-8") as fh:
            orig = fh.read()
        updated = re.sub(r"\?(?:r=[0-9a-f]{8}|t=[0-9]+)", f"?r={short_id}", orig)
        if rel.endswith("app.js"):
            updated = re.sub(
                r"(const PAN_RELEASE_ID\s*=\s*['\"])[^'\"]*(['\"])",
                rf"\g<1>{release_id}\2",
                updated,
            )
            updated = re.sub(
                r"(const PAN_BUILD_DATE\s*=\s*['\"])[^'\"]*(['\"])",
                rf"\g<1>{BUILD_DATE}\2",
                updated,
            )
        if updated != orig:
            with open(fp, "w", encoding="utf-8") as fh:
                fh.write(updated)
def count_fasta(path):
    n = 0
    with open(path, "r", encoding="utf-8", errors="replace") as f:
        for ln in f:
            if ln.startswith(">"):
                n += 1
    return n


def rebuild_sqlite(ncorfs, te_loci, te_orfs, poly_traits, noncoding, epigenome, hml2_all=None, nonref_herv=None, panherv_1k_ont=None, panherv_t3=None):
    if os.path.exists(SQLITE_PATH):
        os.remove(SQLITE_PATH)
    conn = sqlite3.connect(SQLITE_PATH)
    cur = conn.cursor()

    cur.executescript("""
    CREATE TABLE ncorfs (
        id TEXT NOT NULL, track TEXT NOT NULL, orf_class TEXT, sym TEXT, ensg TEXT, chrom TEXT,
        start INTEGER, end INTEGER, strand TEXT, aa_len INTEGER, ref_aa INTEGER, start_codon TEXT,
        intact_pct REAL, refprot_pct REAL, afr REAL, amr REAL, eas REAL, eur REAL, sas REAL,
        max_gap REAL, sv INTEGER, edits TEXT, cancer TEXT, gtex REAL, seq TEXT,
        PRIMARY KEY (id, track)
    );
    CREATE TABLE te_loci (
        locus_id TEXT PRIMARY KEY, chrom TEXT, start INTEGER, end INTEGER, strand TEXT,
        element_class TEXT, family TEXT, subfamily TEXT, gene_symbol TEXT, ref_state TEXT,
        n_haps INTEGER, presence_freq REAL, n_provirus INTEGER, n_solo_ltr INTEGER,
        n_pfam_features INTEGER, features TEXT, top_af REAL, top_fst REAL, top_r2 REAL,
        any_gwas INTEGER, any_qtl INTEGER
    );
    CREATE TABLE te_orfs (
        record_uid TEXT PRIMARY KEY,
        locus_id TEXT, chrom TEXT, start INTEGER, end INTEGER, strand TEXT,
        element_class TEXT, family TEXT, subfamily TEXT, gene_symbol TEXT, feature TEXT, domain TEXT,
        ref_aa INTEGER, modal_aa INTEGER, max_aa INTEGER, n_intact INTEGER, total_haps INTEGER,
        intact_freq REAL, denom_source TEXT, denom_flag TEXT, nh_753_ref INTEGER, denom_note TEXT,
        n_restored INTEGER, n_lost INTEGER, is_poly INTEGER,
        af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL, global_fst REAL,
        tier TEXT, canon_aa INTEGER, n_intact_full INTEGER, n_partial INTEGER,
        n_fragment INTEGER, freq_intact_full REAL, l1_dual_intact_rc_haps INTEGER
    );
    CREATE TABLE poly_traits (
        trait_id TEXT PRIMARY KEY, locus_id TEXT, category TEXT, chrom TEXT, start INTEGER, end INTEGER,
        element_class TEXT, family TEXT, subfamily TEXT, feature TEXT, allele_def TEXT,
        af_all REAL, af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL,
        global_fst REAL, pop_spec TEXT, tag_snp TEXT, tag_r2 REAL, tag_tier TEXT,
        n_gwas INTEGER, top_gwas TEXT, n_qtl INTEGER, top_qtl TEXT
    );
    CREATE TABLE noncoding_genes (
        ensg TEXT PRIMARY KEY, sym TEXT, biotype TEXT, has_ribo INTEGER, chrom TEXT,
        start INTEGER, end INTEGER, strand TEXT, bp INTEGER, gtex_som_med REAL,
        gtex_max_tis TEXT, gtex_testis REAL, tcga_norm_p90 REAL, best_cancer TEXT,
        best_pct REAL, top_cancers TEXT
    );
    CREATE TABLE epigenome (
        modality TEXT, trait_id TEXT, element_class TEXT, family TEXT, subfamily TEXT,
        chrom TEXT, pos INTEGER, af_all REAL, effect_size REAL, pval TEXT, qval TEXT, notes TEXT
    );
    CREATE TABLE hml2_all_grch38 (
        locus_id TEXT PRIMARY KEY, chrom TEXT, start INTEGER, end INTEGER, strand TEXT,
        cytoband TEXT, subfamily TEXT, structure_type TEXT, exonic_bp INTEGER, span_bp INTEGER,
        mean_div REAL, sv_n INTEGER, del_af REAL, del_bp INTEGER, ins_af REAL, ins_bp INTEGER,
        vcf_nh INTEGER, washu_del INTEGER, washu_ins INTEGER, hiding_prv_nh INTEGER,
        reduced_nh INTEGER, polym_class TEXT
    );
    CREATE TABLE nonref_herv (
        cluster_id TEXT PRIMARY KEY, chrom TEXT, start INTEGER, end INTEGER,
        is_hml2 INTEGER, element_class TEXT, subfamily TEXT, n_sources INTEGER,
        sources TEXT, n_haps INTEGER, n_present INTEGER, max_len INTEGER,
        modal_len INTEGER, members TEXT, notes TEXT
    );
    CREATE TABLE panherv_1k_ont (
        locus_id TEXT PRIMARY KEY, chrom TEXT, bp_median INTEGER, superfamily TEXT,
        polished_class TEXT, top_ltr TEXT, top_int TEXT, n_carriers INTEGER,
        carrier_freq REAL, est_allele_freq REAL, n_hom INTEGER, n_het INTEGER,
        n_tsd INTEGER, cons_len INTEGER, max_orf_aa INTEGER, motifs TEXT,
        geo_pattern TEXT, af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL,
        hg38_ref_state TEXT, ltr53_k2p REAL, ltr53_age_myr REAL, ltr53_noncpg_age_myr REAL,
        beast2_mrca_myr REAL, beast2_hpd_lo REAL, beast2_hpd_hi REAL, beast2_pp_mono REAL,
        int_dfam_k2p REAL, int_dfam_noncpg_k2p REAL, ltr_dfam_k2p REAL, gc_index_int REAL,
        ortho_7sp TEXT, ortho_lo_myr REAL, ortho_hi_myr REAL, age_evidence_flag TEXT
    );
    CREATE TABLE panherv_1k_ont_conv (
        locus_id TEXT NOT NULL, chrom TEXT, start INTEGER, end INTEGER,
        del_len INTEGER, del_class TEXT NOT NULL, superfamily TEXT, ltr_family TEXT,
        int_family TEXT, n_carriers INTEGER, carrier_freq REAL,
        n_hom_del INTEGER, n_het_del INTEGER, grch38_pct_div REAL,
        PRIMARY KEY (locus_id, del_class)
    );
    CREATE TABLE panherv_t3_elements (
        t3_id TEXT PRIMARY KEY, chrom TEXT, eval_start INTEGER, eval_end INTEGER,
        mode TEXT, family TEXT, subfamily TEXT, is_hml2 INTEGER, v10_ids TEXT,
        ont_t2_ids TEXT, n_called_donors INTEGER, n_called_haps INTEGER,
        n_distinct_states INTEGER, is_poly_maf1 INTEGER, is_multistate INTEGER,
        modal_hap_state TEXT, modal_hap_freq REAL, present_af REAL,
        provirus_af REAL, sololtr_af REAL, empty_af REAL, tandem_af REAL,
        af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL,
        global_fst REAL, max_pairwise_fst REAL, max_fst_pair TEXT,
        hml2_t1 INTEGER, hml2_t2 INTEGER, hml2_t12 INTEGER,
        n_phased_donors INTEGER, n_unique_alleles INTEGER, n_recurrent_alleles INTEGER,
        mean_allele_qv REAL, mean_snps_per_allele REAL,
        hap_state_counts_json TEXT, top_diploid_states_json TEXT
    );
    CREATE TABLE panherv_t3_orfs (
        orf_id TEXT PRIMARY KEY, t3_id TEXT, v10_locus_id TEXT, coord_space TEXT,
        chrom TEXT, orf_start INTEGER, orf_end INTEGER, strand TEXT,
        feature_name TEXT, top_domain TEXT, pin_mode TEXT,
        ref_aa_len INTEGER, expected_aa_len INTEGER, mean_obs_aa REAL,
        n_called_haps INTEGER, n_intact_haps INTEGER, intact_af_ont REAL,
        n_restored_haps INTEGER, restored_af_ont REAL, intact_af_strict REAL,
        intact_freq_hprc_754 REAL, n_nonsense_haps INTEGER, n_frameshift_ver_haps INTEGER,
        n_start_lost_haps INTEGER, n_del_sololtr_haps INTEGER, n_del_empty_haps INTEGER,
        af_afr REAL, af_amr REAL, af_eas REAL, af_eur REAL, af_sas REAL,
        global_fst REAL, max_pairwise_fst REAL, max_fst_pair TEXT,
        top_disruptors TEXT, retroviral_motifs TEXT
    );
    """)

    cur.executemany(
        "INSERT INTO ncorfs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("id"), x.get("track") or "", x.get("cls"), x.get("sym"), x.get("ensg"),
                x.get("c"), x.get("s"), x.get("e"), x.get("st"), x.get("aa"), x.get("ref_aa"),
                x.get("sc"), x.get("intact"), x.get("refprot"), x.get("afr"), x.get("amr"),
                x.get("eas"), x.get("eur"), x.get("sas"), x.get("gap"), x.get("sv"),
                x.get("edits"), x.get("cancer"), x.get("gtex"), x.get("seq"),
            )
            for x in ncorfs
        ],
    )
    cur.executemany(
        "INSERT INTO te_loci VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("id"), x.get("c"), x.get("s"), x.get("e"), x.get("st"), x.get("cls"),
                x.get("fam"), x.get("sub"), x.get("gn"), x.get("rs"), x.get("nh"), x.get("pf"),
                x.get("prv"), x.get("sltr"), x.get("nf"), x.get("ft"), x.get("af"), x.get("fst"),
                x.get("r2"), x.get("gw"), x.get("qtl"),
            )
            for x in te_loci
        ],
    )
    cur.executemany(
        "INSERT INTO te_orfs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("uid") or f"teorf:{x.get('lid')}:{x.get('ft')}:{x.get('c')}:{x.get('s')}-{x.get('e')}:{x.get('st') or '.'}",
                x.get("lid"), x.get("c"), x.get("s"), x.get("e"), x.get("st"), x.get("cls"),
                x.get("fam"), x.get("sub"), x.get("gn"), x.get("ft"), x.get("dom"),
                x.get("ref_aa"), x.get("mod_aa"), x.get("max_aa"), x.get("n_int"), x.get("nh"),
                x.get("freq"), x.get("nh_src"), x.get("nh_flag"), x.get("nh_753"), x.get("nh_note"),
                x.get("n_res"), x.get("n_lost"), x.get("poly"), x.get("afr"), x.get("amr"),
                x.get("eas"), x.get("eur"), x.get("sas"), x.get("fst"),
                x.get("tier"), x.get("canon_aa"), x.get("n_full"), x.get("n_part"),
                x.get("n_frag"), x.get("freq_full"), x.get("l1_rc"),
            )
            for x in te_orfs
        ],
    )
    cur.executemany(
        "INSERT INTO poly_traits VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("tid"), x.get("lid"), x.get("cat"), x.get("c"), x.get("s"), x.get("e"),
                x.get("cls"), x.get("fam"), x.get("sub"), x.get("ft"), x.get("def"),
                x.get("af"), x.get("afr"), x.get("amr"), x.get("eas"), x.get("eur"), x.get("sas"),
                x.get("fst"), x.get("pspec"), x.get("tag"), x.get("r2"), x.get("ttier"),
                x.get("ngw"), x.get("tgw"), x.get("nqtl"), x.get("tqtl"),
            )
            for x in poly_traits
        ],
    )
    cur.executemany(
        "INSERT INTO noncoding_genes VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("ensg"), x.get("sym"), x.get("bt"), x.get("ribo"), x.get("c"),
                x.get("s"), x.get("e"), x.get("st"), x.get("bp"), x.get("gtex"),
                x.get("gtis"), x.get("tes"), x.get("tnorm"), x.get("bc"), x.get("bpct"),
                x.get("top"),
            )
            for x in noncoding
        ],
    )
    cur.executemany(
        "INSERT INTO epigenome VALUES (?,?,?,?,?,?,?,?,?,?,?,?)",
        [
            (
                x.get("mod"), x.get("tid"), x.get("cls"), x.get("fam"), x.get("sub"),
                x.get("c"), x.get("pos"), x.get("af"), x.get("eff"), x.get("p"),
                x.get("q"), x.get("notes"),
            )
            for x in epigenome
        ],
    )

    if hml2_all:
        cur.executemany(
            "INSERT INTO hml2_all_grch38 VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            [
                (
                    x.get("id"), x.get("c"), x.get("s"), x.get("e"), x.get("st"),
                    x.get("cb"), x.get("sub"), x.get("stype"), x.get("ex_bp"), x.get("span_bp"),
                    x.get("div"), x.get("sv_n"), x.get("del_af"), x.get("del_bp"), x.get("ins_af"),
                    x.get("ins_bp"), x.get("vcf_nh"), x.get("w_del"), x.get("w_ins"),
                    x.get("hid_nh"), x.get("red_nh"), x.get("pcls"),
                )
                for x in hml2_all
            ],
        )
    if nonref_herv:
        cur.executemany(
            "INSERT INTO nonref_herv VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
            [
                (
                    x.get("id"), x.get("c"), x.get("s"), x.get("e"),
                    1 if x.get("hml2") else 0, x.get("cls"), x.get("sub"), x.get("nsrc"),
                    ",".join(x.get("srcs") or []) if isinstance(x.get("srcs"), list) else (x.get("srcs") or ""),
                    x.get("nh"), x.get("np"), x.get("max_len"), x.get("mod_len"),
                    x.get("members"), x.get("notes"),
                )
                for x in nonref_herv
            ],
        )
    if isinstance(panherv_1k_ont, dict):
        ph_loci = panherv_1k_ont.get("loci", [])
        if ph_loci:
            cur.executemany(
                "INSERT INTO panherv_1k_ont VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                [
                    (
                        x.get("id"), x.get("c"), x.get("bp"), x.get("sf"),
                        x.get("cls"), x.get("ltr"), x.get("int"), x.get("nc"),
                        x.get("cf"), x.get("af"), x.get("hom"), x.get("het"),
                        x.get("tsd"), x.get("len"), x.get("orf"), x.get("mot") or "",
                        x.get("geo") or "",
                        (x.get("sp") or {}).get("AFR"), (x.get("sp") or {}).get("AMR"),
                        (x.get("sp") or {}).get("EAS"), (x.get("sp") or {}).get("EUR"),
                        (x.get("sp") or {}).get("SAS"),
                        x.get("ref_st") or "", x.get("ltr_k2p"), x.get("ltr_ma"), x.get("ltr_nc_ma"),
                        x.get("b2_ma"), x.get("b2_lo"), x.get("b2_hi"), x.get("b2_pp"),
                        x.get("int_k2p"), x.get("int_nc_k2p"), x.get("ltr_dfam"), x.get("gc_idx"),
                        x.get("osp") or "", x.get("o_lo"), x.get("o_hi"), x.get("flag") or "",
                    )
                    for x in ph_loci
                ],
            )
        ph_conv = panherv_1k_ont.get("conversions", [])
        if ph_conv:
            cur.executemany(
                "INSERT INTO panherv_1k_ont_conv VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                [
                    (
                        x.get("id"), x.get("c"), x.get("s"), x.get("e"),
                        x.get("len"), x.get("cls"), x.get("sf"), x.get("ltr"),
                        x.get("int"), x.get("nc"), x.get("cf"),
                        x.get("hom"), x.get("het"), x.get("div"),
                    )
                    for x in ph_conv
                ],
            )
    if isinstance(panherv_t3, dict):
        t3_els = panherv_t3.get("elements", [])
        if t3_els:
            cur.executemany(
                "INSERT INTO panherv_t3_elements VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                [
                    (
                        x.get("id"), x.get("c"), x.get("s"), x.get("e"),
                        x.get("m"), x.get("f"), x.get("sub"), x.get("h2"),
                        x.get("v10") or "", x.get("t2") or "",
                        x.get("nd"), x.get("nh"), x.get("nst"), x.get("poly"), x.get("multi"),
                        x.get("mst"), x.get("mf"), x.get("paf"),
                        x.get("praf"), x.get("slaf"), x.get("eaf"), x.get("taf"),
                        (x.get("sp") or {}).get("AFR"), (x.get("sp") or {}).get("AMR"),
                        (x.get("sp") or {}).get("EAS"), (x.get("sp") or {}).get("EUR"),
                        (x.get("sp") or {}).get("SAS"),
                        x.get("fst"), x.get("mfst"), x.get("mp") or "",
                        x.get("t1"), x.get("t2d"), x.get("t12"),
                        x.get("ph"), x.get("ua"), x.get("ra"),
                        x.get("qv"), x.get("snps"),
                        json.dumps(x.get("sc") or {}, separators=(",", ":")),
                        json.dumps(x.get("dip") or {}, separators=(",", ":")),
                    )
                    for x in t3_els
                ],
            )
        t3_orfs = panherv_t3.get("orfs", [])
        if t3_orfs:
            cur.executemany(
                "INSERT INTO panherv_t3_orfs VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)",
                [
                    (
                        x.get("oid"), x.get("tid"), x.get("v10") or "", x.get("cs"),
                        x.get("c"), x.get("s"), x.get("e"), x.get("st"),
                        x.get("ft"), x.get("dom") or "", x.get("pm"),
                        x.get("raa"), x.get("eaa"), x.get("oaa"),
                        x.get("nh"), x.get("ni"), x.get("iaf"),
                        x.get("nr"), x.get("raf"), x.get("saf"),
                        x.get("haf"), x.get("ns"), x.get("fs"),
                        x.get("sl"), x.get("dsl"), x.get("dem"),
                        (x.get("sp") or {}).get("AFR"), (x.get("sp") or {}).get("AMR"),
                        (x.get("sp") or {}).get("EAS"), (x.get("sp") or {}).get("EUR"),
                        (x.get("sp") or {}).get("SAS"),
                        x.get("fst"), x.get("mfst"), x.get("mp") or "",
                        x.get("disr") or "", x.get("mot") or "",
                    )
                    for x in t3_orfs
                ],
            )

    cur.executescript("""
    CREATE INDEX idx_te_chrom ON te_loci(chrom, start);
    CREATE INDEX idx_te_fam ON te_loci(family);
    CREATE INDEX idx_teorf_lid ON te_orfs(locus_id);
    CREATE INDEX idx_teorf_tier ON te_orfs(tier);
    CREATE INDEX idx_tr_fst ON poly_traits(global_fst);
    CREATE INDEX idx_nc_id ON ncorfs(id);
    CREATE INDEX idx_nc_sym ON ncorfs(sym);
    CREATE INDEX idx_nc_cls ON ncorfs(orf_class);
    CREATE INDEX idx_ncg_sym ON noncoding_genes(sym);
    CREATE INDEX idx_ncg_bt ON noncoding_genes(biotype);
    CREATE INDEX idx_hml2all_chrom ON hml2_all_grch38(chrom, start);
    CREATE INDEX idx_hml2all_stype ON hml2_all_grch38(structure_type);
    CREATE INDEX idx_hml2all_pcls ON hml2_all_grch38(polym_class);
    CREATE INDEX idx_nonref_chrom ON nonref_herv(chrom, start);
    CREATE INDEX idx_nonref_cls ON nonref_herv(element_class);
    CREATE INDEX idx_ph1k_chrom ON panherv_1k_ont(chrom, bp_median);
    CREATE INDEX idx_ph1k_sf ON panherv_1k_ont(superfamily);
    CREATE INDEX idx_ph1k_flag ON panherv_1k_ont(age_evidence_flag);
    CREATE INDEX idx_ph1kc_chrom ON panherv_1k_ont_conv(chrom, start);
    CREATE INDEX idx_ph1kc_sf ON panherv_1k_ont_conv(superfamily);
    CREATE INDEX idx_pht3e_chrom ON panherv_t3_elements(chrom, eval_start);
    CREATE INDEX idx_pht3e_fam ON panherv_t3_elements(family);
    CREATE INDEX idx_pht3e_hml2 ON panherv_t3_elements(is_hml2);
    CREATE INDEX idx_pht3e_multi ON panherv_t3_elements(is_multistate);
    CREATE INDEX idx_pht3e_fst ON panherv_t3_elements(global_fst);
    CREATE INDEX idx_pht3o_tid ON panherv_t3_orfs(t3_id);
    CREATE INDEX idx_pht3o_chrom ON panherv_t3_orfs(chrom, orf_start);
    CREATE INDEX idx_pht3o_pm ON panherv_t3_orfs(pin_mode);
    CREATE INDEX idx_pht3o_fst ON panherv_t3_orfs(global_fst);
    """)
    conn.commit()
    conn.close()


def main():
    donors = load_json("donors_377.json")
    hml2 = load_json("hml2_322.json")
    te_loci = load_json("te_loci.json.gz")
    te_orfs = load_json("te_orfs_16013.json.gz")
    rescued = load_json("rescued_orfs.json.gz")
    poly_traits = load_json("poly_traits.json.gz")
    l1 = load_json("line1_catalog.json.gz")
    sololtr_raw = load_json("sololtr_217.json")
    gwas = load_json("gwas_qtl_441.json")
    epigenome = load_json("epigenome_76.json")
    ncorfs = load_json("ncorfs.json.gz")
    noncoding = load_json("noncoding_1992.json.gz")
    mei = load_json("mei_alu_sva.json.gz")
    mirna = load_json("mirnas_1918.json.gz")
    lncrna = load_json("lncrna_te_exons.json.gz")
    pseudogenes = load_json("pseudogenes_te.json.gz")
    fasta_cat = load_json("fasta_catalog.json")
    fiberseq = load_json("fiberseq_fire.json.gz")
    hap_div = load_json("hap_diversity.json.gz")
    hml2_depth = load_json("hml2_depth_cnv.json")
    segdup_depth = load_json("segdup_depth_cnv.json.gz")
    hml2_gtex = load_json("hml2_gtex_burn2022.json.gz")
    cytobands = load_json("cytobands_hg38.json")
    hml2_all = load_json("rm424_all_hml2_1259.json.gz") if os.path.isfile(os.path.join(DATA, "rm424_all_hml2_1259.json.gz")) else []
    nonref_herv = load_json("nonref_herv_473.json.gz") if os.path.isfile(os.path.join(DATA, "nonref_herv_473.json.gz")) else []
    hml2_rebuild = load_json("hml2_rebuild_754hap.json.gz") if os.path.isfile(os.path.join(DATA, "hml2_rebuild_754hap.json.gz")) else {}
    audit_removed = load_json("rebuild_20261217_audit_removed_orfs.json.gz") if os.path.isfile(os.path.join(DATA, "rebuild_20261217_audit_removed_orfs.json.gz")) else {}
    rebuild_receipt = load_json("rebuild_20261217_receipt.json") if os.path.isfile(os.path.join(DATA, "rebuild_20261217_receipt.json")) else {}
    expr_dir = os.path.join(DATA, "expr")
    expr_receipt = {}
    if os.path.isfile(os.path.join(expr_dir, "expr_build_receipt.json")):
        with open(os.path.join(expr_dir, "expr_build_receipt.json"), "r", encoding="utf-8") as fh:
            expr_receipt = json.load(fh)
    tandem_doc = load_json("tandem_754hap_locus_summary.json.gz") if os.path.isfile(os.path.join(DATA, "tandem_754hap_locus_summary.json.gz")) else {}
    cons_doc = load_json("te_cons_profiles.json.gz") if os.path.isfile(os.path.join(DATA, "te_cons_profiles.json.gz")) else {}
    nhrep_doc = load_json("nonherv_te_repeats.json.gz") if os.path.isfile(os.path.join(DATA, "nonherv_te_repeats.json.gz")) else {}
    kidney_doc = load_json("public_kidney_medulla_herv_tpm.json.gz") if os.path.isfile(os.path.join(DATA, "public_kidney_medulla_herv_tpm.json.gz")) else {}
    evo_doc = load_json("te_evolution_age.json.gz") if os.path.isfile(os.path.join(DATA, "te_evolution_age.json.gz")) else {}
    sb_doc = load_json("te_sunburst_nets.json.gz") if os.path.isfile(os.path.join(DATA, "te_sunburst_nets.json.gz")) else {}
    hm_doc = load_json("hap_members.json.gz") if os.path.isfile(os.path.join(DATA, "hap_members.json.gz")) else {}
    hm_mei_doc = load_json("hap_members_mei.json.gz") if os.path.isfile(os.path.join(DATA, "hap_members_mei.json.gz")) else {}
    pm_doc = load_json("provirus_expr_mech.json.gz") if os.path.isfile(os.path.join(DATA, "provirus_expr_mech.json.gz")) else {}
    ph1k_doc = load_json("panherv_1k_ont_1019.json.gz") if os.path.isfile(os.path.join(DATA, "panherv_1k_ont_1019.json.gz")) else {}
    ph1k_t3_doc = load_json("panherv_1k_ont_tier3_1019.json.gz") if os.path.isfile(os.path.join(DATA, "panherv_1k_ont_tier3_1019.json.gz")) else {}
    old_summary = load_json("summary.json")

    # Deduplication accounting matching docs/js/app.js
    hml2_ids = {x["id"] for x in hml2}
    for x in hml2:
        for lid in (x.get("leg") or []):
            if lid:
                hml2_ids.add(lid)
    te_overlap_hml2 = sum(1 for x in te_loci if x["id"] in hml2_ids)
    te_unique = len(te_loci) - te_overlap_hml2

    lnc_ensg = {(x.get("ensg") or "").split(".")[0] for x in lncrna}
    pg_ensg = {(x.get("ensg") or "").split(".")[0] for x in pseudogenes}
    ncg_overlap_lnc_or_pg = sum(
        1 for x in noncoding if ((x.get("ensg") or "").split(".")[0] in lnc_ensg or (x.get("ensg") or "").split(".")[0] in pg_ensg)
    )
    ncg_unique = len(noncoding) - ncg_overlap_lnc_or_pg

    # Also ignore PAN_BUILD_DATE stamp noise if needed (already equals BUILD_DATE)
    tandem_array_classes = {
        "SINGLE_TO_TANDEM_POLYMORPHIC",
        "TRUE_DIRECT_TANDEM_POLYMORPHIC",
        "TRUE_DIRECT_TANDEM_FIXED",
        "SEGDUP_ARRAY_POLYMORPHIC",
        "SEGDUP_ARRAY_FIXED",
    }
    def _tandem_clade_compat(t_clade, t_sub, rec_kind, rec_id, rec_raw):
        if not t_clade:
            return True
        if t_clade == "HML-2":
            return rec_kind == "hml2" or bool(re.search(r"HML-?2|HERVK-int|LTR5", f"{rec_id} {rec_raw.get('sub', '')}", re.I))
        if rec_kind == "hml2":
            return False
        hay = f"{rec_id} {rec_raw.get('sub', '')} {rec_raw.get('fam', '')} {rec_raw.get('rm424_clade', '')}".upper()
        tc = t_clade.upper()
        ts = re.sub(r"-INT$", "", (t_sub or "").upper())
        m = re.match(r"^HML-(\d+)$", tc)
        if m:
            n = m.group(1)
            if re.search(rf"HML-?{n}\b", hay):
                return True
            return {"1": "HERVK14", "3": "HERVK9", "4": "HERVK13", "8": "HERVK11", "9": "HERVK14C"}.get(n, "") in hay if n in {"1", "3", "4", "8", "9"} else False
        pats = {
            "HERV-H": r"HERV-?H|LTR7", "HERV-W": r"HERV-?W|HERV17|ERVW", "HERV-E": r"HERV-?E|HARLEQUIN|LTR2",
            "HERV-9": r"HERV-?9|LTR12", "HERV-I": r"HERV-?I", "HERV-R": r"HERV-?R\b|ERV3-1\b",
            "HERV-S71": r"HERV-?S71", "ERVL": r"ERVL|HERV-?L|MER68", "ERVL-MALR": r"MALR|THE1|MLT1|MST",
            "PRIMA4": r"PRIMA4", "MER4/HERV-4": r"MER4|HERV-?4|LOR1", "MER41": r"MER41", "HUERS": r"HUERS",
        }
        if tc in pats:
            return bool(re.search(pats[tc], hay))
        if ts and len(ts) >= 4 and ts in hay:
            return True
        tc_norm = re.sub(r"[^A-Z0-9]", "", tc)
        fam_norm = re.sub(r"[^A-Z0-9]", "", (rec_raw.get("fam") or "").upper())
        return bool(tc_norm and tc not in ("ERV1-OTHER", "ERVK-OTHER") and fam_norm == tc_norm)

    herv_by_chr = {}
    for x in hml2:
        if x.get("c") and (x.get("s") or 0) > 0:
            herv_by_chr.setdefault(x["c"], []).append(["hml2", x["id"], x["s"], x.get("e") or x["s"], x, False])
    for x in te_loci:
        if x["id"] in hml2_ids:
            continue
        if x.get("cls") == "HERV_Retroviridae" and x.get("c") and (x.get("s") or 0) > 0:
            herv_by_chr.setdefault(x["c"], []).append(["locus", x["id"], x["s"], x.get("e") or x["s"], x, False])
    tandem_classified = 0
    tandem_attached = 0
    tandem_standalone = 0
    for t in (tandem_doc.get("loci", []) if isinstance(tandem_doc, dict) else []):
        if t.get("classification") not in tandem_array_classes:
            continue
        tandem_classified += 1
        is_chm13 = bool(t.get("ref_build") and t.get("ref_build") != "GRCh38")
        cands = [] if is_chm13 else [
            c for c in herv_by_chr.get(t.get("chrom"), [])
            if not c[5] and max(c[3], c[2]) >= t["start"] and c[2] <= t["end"]
            and _tandem_clade_compat(t.get("clade"), t.get("subfamily"), c[0], c[1], c[4])
        ]
        if cands:
            cands.sort(key=lambda c: (
                (0 if c[0] == "hml2" else 1) if t.get("clade") == "HML-2" else 0,
                -(min(max(c[3], c[2]), t["end"]) - max(c[2], t["start"])),
            ))
            cands[0][5] = True
            tandem_attached += 1
        else:
            tandem_standalone += 1

    browser_loci_base = (
        len(hml2) + te_unique + len(mei) + len(mirna) + len(lncrna) + len(pseudogenes) + len(ncorfs) + ncg_unique + len(epigenome)
    )
    browser_loci_total = browser_loci_base + tandem_standalone

    # HML-2 CNV breakdown
    hml2_with_cnv = [x for x in hml2 if x.get("cnv")]
    hml2_phys = [x for x in hml2_with_cnv if x["cnv"].get("scope") == "physical_locus"]
    hml2_unloc = [x for x in hml2_with_cnv if x["cnv"].get("scope") != "physical_locus"]
    hml2_phys_dual = sum(1 for x in hml2_phys if (x["cnv"].get("prv") or 0) > 0 and (x["cnv"].get("sltr") or 0) > 0)
    hml2_multicopy = sum(1 for x in hml2_with_cnv if (x["cnv"].get("mc") or 0) > 0 or (x["cnv"].get("max_cp") or 0) > 1)
    hml2_folded_sl = sum(1 for x in hml2 if x.get("sl"))
    te_folded_sl = sum(1 for x in te_loci if x.get("sl"))

    # Donors breakdown
    sp_counts = Counter(d.get("sp") or "NA" for d in donors)
    donors_unassigned = sp_counts.get("NA", 0) + sp_counts.get("UNK", 0) + sp_counts.get("", 0)
    donors_assigned = len(donors) - donors_unassigned

    # MEI Alu+SVA count
    alu_sva_cnt = sum(1 for x in mei if (x.get("cls") or "").upper() in ("ALU", "SVA") or (x.get("sub") or "").upper().startswith(("ALU", "SVA")))

    # ncorfs breakdown
    ncorf_tracks = Counter(x.get("track") for x in ncorfs)
    ncorf_distinct_ids = len({x["id"] for x in ncorfs})
    ncorf_dup_ids = len(ncorfs) - ncorf_distinct_ids

    # TE classes / families / traits
    te_cls_counts = dict(sorted(Counter(x.get("cls") for x in te_loci).items()))
    te_fam_counts = dict(Counter(x.get("fam") for x in te_loci).most_common(12))
    trait_cat_counts = dict(sorted(Counter(x.get("cat") for x in poly_traits).items()))
    tag_tier_counts = dict(sorted(Counter(x.get("ttier") for x in poly_traits).items()))
    l1_rc_cnt = sum(1 for x in l1 if x.get("tier") == "FULL_DUAL_INTACT_RC")

    # Rebuild SQLite with composite PK on ncorfs(id, track)
    rebuild_sqlite(ncorfs, te_loci, te_orfs, poly_traits, noncoding, epigenome, hml2_all, nonref_herv, ph1k_doc, ph1k_t3_doc)

    # Verify SQLite row counts immediately
    conn = sqlite3.connect(SQLITE_PATH)
    sqlite_counts = {
        tbl: conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
        for tbl in ("ncorfs", "te_loci", "te_orfs", "poly_traits", "noncoding_genes", "epigenome", "hml2_all_grch38", "nonref_herv", "panherv_1k_ont", "panherv_1k_ont_conv", "panherv_t3_elements", "panherv_t3_orfs")
    }
    conn.close()

    # Rebuild deterministic browse_bootstrap.json.gz (exact first 50 rows + facets, no release_id) before hashing
    boot_script = os.path.join(ROOT, "scripts", "build_browse_bootstrap.mjs")
    if os.path.isfile(boot_script):
        subprocess.run(["node", boot_script], check=True)

    release_short_id = compute_release_short_id()
    release_id = f"{BUILD_DATE}-{release_short_id}"
    stamp_ui_assets(release_short_id, release_id)
    te_orfs_withheld = sum(1 for x in te_orfs if x.get("nh") is None)
    te_orfs_src_counts = dict(sorted(Counter(x.get("nh_src") or "unknown" for x in te_orfs).items()))
    te_orfs_by_tier = dict(sorted(Counter(x.get("tier") or "UNCLASSIFIED" for x in te_orfs).items()))
    nonref_by_class = dict(sorted(Counter(x.get("cls") or "UNKNOWN" for x in nonref_herv).items()))
    rc_after = rebuild_receipt.get("after_counts", {})
    sex_counts_754 = rebuild_receipt.get("sex_counts_754hap") or {"X": 556, "Y": 185, "XY_BOTH": 5, "AMBIG_NONE": 8}

    # Rebuild summary.json (no fake semantic portal version; use build_date + content release_id)
    new_summary = {
        "build_date": BUILD_DATE,
        "release_id": release_id,
        "release_short_id": release_short_id,
        "status": "Pre-alpha research build",
        "cohorts": {
            "domain_survey_377": {
                "donors": len(donors),
                "superpopulation_assigned": donors_assigned,
                "superpopulation_unassigned": donors_unassigned,
                "superpopulation_counts": dict(sorted(sp_counts.items())),
                "max_autosomal_haplotypes": 754,
                "max_chrX_haplotypes": 561,
                "max_chrY_haplotypes": 190,
                "sex_counts_754hap": sex_counts_754,
                "source": "HPRC Release 2-3 phased assemblies (Pan-HERV & retroelement pangenome survey; 690 R3 + 64 R2; HG002 normalized; strictly sex-gated)",
            },
            "hml2_rebuild_754": {
                "donors": 377,
                "max_autosomal_haplotypes": 754,
                "max_chrX_haplotypes": 561,
                "max_chrY_haplotypes": 190,
                "loci_scored": len(hml2_rebuild.get("loci", [])),
                "ms293_overlap_donors": 232,
                "source": "Authoritative 754-haplotype HML-2 KCON caller (orf_analysis_rec8467.py, Rec exon-2 8410..8467) + DNA-verified structure classification (97 CHM13 canonical + 5 GRCh38-native canonical + 15 non-ref HML-2 candidates)",
            },
            "hml2_structural_292": {
                "donors": 292,
                "autosomal_haplotypes": 584,
                "summaries_total": len(hml2_with_cnv),
                "localized_structural_summaries": len(hml2_phys),
                "physical_loci_dual_provirus_and_sololtr": hml2_phys_dual,
                "unlocalized_buckets_excluded": len(hml2_unloc),
                "unlocalized_bucket_ids": sorted(x.get("loc") or x["id"] for x in hml2_unloc),
                "source": "Artifact-filtered HML-2 structural & canonical translation-route series (293-donor human_sample_frame.tsv comprises 232 donors overlapping HPRC-377 plus 61 HGSVC3-only donors; retained alongside hml2_rebuild_754 for exact manuscript parity)",
            },
            "hprc_r2_graph_231": {
                "diploid_assemblies": 231,
                "haplotypes": 462,
                "haplotypes_with_chm13": 463,
                "max_chrX_haplotypes": 346,
                "max_chrY_haplotypes": 116,
                "source": "HPRC Release 2 minigraph-cactus graph & GENCODE Phase-I Ribo-seq ORF genotyping",
            },
            "panherv_1k_ont_1019": {
                "donors": ph1k_doc.get("_meta", {}).get("n_samples", 1019),
                "haplotypes": ph1k_doc.get("_meta", {}).get("n_samples", 1019) * 2,
                "superpopulation_assigned": ph1k_doc.get("_meta", {}).get("superpopulation_assigned", 1006),
                "superpopulation_unassigned": ph1k_doc.get("_meta", {}).get("superpopulation_unassigned", 13),
                "superpopulation_counts": ph1k_doc.get("_meta", {}).get("superpopulation_counts", {}),
                "tier1_insertion_loci": ph1k_doc.get("_meta", {}).get("tier1_insertion_loci", 0),
                "tier1_deletion_loci": ph1k_doc.get("_meta", {}).get("tier1_deletion_loci", 0),
                "tier2_polished_loci": len(ph1k_doc.get("loci", [])) if isinstance(ph1k_doc, dict) else 0,
                "tier2_conversions_ge2": len(ph1k_doc.get("conversions", [])) if isinstance(ph1k_doc, dict) else 0,
                "tier2_orthology_clock_audited": ph1k_doc.get("_meta", {}).get("tier2_orthology_clock_audited", 0),
                "beast2_chains_converged": ph1k_doc.get("_meta", {}).get("beast2_chains_converged", 0),
                "tier3_elements": len(ph1k_t3_doc.get("elements", [])) if isinstance(ph1k_t3_doc, dict) else 0,
                "tier3_orfs": len(ph1k_t3_doc.get("orfs", [])) if isinstance(ph1k_t3_doc, dict) else 0,
                "tier3_called_ge500_donors": (ph1k_t3_doc.get("summary") or {}).get("n_called_ge500_donors", 0),
                "tier3_struct_poly_maf1pct": (ph1k_t3_doc.get("summary") or {}).get("n_struct_poly_maf1pct", 0),
                "tier3_struct_poly_maf5pct": (ph1k_t3_doc.get("summary") or {}).get("n_struct_poly_maf5pct", 0),
                "tier3_multistate_ge3_ge10haps": (ph1k_t3_doc.get("summary") or {}).get("n_multistate_ge3_ge10haps", 0),
                "tier3_clean_poly_orfs_maf5pct": (ph1k_t3_doc.get("summary") or {}).get("n_clean_poly_orfs_maf5pct", 0),
                "tier3_restored_orfs_ge20haps": (ph1k_t3_doc.get("summary") or {}).get("n_restored_orfs_ge20haps", 0),
                "tier3_unique_sequence_alleles": (ph1k_t3_doc.get("summary") or {}).get("total_unique_sequence_alleles", 0),
                "tier3_recurrent_sequence_alleles_ge2": (ph1k_t3_doc.get("summary") or {}).get("total_recurrent_sequence_alleles_ge2", 0),
                "tier3_hprc_91donor_validation": ph1k_t3_doc.get("hprc_91donor_validation", {}),
                "overlap_hprc377": 91,
                "overlap_hml2_292": 58,
                "overlap_hgsvc3": 16,
                "overlap_any_hprc_hgsvc3": 107,
                "unique_non_hprc377": 928,
                "unique_non_hml2_292": 961,
                "unique_non_any": 912,
                "source": "1000 Genomes ONT long-read HERV discovery, structural genotyping, sequence diversity, and ORF survey (1,019 donors; 2,038 autosomal haplotypes; 91 overlap HPRC-377, 58 overlap HML-2 292, 107 overlap HPRC+HGSVC3; shared donors excluded from independent per-locus 1000G ONT frequency bars and reserved for live HiFi vs. ONT concordance QC)",
            },
        },
        "counts": {
            "browser_catalog_records": browser_loci_total,
            "browser_catalog_records_excluding_standalone_tandem": browser_loci_base,
            "tandem_herv_classified_arrays": tandem_classified,
            "tandem_herv_attached_records": tandem_attached,
            "tandem_herv_standalone_records": tandem_standalone,
            "hml2_records": len(hml2),
            "hml2_with_structural_summary": len(hml2_with_cnv),
            "hml2_localized_structural_summaries": len(hml2_phys),
            "hml2_physical_dual_prv_sltr": hml2_phys_dual,
            "hml2_unlocalized_buckets": len(hml2_unloc),
            "hml2_multicopy_loci": hml2_multicopy,
            "te_loci": len(te_loci),
            "te_loci_overlapping_hml2_deduped": te_overlap_hml2,
            "te_loci_unique_in_browser": te_unique,
            "pfam_te_orfs_optional": len(te_orfs),
            "pfam_te_orfs_withheld_denom": te_orfs_withheld,
            "pfam_te_orfs_denom_sources": te_orfs_src_counts,
            "te_orfs_by_tier": te_orfs_by_tier,
            "rm424_all_hml2_primary": len(hml2_all),
            "nonref_herv_clusters": len(nonref_herv),
            "nonref_herv_by_class": nonref_by_class,
            "rm424_stitched_herv_primary": rc_after.get("rm424_stitched_herv_primary"),
            "rm424_stitched_herv_total": rc_after.get("rm424_stitched_herv_total"),
            "rm424_total_te_rows": rc_after.get("rm424_total_te_rows"),
            "rescued_te_orfs": len(rescued),
            "poly_traits": len(poly_traits),
            "line1_coding": len(l1),
            "line1_rc": l1_rc_cnt,
            "sololtr_folded_total": len(sololtr_raw),
            "sololtr_folded_into_hml2": hml2_folded_sl,
            "sololtr_folded_into_te_loci": te_folded_sl,
            "mei_alu_sva_total": len(mei),
            "mei_alu_and_sva": alu_sva_cnt,
            "mirnas": len(mirna),
            "lncrnas": len(lncrna),
            "pseudogenes": len(pseudogenes),
            "noncoding_transcripts": len(noncoding),
            "noncoding_overlap_lnc_or_pg_deduped": ncg_overlap_lnc_or_pg,
            "noncoding_unique_in_browser": ncg_unique,
            "ncorf_records": len(ncorfs),
            "ncorf_distinct_ids": ncorf_distinct_ids,
            "ncorf_shared_id_across_tracks": ncorf_dup_ids,
            "gwas_qtl_links": len(gwas),
            "epigenome_leads": len(epigenome),
            "fasta_sequences": len(fasta_cat),
            "hml2_depth_cnv_loci": len(hml2_depth),
            "segdup_depth_cnv_loci": len(segdup_depth.get("loci", {})),
            "fiberseq_fire_loci": len(fiberseq.get("loci", {})),
            "expr_rc3_groups": expr_receipt.get("n_groups", 0),
            "expr_rc3_samples_ok": expr_receipt.get("n_samples_ok", 0),
            "expr_rc3_features_indexed": expr_receipt.get("n_features_indexed_web", 0),
            "expr_rc3_features_full_pax": expr_receipt.get("n_features_full_pax", 0),
            "expr_rc3_exon_tx_links": expr_receipt.get("n_exon_tx_links", 0),
            "expr_rc3_cancer_junctions_retro": expr_receipt.get("n_cancer_junctions_retro", 0),
            "expr_rc3_cancer_cassette_exons_retro": expr_receipt.get("n_cancer_cassette_exons_retro", 0),
            "tandem_herv_754hap_loci": len(tandem_doc.get("loci", [])) if isinstance(tandem_doc, dict) else 0,
            "public_kidney_herv_rows": len(kidney_doc.get("herv_rows", [])) if isinstance(kidney_doc, dict) else 0,
            "te_evolution_age_loci": len(evo_doc.get("loci", {})) if isinstance(evo_doc, dict) else 0,
            "te_sunburst_loci": len(sb_doc.get("loci", {})) if isinstance(sb_doc, dict) else 0,
            "panherv_1k_ont_loci": len(ph1k_doc.get("loci", [])) if isinstance(ph1k_doc, dict) else 0,
            "panherv_1k_ont_conversions": len(ph1k_doc.get("conversions", [])) if isinstance(ph1k_doc, dict) else 0,
            "panherv_1k_ont_audited_proviruses": ph1k_doc.get("_meta", {}).get("tier2_orthology_clock_audited", 0) if isinstance(ph1k_doc, dict) else 0,
            "panherv_1k_ont_tier1_insertions": ph1k_doc.get("_meta", {}).get("tier1_insertion_loci", 0) if isinstance(ph1k_doc, dict) else 0,
            "panherv_1k_ont_tier1_deletions": ph1k_doc.get("_meta", {}).get("tier1_deletion_loci", 0) if isinstance(ph1k_doc, dict) else 0,
            "panherv_1k_ont_beast2_converged": ph1k_doc.get("_meta", {}).get("beast2_chains_converged", 0) if isinstance(ph1k_doc, dict) else 0,
            "panherv_1k_ont_tier3_elements": len(ph1k_t3_doc.get("elements", [])) if isinstance(ph1k_t3_doc, dict) else 0,
            "panherv_1k_ont_tier3_orfs": len(ph1k_t3_doc.get("orfs", [])) if isinstance(ph1k_t3_doc, dict) else 0,
            "panherv_1k_ont_tier3_unique_alleles": (ph1k_t3_doc.get("summary") or {}).get("total_unique_sequence_alleles", 0),
            "panherv_1k_ont_tier3_recurrent_alleles": (ph1k_t3_doc.get("summary") or {}).get("total_recurrent_sequence_alleles_ge2", 0),
            "panherv_1k_ont_tier3_multistate_ge3_10": (ph1k_t3_doc.get("summary") or {}).get("n_multistate_ge3_ge10haps", 0),
            "panherv_1k_ont_tier3_clean_poly_orfs_maf5": (ph1k_t3_doc.get("summary") or {}).get("n_clean_poly_orfs_maf5pct", 0),
        },
        "ncorf_tracks": dict(sorted(ncorf_tracks.items())),
        "sqlite_table_counts": sqlite_counts,
        "te_classes": te_cls_counts,
        "top_families": te_fam_counts,
        "tag_tiers": tag_tier_counts,
        "trait_categories": trait_cat_counts,
        "hap_membership_coverage": (hm_doc.get("_meta") or {}).get("withheld_summary", {}),
        "bed_coordinate_convention": {
            "format": "0-based half-open GRCh38 [chromStart, chromEnd) for BED6 and BED9 (IGV/UCSC); 1-based closed [start_hg38, end_hg38] for TSV/CSV.",
            "hgsvc3_ref_poly_2178": (
                "Exact deleted reference element span with the shared 1-bp leading VCF anchor base stripped "
                "(1-based [POS+1, POS+SVLEN], BED [POS, POS+SVLEN), exact span == |SVLEN|; e.g., "
                "chr12-129099799-DEL-221 -> chr12:129099798-129100019 = 221 bp)."
            ),
            "hgsvc3_nonref_12612": (
                "2-bp GRCh38 breakpoint-flanking window [POS-1, POS+1) straddling the 0-bp insertion site "
                "between 1-based POS and POS+1 for IGV/UCSC display (e.g., chr1-683234-INS-2747 -> "
                "chr1:683232-683234 = 2 bp; inserted length 2,747 bp is reported in catalog/TSV)."
            ),
            "other_nonref_insertions": (
                "Follow each upstream catalog's GRCh38 breakpoint interval converted via [start-1, max(start, end)) "
                "(1-bp point marker when start == end, e.g., DISCOV_LINE_1_chr5_148202757_148202757 -> "
                "chr5:148202756-148202757 = 1 bp; 2-bp window when end == start + 1)."
            ),
        },
    }
    if "noncoding_biotypes" in old_summary:
        new_summary["noncoding_biotypes"] = dict(sorted(Counter(x.get("bt") for x in noncoding).items()))
    if "gencode_orf_types" in old_summary:
        new_summary["gencode_orf_types"] = old_summary["gencode_orf_types"]
    if "mechanistic_leads" in old_summary:
        new_summary["mechanistic_leads"] = old_summary["mechanistic_leads"]

    summary_path = os.path.join(DATA, "summary.json")
    with open(summary_path, "w", encoding="utf-8") as f:
        json.dump(new_summary, f, indent=2)
        f.write("\n")

    # Build file manifest with exact counts, record units, releases, and SHA-256
    file_specs = {
        "hml2_322.json": ("HML-2 catalog record", "HML-2 pangenome catalog (GRCh38 / T2T-CHM13; 28 solo-LTRs folded in; filename retains legacy 322)", len(hml2)),
        "te_loci.json.gz": ("TE structural locus (pre-dedup)", f"RepeatMasker + retro.hg38.v1 + HPRC Rel. 2-3 (185 solo-LTRs folded in; {te_overlap_hml2} IDs overlap hml2_322.json; ghost CHM13-coord 8q24.3c removed)", len(te_loci)),
        "te_orfs_16013.json.gz": ("Pfam-verified non-HML-2 TE ATG-ORF (optional layer)", "Pan-HERV HPRC Rel. 2-3 (377 donors / sex-gated 754 haps: A=754, X=561, Y=190; min 100 aa strict-ATG + Pfam with canonical-length tiers; HML-2 & cross-sex artifacts removed; filename retains legacy 16013)", len(te_orfs)),
        "hml2_rebuild_754hap.json.gz": ("754-haplotype HML-2 KCON locus summary", "Authoritative KCON Rec 8467 caller (orf_analysis_rec8467.py) + DNA-verified structure classification across 754 HPRC Rel. 2-3 haplotypes (102 canonical + 15 non-ref HML-2 candidates)", len(hml2_rebuild.get("loci", []))),
        "rm424_all_hml2_1259.json.gz": ("GRCh38 primary HML-2 locus (RepeatMasker 4.2.4)", "All GRCh38 primary LTR5_Hs/LTR5A/LTR5B/HERVK-int proviruses, remnants & solo-LTRs from RM 4.2.4 / patched CONS-Dfam_4.0, genotyped vs HPRC v2.0 MC wave VCF + WashU MEI + hml2_scan 754 haps", len(hml2_all)),
        "nonref_herv_473.json.gz": ("non-reference retroelement insertion cluster", f"Deduplicated non-reference clusters across 6 sources (HML-2: {nonref_by_class.get('HML-2',0)}, other HERV/LTR: {nonref_by_class.get('HERV_LTR',0)}, net-new Rel. 3 LINE-1: {nonref_by_class.get('LINE-1',0)})", len(nonref_herv)),
        "rebuild_20261217_audit_removed_orfs.json.gz": ("archived removed legacy te_orfs row", "Audit archive of legacy HML-2 automated Pfam rows (261) and pure cross-sex artifact rows (13) removed from te_orfs_16013.json.gz", len(audit_removed.get("rows", []))),
        "rebuild_20261217_receipt.json": ("HPC rebuild verification receipt", "Tufts Pax 2026-12-17 rebuild before/after counts, upstream versions, and applied fixes", 1),
        "rescued_orfs.json.gz": ("GRCh38-disrupted rescued TE ORF", "Pan-HERV HPRC Rel. 2-3 reference-baseline rescue summary (len >= 1.15x ref AND >= 30 aa longer)", len(rescued)),
        "poly_traits.json.gz": ("polymorphic retroelement trait", "Pan-HERV HPRC Rel. 2-3 + 1KGP 30x LD tagging", len(poly_traits)),
        "line1_catalog.json.gz": ("LINE-1 locus", "Pan-HERV HPRC Rel. 2-3 LINE-1 catalog (1,318 dual-intact RC)", len(l1)),
        "sololtr_217.json": ("folded solo-LTR archive record", "Folded into hml2_322.json (28) and te_loci.json.gz (185); kept for backward compatibility (filename retains legacy 217)", len(sololtr_raw)),
        "mei_alu_sva.json.gz": ("polymorphic MEI (Alu/SVA/L1)", "HGSVC3 phased callset + ENCODE v3 cCRE / TFBS", len(mei)),
        "mirnas_1918.json.gz": ("human miRNA locus", "GENCODE / miRBase GRCh38 with RepeatMasker TE overlap & ENCODE v3", len(mirna)),
        "lncrna_te_exons.json.gz": ("lncRNA gene", "GENCODE v50 GRCh38 with RepeatMasker 4.2.4 retrotransposon-exon overlap & ENCODE v3", len(lncrna)),
        "pseudogenes_te.json.gz": ("pseudogene", "GENCODE v50 GRCh38 with RepeatMasker 4.2.4 retrotransposon-exon overlap & ENCODE v3 (incl. ENSG00000287839 / RP11-29H23.5)", len(pseudogenes)),
        "ncorfs.json.gz": ("non-canonical ORF track record", "GENCODE Phase-I Ribo-seq (7,264) + nuORFdb (75) + Aim (a) (28) + RT-inducible (24); 7,380 distinct IDs (11 shared across 2 tracks)", len(ncorfs)),
        "noncoding_1992.json.gz": ("non-coding dark transcript", "GENCODE non-coding RNA summary (1,963 overlap lncRNA/pseudogene tables and are deduped in browser)", len(noncoding)),
        "epigenome_76.json": ("epigenome / chromatin lead", "HPRC PacBio 5mC, Fiber-seq FIRE, Hi-C, Kinnex long-read RNA", len(epigenome)),
        "gwas_qtl_441.json": ("GWAS / MAGE eQTL/sQTL link", "GWAS Catalog / MAGE eQTL & sQTL tagged via 1KGP 30x LD", len(gwas)),
        "donors_377.json": ("phased HPRC donor", "HPRC Release 2-3 (368 superpopulation-assigned + 9 unassigned)", len(donors)),
        "hap_diversity.json.gz": ("haplotype-level diversity summary", "HPRC Rel. 2-3 haplotype matrices for conditional stratification", len(hap_div.get("hml2", {})) + len(hap_div.get("poly", {}))),
        "fiberseq_fire.json.gz": ("locus Fiber-seq FIRE summary", "HPRC Rel. 2 Fiber-seq FIRE (39 primary LCL donors / 78 haplotypes)", len(fiberseq.get("loci", {}))),
        "hml2_depth_cnv.json": ("HML-2 depth-CNV locus", "Curated HML-2 read-depth CNV", len(hml2_depth)),
        "segdup_depth_cnv.json.gz": ("segdup locus depth-CNV summary", "1KGP (n=3,202) + HGSVC3 HiFiCNV (n=39) + HPRC Winnowmap HiFi (n=16)", len(segdup_depth.get("loci", {}))),
        "hml2_gtex_burn2022.json.gz": ("HML-2 GTEx v8 locus expression profile", "Burn et al. 2022 PLOS Biol (Telescope median TPM, n=13,812, 53 tissues)", len(hml2_gtex.get("median_tpm", {}))),
        "tandem_754hap_locus_summary.json.gz": ("754-haplotype tandem/expansion HERV locus summary", "HPRC Release 2-3 (754 phased haplotypes + GRCh38 + T2T-CHM13v2.0) structural resolution via minimap2 + RepeatMasker 4.2.4 -s + recount3 TPM cross-link", len(tandem_doc.get("loci", [])) if isinstance(tandem_doc, dict) else 0),
        "tandem_754hap_allele_catalog.tsv.gz": ("754-haplotype tandem HERV structural allele", "Representative structural length-cluster alleles across 228 tandem/expansion HERV loci (L-I-L architecture, outer TSD, pairwise LTR divergence, 5-superpop counts)", 850),
        "te_cons_profiles.json.gz": ("consensus-aligned TE structural profile", f"RepeatMasker 4.2.4 / Dfam 4.0 + L1.3 (L19088.1) consensus-scaled retention, deletions, LTR tips, nested TEs, codon-level stops/FS, and conservative flanking TSDs ({cons_doc.get('n_consensuses', 0)} consensuses)", len(cons_doc.get("loci", {})) if isinstance(cons_doc, dict) else 0),
        "nonherv_te_repeats.json.gz": ("non-HERV TE repeat / SVA VNTR locus", f"RepeatMasker 4.2.4 + HPRC Rel. 2 MC wave VCF mechanism-aware repeat scan (SVA VNTRs, LINE-1/Alu/SVA tandem clusters; {nhrep_doc.get('n_poly', 0):,} locus-contained polymorphic)", len(nhrep_doc.get("loci", [])) if isinstance(nhrep_doc, dict) else 0),
        "public_kidney_medulla_herv_tpm.json.gz": ("public kidney medulla vs cortex HERV TPM profile", f"Public normal human kidney RNA-seq (PRJNA638927 + PRJNA878298, n={kidney_doc.get('n_samples_done', 0)}/{kidney_doc.get('n_samples_total', 12)}) quantified with {kidney_doc.get('metric', 'EM TPM')} over unified 602,056-feature catalog (v2 clades)", len(kidney_doc.get("herv_rows", [])) if isinstance(kidney_doc, dict) else 0),
        "te_evolution_age.json.gz": ("TE evolutionary age, orthology, archaic & 1k-ONT record", "16-species UCSC v2 + 8 T2T-Primate assemblies, 4-genome archaic hominins (Altai/Vindija/Chagyrskaya/Denisova), 5'-3' LTR K2P divergence, Bayesian HML-2 dating v8, and 1k-ONT 932/976 validation", len(evo_doc.get("loci", {})) if isinstance(evo_doc, dict) else 0),
        "te_sunburst_nets.json.gz": ("TE sequence diversity & superpopulation sunburst network", "HPRC long-read KCON MSAs + HPRC Rel. 2 phased wave VCF haplotype diversity, TMRCA, Tajima's D & radial MST sunburst networks (strictly long-read)", len(sb_doc.get("loci", {})) if isinstance(sb_doc, dict) else 0),
        "hap_members.json.gz": (
            "exact per-haplotype sample membership index",
            (
                f"Source-validated per-haplotype carrier/state/SV/ORF sample lists across HML-2 "
                f"({(hm_doc.get('_meta') or {}).get('n_hml2', 0)} loci), "
                f"{(hm_doc.get('_meta') or {}).get('n_pres', 0):,} verified GRCh38 TE/HML-2 presence loci "
                f"({(hm_doc.get('_meta') or {}).get('n_pres_withheld', 0):,} explicitly withheld), "
                f"{(hm_doc.get('_meta') or {}).get('n_orfs', 0):,} verified Pfam ORFs "
                f"({(hm_doc.get('_meta') or {}).get('n_orfs_withheld', 0):,} explicitly withheld; "
                f"{(hm_doc.get('_meta') or {}).get('n_orf_splits_verified', 0)} mixed full/partial splits verified, "
                f"{(hm_doc.get('_meta') or {}).get('n_orf_splits_withheld', 0)} split lists withheld), "
                f"{(hm_doc.get('_meta') or {}).get('n_hp2', 0):,} HPRC Rel. 2 SV loci, "
                f"{(hm_doc.get('_meta') or {}).get('n_poly', 0):,} polymorphic trait loci, and "
                f"{(hm_doc.get('_meta') or {}).get('n_tandem', 0)}/228 tandem HERV arrays (incl. "
                f"{(hm_doc.get('_meta') or {}).get('n_tandem_hg002_restored', 0)} restored HG002 calls)"
            ),
            len(hm_doc.get("haps", [])) if isinstance(hm_doc, dict) else 0,
        ),
        "hap_members_mei.json.gz": ("exact per-haplotype HGSVC3 MEI membership index", "Lazy-loaded per-haplotype carrier/empty sample lists across all 14,790 HGSVC3 Alu, SVA, and LINE-1 MEIs", len(hm_mei_doc.get("mei", {})) if isinstance(hm_mei_doc, dict) else 0),
        "provirus_expr_mech.json.gz": ("GRCh38 HERV provirus expression & transcription mechanism profile", "Empirical 28,858-sample recount3 splice junctions, 24-cohort 6-window RNA-seq profiles, GENCODE v50 host/exon roles, RepeatMasker 4.2.4 5'/3' LTR structure, Burn et al. 2022 Table S1, and curated literature mechanisms", len(pm_doc.get("loci", {})) if isinstance(pm_doc, dict) else 0),
        "panherv_1k_ont_1019.json.gz": ("1000G ONT (1,019 donors) non-ref/tandem HERV locus", "1000 Genomes ONT long-read HERV insertion and provirus-deletion survey across 1,019 donors (1,180 polished non-ref/tandem loci across 27 superfamilies, 212 recurrent GRCh38 provirus deletion events [170 solo-LTR conversions + 42 empty-site deletions], 364 primate-orthology + internal-clock audited proviruses, 8/8 converged BEAST 2.6.6 chains, 183x age-vs-conversion gradient, CHM13v2.0 cross-check)", len(ph1k_doc.get("loci", [])) if isinstance(ph1k_doc, dict) else 0),
        "panherv_1k_ont_tier3_1019.json.gz": ("1000G ONT (1,019 donors) diploid HERV structural & ORF record", "1000 Genomes ONT long-read diploid HERV structural genotyping, sequence diversity, HML-2 Type 1/2 typing, and homopolymer-aware ORF survey across 1,019 donors / 2,038 autosomal haplotypes (6,283 genotyped loci [all 1,317 HML-2; 857 QC-filtered MAF>=1%; 509 MAF>=5%; 128 multi-state >=3 states >=10 haps after folding 2,550 zero-depth REF_PROVIRUS split-read artifacts and quarantining 99 mode-misassigned loci], 5,315 ORF targets [705 polymorphic coding ORFs MAF>=5%; 178 restored >=20 haps], 2,724,863 unique / 795,611 recurrent sequence haplotypes)", len(ph1k_t3_doc.get("elements", [])) if isinstance(ph1k_t3_doc, dict) else 0),
        "ont1019_donor_states.json.gz": ("1000G ONT (1,019 donors) per-donor genotype index", "Delta-encoded per-donor diploid genotypes across 4,791 polymorphic HERV loci and 1,019 1000 Genomes ONT donors (1,011 pop-assigned + 8 unassigned; HPRC-377/HML2-292/HGSVC3 overlap bitmasks) for deduplicated non-HPRC ancestry filtering, donor picking, and live HiFi vs. ONT concordance QC", 4791),
        "ont1019_hml2_kcon_routes.json.gz": ("1000G ONT (1,019 donors) HML-2 KCON canonical translation & frameshift routes", "Direct KCON-MSA canonical frameshift and spliced-exon (Rec/Np9) ORF calls across 94 HML-2 proviral loci and 1,019 1000 Genomes ONT donors (85,372 SHA1-exact unique alleles; 93.3-98.7% carrier concordance vs. HPRC HiFi across 3,050 overlapping donor-loci)", len(load_json("ont1019_hml2_kcon_routes.json.gz").get("loci", {})) if os.path.isfile(os.path.join(DATA, "ont1019_hml2_kcon_routes.json.gz")) else 0),
        "mei_hprc_r2_genotypes.json.gz": ("HPRC Release 2 cross-genotypes for HGSVC3 MEIs", "HPRC Release 2 (233 donors / 466 phased haplotypes) cross-genotyping of 12,864/14,790 HGSVC3 Alu, SVA, and LINE-1 MEIs from WashU HPRC Rel. 2 MEI callset + pangenome wave VCF (2.3% MAE vs. HGSVC3 AF; full AFR/AMR/EAS/EUR/SAS frequencies & Fst)", len(load_json("mei_hprc_r2_genotypes.json.gz").get("loci", {})) if os.path.isfile(os.path.join(DATA, "mei_hprc_r2_genotypes.json.gz")) else 0),
        "ncorf_1kg3202_genotypes.json.gz": ("1000 Genomes (3,202 donors) phased ncORF cross-genotypes", "Direct phased exon haplotype reconstruction and translation of DarkGenomeDB non-TE ncORFs across 3,202 high-coverage 1000 Genomes Project NYGC donors (6,404 phased haplotypes; full AFR/AMR/EAS/EUR/SAS frequencies & Fst)", len(load_json("ncorf_1kg3202_genotypes.json.gz").get("orfs", {})) if os.path.isfile(os.path.join(DATA, "ncorf_1kg3202_genotypes.json.gz")) else 0),
        "fasta_catalog.json": ("proteomics FASTA entry (JSON)", "HPRC non-ref & polymorphic dark-ORF proteomics FASTA", len(fasta_cat)),
        "darkgenomedb_hprc_proteomics.fasta": ("proteomics FASTA sequence", "HPRC non-ref & polymorphic dark-ORF proteomics FASTA", count_fasta(os.path.join(DATA, "darkgenomedb_hprc_proteomics.fasta"))),
        "cytobands_hg38.json": ("GRCh38 cytoband interval", "UCSC GRCh38 cytoBand", len(cytobands)),
        "summary.json": ("summary document", f"DarkGenomeDB build {BUILD_DATE} (generated from live docs/data/)", 1),
    }

    files_manifest = {}
    for fname in sorted(os.listdir(DATA)):
        if fname == "manifest.json":
            continue
        fp = os.path.join(DATA, fname)
        if not os.path.isfile(fp):
            continue
        unit, src, cnt = file_specs.get(fname, ("record", "DarkGenomeDB data bundle", None))
        files_manifest[fname] = {
            "record_unit": unit,
            "count": cnt,
            "source_and_release": src,
            "bytes": os.path.getsize(fp),
            "sha256": sha256_file(fp),
        }

    shards_dir = os.path.join(DATA, "shards")
    shards_manifest = {"herv": {}, "te_json": {}, "vocab": None, "total_bytes": 0, "max_file_bytes": 0, "file_count": 0}
    if os.path.isdir(shards_dir):
        vpath = os.path.join(shards_dir, "te_vocab.json")
        if os.path.isfile(vpath):
            vsz = os.path.getsize(vpath)
            shards_manifest["vocab"] = {"path": "docs/data/shards/te_vocab.json", "bytes": vsz, "sha256": sha256_file(vpath)}
            shards_manifest["total_bytes"] += vsz
            shards_manifest["max_file_bytes"] = max(shards_manifest["max_file_bytes"], vsz)
            shards_manifest["file_count"] += 1
        for sub in ("herv", "te_json"):
            sdir = os.path.join(shards_dir, sub)
            if not os.path.isdir(sdir):
                continue
            for fn in sorted(os.listdir(sdir)):
                if not fn.endswith(".json.gz"):
                    continue
                fp = os.path.join(sdir, fn)
                sz = os.path.getsize(fp)
                shards_manifest[sub][fn] = {"bytes": sz, "sha256": sha256_file(fp)}
                shards_manifest["total_bytes"] += sz
                shards_manifest["max_file_bytes"] = max(shards_manifest["max_file_bytes"], sz)
                shards_manifest["file_count"] += 1

    expr_manifest = None
    if os.path.isdir(expr_dir) and expr_receipt:
        em_files = {}
        em_g = {}
        em_tot = 0
        em_max = 0
        em_cnt = 0
        for fn in sorted(os.listdir(expr_dir)):
            fp = os.path.join(expr_dir, fn)
            if not os.path.isfile(fp):
                continue
            sz = os.path.getsize(fp)
            em_files[fn] = {"bytes": sz, "sha256": sha256_file(fp)}
            em_tot += sz
            em_max = max(em_max, sz)
            em_cnt += 1
        gdir = os.path.join(expr_dir, "g")
        if os.path.isdir(gdir):
            for fn in sorted(os.listdir(gdir)):
                fp = os.path.join(gdir, fn)
                if not os.path.isfile(fp):
                    continue
                sz = os.path.getsize(fp)
                em_g[fn] = {"bytes": sz, "sha256": sha256_file(fp)}
                em_tot += sz
                em_max = max(em_max, sz)
                em_cnt += 1
        em_sub = {}
        for sub in ("tx_models", "rm_arch"):
            sdir = os.path.join(expr_dir, sub)
            if os.path.isdir(sdir):
                em_sub[sub] = {}
                for fn in sorted(os.listdir(sdir)):
                    fp = os.path.join(sdir, fn)
                    if not os.path.isfile(fp):
                        continue
                    sz = os.path.getsize(fp)
                    em_sub[sub][fn] = {"bytes": sz, "sha256": sha256_file(fp)}
                    em_tot += sz
                    em_max = max(em_max, sz)
                    em_cnt += 1
        expr_manifest = {
            "path": "docs/data/expr",
            "build_date": expr_receipt.get("build_date", BUILD_DATE),
            "metric": expr_receipt.get("metric"),
            "clade_classifier_version": expr_receipt.get("clade_classifier_version"),
            "n_groups": expr_receipt.get("n_groups"),
            "n_samples_ok": expr_receipt.get("n_samples_ok"),
            "n_features_full_pax": expr_receipt.get("n_features_full_pax"),
            "n_features_indexed_web": expr_receipt.get("n_features_indexed_web"),
            "k_by_class": expr_receipt.get("k_by_class"),
            "tier_counts_full": expr_receipt.get("tier_counts_full"),
            "tier_counts_indexed": expr_receipt.get("tier_counts_indexed"),
            "n_exon_tx_links": expr_receipt.get("n_exon_tx_links"),
            "n_cancer_junctions_retro": expr_receipt.get("n_cancer_junctions_retro"),
            "n_cancer_junctions_nonte_ge5": expr_receipt.get("n_cancer_junctions_nonte_ge5"),
            "n_cancer_cassette_exons_retro": expr_receipt.get("n_cancer_cassette_exons_retro"),
            "gencode_release": expr_receipt.get("gencode_release"),
            **({"splicing_schema_note": expr_receipt["splicing_schema_note"]} if expr_receipt.get("splicing_schema_note") else {}),
            "laml_excluded_from_default_cs_tier": True,
            "file_count": em_cnt,
            "total_bytes": em_tot,
            "max_file_bytes": em_max,
            "files": em_files,
            "group_shards": em_g,
            **({"tx_models": em_sub["tx_models"]} if "tx_models" in em_sub else {}),
            **({"rm_arch": em_sub["rm_arch"]} if "rm_arch" in em_sub else {}),
            **({"exon_arch_and_coding_role_fix_20261218": expr_receipt["exon_arch_and_coding_role_fix_20261218"]} if expr_receipt.get("exon_arch_and_coding_role_fix_20261218") else {}),
        }

    asset_sha256 = {}
    for rel in ("index.html", "css/style.css", "js/app.js", "js/expr.js"):
        fp = os.path.join(DOCS, rel)
        if os.path.isfile(fp):
            asset_sha256[rel] = {"bytes": os.path.getsize(fp), "sha256": sha256_file(fp)}

    manifest = {
        "resource": "DarkGenomeDB",
        "build_date": BUILD_DATE,
        "release_id": release_id,
        "release_short_id": release_short_id,
        "status": "Pre-alpha research build",
        "license": {"code": "MIT", "curated_data": "CC-BY 4.0"},
        "cohorts": new_summary["cohorts"],
        "counts": new_summary["counts"],
        "hap_membership_coverage": new_summary["hap_membership_coverage"],
        "bed_coordinate_convention": new_summary["bed_coordinate_convention"],
        "deduplication_note": (
            f"Default browser catalog displays {browser_loci_total:,} catalog records (identifier-deduplicated across files, "
            f"NOT a count of distinct genomic loci or rows in a single SQLite table, because a transcript, an overlapping TE, "
            f"an ORF, and a regulatory annotation can share a physical interval): "
            f"{len(hml2)} HML-2 records ({len(hml2_with_cnv)} with structural summaries: {len(hml2_phys)} localized + {len(hml2_unloc)} unlocalized buckets) "
            f"+ {te_unique:,} TE loci ({len(te_loci):,} total minus {te_overlap_hml2} IDs overlapping hml2_322.json) "
            f"+ {len(mei):,} MEIs + {len(mirna):,} miRNAs + {len(lncrna):,} lncRNAs + {len(pseudogenes):,} pseudogenes "
            f"+ {len(ncorfs):,} ncORF records ({ncorf_distinct_ids:,} distinct IDs; {ncorf_dup_ids} appear in two tracks) "
            f"+ {ncg_unique} other ncRNAs ({len(noncoding):,} total minus {ncg_overlap_lnc_or_pg:,} overlapping lncRNA/pseudogene tables) "
            f"+ {len(epigenome)} epigenome leads + {tandem_standalone} standalone classified tandem/segdup HERV arrays ({tandem_classified} total classified arrays minus {tandem_attached} attached to overlapping GRCh38 HML-2/HERV records). The optional {len(te_orfs):,} per-ORF TE rows (te_orfs_16013.json.gz) are separate. "
            f"All {len(sololtr_raw)} records in sololtr_217.json are folded into hml2_322.json ({hml2_folded_sl}) and te_loci.json.gz ({te_folded_sl})."
        ),
        "orf_calling_rules": {
            "hml2_rebuild_754": (
                "Sole authoritative HML-2 coding/structure caller across all 754 HPRC Release 2-3 haplotypes (377 donors; "
                "A=754, X=561, Y=190): orf_analysis_rec8467.py (corrected Rec exon-2 boundary 8410..8467, 318 nt / 105 aa + *; "
                "Type 1 pol 874 aa / env 581 aa; Intact and Intact_FS_End counted intact matching v3r1) paired with DNA-verified "
                "structure classification against type2_KCON.fa (full-length prv >= 6,000 bp internal; delp 2,000..5,999 bp with >= 2 LTR blocks; "
                "rem 2,000..5,999 bp with <= 1 LTR block; frag 250..1,999 bp; sltr >= 400 bp LTR; mc >= 2 copies). "
                "Separate routes_sc (single-copy full-length provirus), routes_mc, routes_delp_rem, and routes_copy counts are retained."
            ),
            "domain_survey_377": (
                "Non-HML-2 strict-ATG (met_to_stop) ORFs >= 100 aa matching a Pfam-A domain (HMMER) in each phased haplotype, "
                "re-aggregated in one strictly sex-gated 754-haplotype frame (singleframe_754_sexgated; A=754, X=561, Y=190; "
                "split hg002v1#mat and hg002v1#pat normalized to HG002). All 261 legacy automated HML-2 Pfam rows and 13 pure "
                "cross-sex artifact rows were removed (archived in rebuild_20261217_audit_removed_orfs.json.gz; 0 withheld "
                "denom_mismatch_hg002_split; n_int <= nh guaranteed). Each row carries canonical-length/domain tiers "
                "(INTACT_FULL, PARTIAL_ORF, DOMAIN_FRAGMENT) in addition to n_int and n_res (eff_ref == 0 or >= 1.15x eff_ref and +30 aa)."
            ),
            "hml2_structural_292": (
                "Canonical full-length reading-frame and ribosomal-frameshift routes evaluated strictly across proviral alleles "
                "in the artifact-filtered 292-donor (584 autosomal haplotype) HML-2 series (e.g. 223 of 581 proviral alleles for 1q22 canonical gag; "
                "retained for exact manuscript parity alongside hml2_rebuild_754, where 1q22 is 286 of 751 = 38.1%)."
            ),
        },
        "upstream_versions": {
            **rebuild_receipt.get("upstream_versions", {}),
            "gencode": "v50 (active expression atlas, exonization, cancer splicing, lncRNA/miRNA/pseudogene & main catalog; see gencode_legacy_secondary for v49)",
            "gencode_active_release": "v50",
            "gencode_legacy_secondary": "v49 (retained only for legacy secondary kidney STAR alignment & unified 602k EM comparison)",
            "genome_hg38": "GRCh38.p14 (primary_assembly, 194 contigs; active annotation GENCODE v50)",
            "star": "2.7.11b (used with legacy GENCODE v49 --sjdbGTFfile --sjdbOverhang 100 for secondary kidney RNA-seq alignment only)",
        },
        "shards": shards_manifest,
        "expr": expr_manifest,
        **({"audit_pass2_20261218": json.load(open(os.path.join(ROOT, "data_sources", "audit_pass2_20261218_receipt.json"), "r", encoding="utf-8"))} if os.path.isfile(os.path.join(ROOT, "data_sources", "audit_pass2_20261218_receipt.json")) else {}),
        "sqlite": {
            "path": "api/darkgenomedb.sqlite",
            "bytes": os.path.getsize(SQLITE_PATH),
            "sha256": sha256_file(SQLITE_PATH),
            "table_counts": sqlite_counts,
            "ncorfs_primary_key": ["id", "track"],
            "te_orfs_primary_key": ["record_uid"],
        },
        "source_tables": {
            "te_orf_754hap_singleframe_counts": {
                "path": "data_sources/04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz",
                "bytes": os.path.getsize(os.path.join(ROOT, "data_sources", "04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz")),
                "sha256": sha256_file(os.path.join(ROOT, "data_sources", "04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz")),
                "rows": 16013,
            },
        } if os.path.isfile(os.path.join(ROOT, "data_sources", "04b_te_orf_754hap_singleframe_counts_GRCh38.tsv.gz")) else {},
        "assets": asset_sha256,
        "files": files_manifest,
    }

    with open(os.path.join(DATA, "manifest.json"), "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
        f.write("\n")

    print(f"DarkGenomeDB manifest, summary.json, and SQLite rebuilt (release_id={release_id}):")
    print(f"  browser_deduplicated_loci: {browser_loci_total:,}")
    print(f"  hml2: {len(hml2)} (cnv={len(hml2_with_cnv)}, phys={len(hml2_phys)}, dual={hml2_phys_dual}, unloc={len(hml2_unloc)}, mc={hml2_multicopy})")
    print(f"  te_loci: {len(te_loci)} (overlap_hml2={te_overlap_hml2}, unique={te_unique})")
    print(f"  sololtr folded: {len(sololtr_raw)} (hml2={hml2_folded_sl}, te={te_folded_sl})")
    print(f"  donors: {len(donors)} (assigned={donors_assigned}, unassigned={donors_unassigned})")
    print(f"  sqlite_counts: {sqlite_counts}")
    print(f"  mei Alu+SVA: {alu_sva_cnt} / {len(mei)}")


if __name__ == "__main__":
    main()
