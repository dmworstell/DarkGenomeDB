#!/usr/bin/env python3
"""Regression tests for DarkGenomeDB data bundle, manifest, SQLite parity, API health, and frontend."""
import gzip
import hashlib
import json
import os
import sqlite3
import subprocess
import sys
import threading
import unittest
from collections import Counter
from http.server import ThreadingHTTPServer
from urllib.request import urlopen

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
DOCS = os.path.join(ROOT, "docs")
DATA = os.path.join(DOCS, "data")
SQLITE = os.path.join(ROOT, "api", "darkgenomedb.sqlite")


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
    with open(p, encoding="utf-8") as f:
        return json.load(f)


class TestDarkGenomeDB(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.manifest = load_json("manifest.json")
        cls.summary = load_json("summary.json")
        cls.hml2 = load_json("hml2_322.json")
        cls.te_loci = load_json("te_loci.json.gz")
        cls.te_orfs = load_json("te_orfs_16013.json.gz")
        cls.poly_traits = load_json("poly_traits.json.gz")
        cls.ncorfs = load_json("ncorfs.json.gz")
        cls.noncoding = load_json("noncoding_1992.json.gz")
        cls.epigenome = load_json("epigenome_76.json")
        cls.donors = load_json("donors_377.json")
        cls.fiberseq = load_json("fiberseq_fire.json.gz")

    def test_manifest_and_summary_checksums_and_counts(self):
        self.assertEqual(self.manifest["build_date"], "2026-12-31")
        self.assertEqual(self.summary["build_date"], "2026-12-31")
        self.assertNotIn("version", self.summary)
        self.assertEqual(self.manifest["counts"]["browser_catalog_records"], 76869)
        self.assertEqual(self.manifest["counts"]["te_loci_overlapping_hml2_deduped"], 185)
        self.assertEqual(self.manifest["counts"]["pfam_te_orfs_optional"], 14497)
        for fname, info in self.manifest["files"].items():
            fp = os.path.join(DATA, fname)
            self.assertTrue(os.path.isfile(fp), fname)
            self.assertEqual(sha256_file(fp), info["sha256"], fname)
            self.assertEqual(os.path.getsize(fp), info["bytes"], fname)

    def test_sqlite_parity_and_composite_pk(self):
        conn = sqlite3.connect(SQLITE)
        counts = {
            tbl: conn.execute(f"SELECT COUNT(*) FROM {tbl}").fetchone()[0]
            for tbl in ("ncorfs", "te_loci", "te_orfs", "poly_traits", "noncoding_genes", "epigenome", "hml2_all_grch38", "nonref_herv", "panherv_1k_ont", "panherv_1k_ont_conv", "panherv_t3_elements", "panherv_t3_orfs")
        }
        pk_cols = [r[1] for r in conn.execute("PRAGMA table_info(ncorfs)").fetchall() if r[5] > 0]
        conn.close()
        self.assertEqual(
            counts,
            {
                "ncorfs": 7391,
                "te_loci": 9198,
                "te_orfs": 14497,
                "poly_traits": 2432,
                "noncoding_genes": 1992,
                "epigenome": 76,
                "hml2_all_grch38": 1259,
                "nonref_herv": 463,
                "panherv_1k_ont": 1180,
                "panherv_1k_ont_conv": 212,
                "panherv_t3_elements": 6283,
                "panherv_t3_orfs": 5315,
            },
        )
        self.assertEqual(pk_cols, ["id", "track"])
        self.assertEqual(counts["ncorfs"], len(self.ncorfs))
        self.assertEqual(counts["te_loci"], len(self.te_loci))
        self.assertEqual(counts["te_orfs"], len(self.te_orfs))
        self.assertEqual(counts["poly_traits"], len(self.poly_traits))
        self.assertEqual(counts["noncoding_genes"], len(self.noncoding))
        self.assertEqual(counts["epigenome"], len(self.epigenome))

    def test_hml2_counts_and_paired_examples(self):
        self.assertEqual(len(self.hml2), 314)
        with_cnv = [x for x in self.hml2 if x.get("cnv")]
        phys = [x for x in with_cnv if x["cnv"].get("scope") == "physical_locus"]
        unloc = [x for x in with_cnv if x["cnv"].get("scope") != "physical_locus"]
        dual = [x for x in phys if (x["cnv"].get("prv") or 0) > 0 and (x["cnv"].get("sltr") or 0) > 0]
        self.assertEqual(len(with_cnv), 103)
        self.assertEqual(len(phys), 99)
        self.assertEqual(len(unloc), 4)
        self.assertEqual(len(dual), 21)

        k102 = next(x for x in self.hml2 if x.get("loc") == "HML-2_1q22")
        self.assertEqual((k102["cnv"]["prv"], k102["cnv"]["sltr"], k102["cnv"]["el"]), (581, 3, 584))
        self.assertEqual((k102["routes"]["gag"], k102["routes"]["n"]), (223, 581))
        k102_orfs = [o for o in self.te_orfs if o["lid"] == k102["id"] or o.get("sub") == "HML-2"]
        self.assertEqual(len(k102_orfs), 0)
        self.assertEqual((k102["r754"]["prv"], k102["r754"]["sltr"], k102["r754"]["el"]), (751, 3, 754))
        self.assertEqual((k102["r754"]["sc"]["gag"], k102["r754"]["sc"]["n"]), (286, 751))

        q8 = next(x for x in self.hml2 if x.get("loc") == "HML-2_8q11.23_new")
        self.assertEqual((q8["cnv"]["prv"], q8["cnv"]["sltr"], q8["cnv"]["el"]), (1, 583, 584))

        # kn + unk == el for all 99 localized structural summaries; 45 have unk > 0
        self.assertEqual(sum(1 for x in phys if (x["cnv"].get("unk") or 0) > 0), 45)
        for x in phys:
            c = x["cnv"]
            self.assertEqual(c["kn"] + c["unk"], c["el"], x.get("loc"))
        yq = next(x for x in self.hml2 if x.get("loc") == "HML-2_Yq11.23a")
        self.assertEqual((yq["c"], yq["cnv"]["kn"], yq["cnv"]["unk"], yq["cnv"]["el"]), ("chrY", 114, 30, 144))
        xq = next(x for x in self.hml2 if x.get("loc") == "HML-2_Xq11.1")
        self.assertEqual((xq["c"], xq["cnv"]["kn"], xq["cnv"]["unk"], xq["cnv"]["el"]), ("chrX", 430, 2, 432))
        p10 = next(x for x in self.hml2 if x.get("loc") == "HML-2_10p14")
        self.assertEqual((p10["c"], p10["cnv"]["kn"], p10["cnv"]["unk"], p10["cnv"]["el"]), ("chr10", 583, 1, 584))

        # Fiber-seq 1q22 check
        fs = self.fiberseq["loci"]["hml2:GEVE_HML-2_chr1_155627590"]
        self.assertAlmostEqual(fs["pa"], 28.5, places=1)
        self.assertEqual((fs["nh"], fs["nd"]), (20, 16))

    def test_donors_and_zero_orphan_orfs(self):
        self.assertEqual(len(self.donors), 377)
        sp = Counter(d.get("sp") or "NA" for d in self.donors)
        self.assertEqual(sp["NA"], 9)
        self.assertEqual(sum(v for k, v in sp.items() if k != "NA"), 368)
        valid_lids = {x["id"] for x in self.hml2} | {x["id"] for x in self.te_loci}
        orphans = [o for o in self.te_orfs if o["lid"] not in valid_lids]
        self.assertEqual(len(orphans), 0)

    def test_frontend_syntax_and_clean_labels(self):
        app_js = os.path.join(DOCS, "js", "app.js")
        res = subprocess.run(["node", "--check", app_js], capture_output=True, text=True)
        self.assertEqual(res.returncode, 0, res.stderr)
        with open(app_js, encoding="utf-8") as fh:
            js_txt = fh.read()
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh:
            html_txt = fh.read()
        with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as fh:
            readme_txt = fh.read()
        with open(os.path.join(ROOT, "CITATION.cff"), encoding="utf-8") as fh:
            cff_txt = fh.read()
        self.assertNotIn("349 loci", html_txt)
        self.assertNotIn("66,520", html_txt)
        self.assertNotIn("deduplicated loci", html_txt.lower())
        self.assertNotIn("deduplicated loci", readme_txt.lower())
        self.assertIn("77,030 catalog records", html_txt)
        self.assertIn("77,030 catalog records", readme_txt)
        self.assertIn("pooled fiber percentage", js_txt)
        self.assertNotIn("version: 1.0.0", cff_txt)
        self.assertIn('version: "2026-12-31"', cff_txt)
        self.assertNotIn("return `Intact ${orfNm} ORF", js_txt)
        self.assertIn("ORF restoration call (377-donor survey)", js_txt)
        self.assertIn("trimText(r.how, 190)", js_txt)

        # Evaluate actual JS trait label helpers on real 1q22 + LINE-1 restored records
        k102 = next(x for x in self.hml2 if x.get("loc") == "HML-2_1q22")
        k102_tr = next(t for t in self.poly_traits if t.get("lid") == k102["id"] and t.get("ft") == "gag")
        l1_tr = next(t for t in self.poly_traits if t.get("cat") == "LINE1_ORF_RESTORED")
        node_script = r"""
const fs = require('fs');
const src = fs.readFileSync(process.argv[1], 'utf8');
const start = src.indexOf('function isRestoredOrfTrait(');
const end = src.indexOf('\nfunction addOrfKey(', start);
const trimStart = src.indexOf('function trimText(');
const trimEnd = src.indexOf('\n}', trimStart) + 2;
if (start < 0 || end < 0 || trimStart < 0) throw new Error('helpers not found');
const code = 'function cleanClassLabel(c){return String(c||"");}\n'
  + src.slice(trimStart, trimEnd) + '\n'
  + src.slice(start, end) + '\n'
  + 'module.exports = { traitEventLabel, humanTraitHeadline, isRestoredOrfTrait, trimText };';
const vm = require('vm');
const mod = { exports: {} };
vm.runInNewContext(code, { module: mod, exports: mod.exports });
const payload = JSON.parse(process.argv[2]);
const { traitEventLabel, humanTraitHeadline, isRestoredOrfTrait, trimText } = mod.exports;
const out = {
  k102_label: traitEventLabel(payload.k102_tr),
  k102_headline: humanTraitHeadline(payload.k102_tr, payload.k102_rt),
  k102_row: trimText(humanTraitHeadline(payload.k102_tr, payload.k102_rt) + ' · EAS 73% vs. SAS 29%', 190),
  k102_is_rest: isRestoredOrfTrait(payload.k102_tr),
  l1_label: traitEventLabel(payload.l1_tr),
  l1_is_rest: isRestoredOrfTrait(payload.l1_tr),
};
console.log(JSON.stringify(out));
"""
        ev = subprocess.run(
            ["node", "-e", node_script, app_js, json.dumps({"k102_tr": k102_tr, "k102_rt": k102["routes"], "l1_tr": l1_tr})],
            capture_output=True, text=True, check=True,
        )
        rendered = json.loads(ev.stdout)
        self.assertTrue(rendered["k102_is_rest"])
        self.assertNotIn("Intact Gag ORF", rendered["k102_label"])
        self.assertNotIn("Intact Gag ORF", rendered["k102_headline"])
        self.assertEqual(rendered["k102_label"], "Gag ORF restoration call (377-donor survey)")
        for tok in ("Gag ORF restoration call (377-donor survey)", "39.3%", "295/751 scored haps", "max 666 vs. ref 434 aa", "292-donor canonical gag: 223/581"):
            self.assertIn(tok, rendered["k102_headline"])
            self.assertIn(tok, rendered["k102_row"])
        self.assertTrue(rendered["l1_is_rest"])
        self.assertIn("ORF restoration call (377-donor survey)", rendered["l1_label"])
        # Compact sequencing-depth summary layout collapsed under a single toggle (no main heading or Multi-copy QC row)
        self.assertIn('class="kv depth-kv"', js_txt)
        self.assertIn('<details class="depth-details depth-sec-toggle">', js_txt)
        self.assertNotIn("<h4>Sequencing-depth copy number", js_txt)
        self.assertNotIn("<dt>Multi-copy QC</dt>", js_txt)
        # Collapsed cohort reconciliation (no duplicate expanded table above What varies here)
        self.assertIn('class="depth-details cohort-details"', js_txt)
        self.assertNotIn("<h4>Counts by cohort series</h4>", js_txt)
        self.assertNotIn("<h4>Structural &amp; copy-number spectrum", js_txt)
        self.assertIn("formatUncalledBadge(", js_txt)
        # No citations inside GTEx headings; Pfam-A scan never labeled "Reading-frame coding intactness" / "Intact"
        self.assertNotIn("Burn et al. 2022)</h4>", js_txt)
        self.assertNotIn("Reading-frame coding intactness (", js_txt)
        self.assertIn("Pfam-A domain scan", js_txt)
        self.assertIn("&ge;100 aa Pfam ORF", js_txt)
        self.assertIn("renderOverlappingRnaHtml(r)", js_txt)
        self.assertIn("if (topSchematic) body = topSchematic + body;", js_txt)
        self.assertIn("function cnColor(cp)", js_txt)
        self.assertIn("function buildCopyNumberSegs(r, cnv)", js_txt)

    def test_hml2_msa_stop_coords_and_type1_canon(self):
        hd = load_json("hap_diversity.json.gz")
        hml2_div = hd["hml2"]
        # All 45 physical HML-2 loci with unk > 0 have recorded uncalled reasons
        unk_locs = {x["loc"] for x in self.hml2 if x.get("cnv") and x["cnv"].get("scope") == "physical_locus" and (x["cnv"].get("unk") or 0) > 0}
        self.assertEqual(len(unk_locs), 45)
        self.assertEqual(set((hd.get("unk_r") or {}).keys()), unk_locs)
        d5 = hml2_div["HML-2_5q33.3"]["dis"]
        self.assertEqual((d5["gag"]["stop_lbl"], d5["gag"]["fs_aa"], d5["gag"]["canon"]), ("W427*", 603, 666))
        self.assertEqual((d5["pol"]["stop_lbl"], d5["pol"]["stop_aa"], d5["pol"]["canon"]), ("W831*", 831, 874))
        self.assertEqual((d5["env"]["stop_lbl"], d5["env"]["stop_aa"], d5["env"]["canon"]), ("Q137*", 137, 581))
        d1 = hml2_div["HML-2_1q22"]["dis"]
        self.assertEqual((d1["gag"]["stop_lbl"], d1["pro"]["stop_lbl"], d1["pol"]["stop_lbl"]), ("R179*", "R9*", "R178*"))
        self.assertEqual((d1["pol"]["canon"], d1["env"]["canon"]), (874, 581))
        self.assertEqual(hml2_div["HML-2_Xq28a"]["dis"]["env"]["stop_lbl"], "W132*")
        # Every HML-2 domain whose primary disruption is stop >= 5% must carry stop_aa
        # (including HML-2_19q13.42 rec P105* and HML-2_19p12d pro S264*, verified from alignments).
        unloc = []
        for loc, entry in hml2_div.items():
            if not isinstance(entry, dict):
                continue
            for g, d in (entry.get("dis") or {}).items():
                tot = sum(d.get(k, 0) or 0 for k in ("ok", "stop", "fs", "del", "abs", "start", "ins", "miss"))
                if tot == 0 or (d.get("abs") or 0) / tot >= 0.5 or (d.get("del") or 0) / tot >= 0.5:
                    continue
                if round((tot - (d.get("ok") or 0)) / tot * 100) < 5:
                    continue
                if (d.get("stop") or 0) > (d.get("fs") or 0) and (d.get("stop") or 0) > (d.get("del") or 0):
                    if not d.get("stop_aa"):
                        unloc.append((loc, g, d.get("stop")))
        self.assertEqual(unloc, [], f"Unexpected unlocalized HML-2 stops: {unloc}")
        d19q = hml2_div["HML-2_19q13.42"]["dis"]["rec"]
        self.assertEqual((d19q.get("stop_aa"), d19q.get("stop_lbl"), d19q.get("pos")), (105, "P105*", "P105*"))
        d19p = hml2_div["HML-2_19p12d"]["dis"]["pro"]
        self.assertEqual((d19p.get("stop_aa"), d19p.get("stop_lbl")), (264, "S264*"))
        d1q24 = hml2_div["HML-2_1q24.1"]["dis"]["rec"]
        self.assertEqual((d1q24.get("stop_aa"), d1q24.get("stop_lbl")), (20, "R20*"))
        by_loc_h = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        self.assertEqual(by_loc_h["HML-2_19q13.42"]["acc_st"], "Nonsense · P105* (0/583 fragments)")
        self.assertNotIn("Intact", by_loc_h["HML-2_1q21.3"].get("acc_st") or "")
        for x in self.hml2:
            if (x.get("cnv") or {}).get("scope") == "physical_locus":
                ast = x.get("acc_st") or ""
                for stale in ("/585 ", "/586 ", "/587 ", "/588 ", "588 proviruses"):
                    self.assertNotIn(stale, ast, f"Stale acc_st on {x.get('loc')}: {ast}")
        self.assertIn("ERVK-19", by_loc_h["HML-2_19q12"].get("alias") or "")

        # Verify multi-lesion schematic labels on 1q22 and 5q33.3 via Node vm
        app_js = os.path.join(DOCS, "js", "app.js")
        k102 = next(x for x in self.hml2 if x.get("loc") == "HML-2_1q22")
        k107 = next(x for x in self.hml2 if x.get("loc") == "HML-2_5q33.3")
        k3q = next(x for x in self.hml2 if x.get("loc") == "HML-2_3q27.2")
        k1p = next(x for x in self.hml2 if x.get("loc") == "HML-2_1p31.1b")
        d3q = hml2_div["HML-2_3q27.2"]["dis"]
        d1p = hml2_div["HML-2_1p31.1b"]["dis"]
        self.assertEqual((d3q["gag"].get("ins_aa"), d3q["gag"].get("ins_lbl")), (640, "Ins@640"))
        svg_script = r"""
const fs = require('fs'), vm = require('vm');
const p = JSON.parse(process.argv[2]);
const src = fs.readFileSync(process.argv[1], 'utf8');
const s = src.indexOf('function renderHml2SchematicSvg(');
const e = src.indexOf('\nfunction renderHml2NonProvSchematicSvg(', s);
const run = (x) => {
  const ctx = {
    esc: v => String(v ?? ''),
    getHml2DisruptMap: row => p.dis[row.loc] || null,
    renderHml2MinimapStrip: () => '',
  };
  vm.runInNewContext(src.slice(s, e) + '\nout = renderHml2SchematicSvg(x, x.pt, []);', Object.assign(ctx, { x }));
  return ctx.out;
};
console.log(JSON.stringify({ k102: run(p.k102), k107: run(p.k107), k3q: run(p.k3q), k1p: run(p.k1p) }));
"""
        ev = subprocess.run(
            ["node", "-e", svg_script, app_js, json.dumps({"k102": k102, "k107": k107, "k3q": k3q, "k1p": k1p, "dis": {"HML-2_1q22": d1, "HML-2_5q33.3": d5, "HML-2_3q27.2": d3q, "HML-2_1p31.1b": d1p}})],
            capture_output=True, text=True, check=True,
        )
        svgs = json.loads(ev.stdout)
        self.assertIn("R179* (12%)", svgs["k102"])
        self.assertIn("FS@487 (50%)", svgs["k102"])
        self.assertNotIn("FS@487 (62%)", svgs["k102"])
        for tok in ("W427* (4%)", "FS@603 (6%)", "FS@2 (6%)", "W831* (13%)", "Q137* (100%)"):
            self.assertIn(tok, svgs["k107"])
        self.assertIn("Ins@640 (100%)", svgs["k3q"])
        self.assertIn("(~4bp)", svgs["k3q"])
        self.assertNotIn("((~4bp))", svgs["k3q"])
        self.assertIn("Start lost (96%)", svgs["k1p"])
        # Zero artificial whitespace gap at -1 frameshifts (staggered overlapping reading frames)
        self.assertIn("overlapping reading frames (no physical DNA/RNA gap)", svgs["k102"])
        self.assertIn("−1 nt ribosomal frameshift (no DNA/RNA gap)", svgs["k102"])

    def test_audit2_interactive_table_s5_and_routes_parity(self):
        hd = load_json("hap_diversity.json.gz")["hml2"]
        by_loc = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        phys = [x for x in self.hml2 if (x.get("cnv") or {}).get("scope") == "physical_locus"]
        unloc = [x for x in self.hml2 if x.get("cnv") and x["cnv"].get("scope") != "physical_locus"]
        self.assertEqual(len(phys), 99)
        self.assertEqual(len(unloc), 4)
        for x in phys:
            loc = x["loc"]
            cnv = x["cnv"]
            entry = hd.get(loc) or hd.get(x["id"])
            if isinstance(entry, str):
                entry = hd[entry]
            self.assertIsNotNone(entry, f"Missing interactive entry for {loc}")
            st = Counter()
            for row in entry["rows"]:
                st[row[1]] += row[-1]
            self.assertEqual(sum(st.values()), cnv["kn"], loc)
            self.assertEqual(st["P"], cnv["prv"], loc)
            self.assertEqual(st["M"], cnv["mc"], loc)
            self.assertEqual(st["S"], cnv["sltr"], loc)
            self.assertEqual(st["D"], cnv["delp"], loc)
            self.assertEqual(st["R"], cnv["rem"], loc)
            self.assertEqual(st["I"], cnv.get("ifrag", 0), loc)
            self.assertEqual(st["A"], cnv["pre"], loc)
            rt = x.get("routes")
            if rt:
                self.assertGreater(cnv["prv"], 0, loc)
                self.assertEqual(rt["n"], cnv["prv"], loc)
                self.assertLessEqual(rt["n"], cnv["el"], loc)

        # Key loci: K102, Xq21.33, 7p22.1, 11q12.1
        xq21 = by_loc["HML-2_Xq21.33"]
        self.assertEqual((xq21["cnv"]["el"], xq21["cnv"]["kn"], xq21["cnv"]["pre"], xq21["cnv"]["prv"], xq21["cnv"]["unk"], xq21["cnv"]["na"], xq21["cnv"]["up"]), (432, 431, 425, 6, 1, 144, 8))
        k102_rows = hd["HML-2_1q22"]["rows"]
        self.assertEqual(sum(r[-1] for r in k102_rows), 584)
        self.assertEqual(sum(r[-1] for r in k102_rows if (r[2] & 1)), 223)
        p7 = by_loc["HML-2_7p22.1"]
        self.assertEqual((p7["routes"]["n"], p7["routes_mc"]["n"], p7["routes_all_prv"]["n"], p7["routes_s8"]["n"]), (335, 247, 582, 852))
        self.assertEqual((p7["routes"]["gag"], p7["routes_all_prv"]["gag"], p7["routes_s8"]["gag"]), (295, 421, 494))
        q11 = by_loc["HML-2_11q12.1"]
        self.assertIsNone(q11.get("routes"))
        self.assertEqual(q11["frag_routes"]["n"], 584)
        for x in unloc:
            self.assertIsNone(x["nh"], x["id"])
            self.assertIsNone(x["pf"], x["id"])
            self.assertEqual(x.get("unlocalized"), 1, x["id"])
            self.assertGreater(x["np"], 0, x["id"])

    def test_audit2_te_orfs_uids_denominators_and_exports(self):
        self.assertEqual(len(self.te_orfs), 14497)
        uids = [o["uid"] for o in self.te_orfs]
        self.assertEqual(len(uids), len(set(uids)))
        leg = Counter(f"teorf:{o['lid']}:{o['ft']}" for o in self.te_orfs)
        self.assertEqual(sum(1 for c in leg.values() if c > 1), 9)
        fh = [o for o in self.te_orfs if o["lid"] == "HERVFH21_1p36.31" and o["ft"] == "gag"]
        self.assertEqual(len(fh), 2)
        self.assertNotEqual(fh[0]["uid"], fh[1]["uid"])
        withheld = []
        for o in self.te_orfs:
            self.assertIn(o.get("nh_src"), ("singleframe_754_sexgated", "g2_r3delta_pfam_754_sexgated"), o["uid"])
            self.assertEqual(o.get("nh") is None, o.get("freq") is None, o["uid"])
            if o.get("nh") is not None:
                self.assertGreater(o["nh"], 0, o["uid"])
                self.assertLessEqual(o["nh"], 754, o["uid"])
                self.assertLessEqual(o["n_int"], o["nh"], o["uid"])
            else:
                withheld.append(o)
        self.assertEqual(len(withheld), 0)

        # SQLite te_orfs schema & zero NULL denominators
        conn = sqlite3.connect(SQLITE)
        pk_cols = [r[1] for r in conn.execute("PRAGMA table_info(te_orfs)").fetchall() if r[5] > 0]
        null_cnt = conn.execute("SELECT COUNT(*) FROM te_orfs WHERE total_haps IS NULL OR intact_freq IS NULL").fetchone()[0]
        over_cnt = conn.execute("SELECT COUNT(*) FROM te_orfs WHERE total_haps IS NOT NULL AND n_intact > total_haps").fetchone()[0]
        conn.close()
        self.assertEqual(pk_cols, ["record_uid"])
        self.assertEqual(null_cnt, 0)
        self.assertEqual(over_cnt, 0)

        # Release ID & manifest checks
        rid = self.manifest["release_id"]
        sid = self.manifest["release_short_id"]
        self.assertEqual(rid, f"2026-12-31-{sid}")
        self.assertEqual(self.summary["release_id"], rid)
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh_js:
            js_txt = fh_js.read()
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh_html:
            html_txt = fh_html.read()
        self.assertIn(f"const PAN_RELEASE_ID = '{rid}';", js_txt)
        self.assertIn(f"css/style.css?r={sid}", html_txt)
        self.assertIn(f"js/app.js?r={sid}", html_txt)
        self.assertIn(f"js/expr.js?r={sid}", html_txt)
        self.assertIn('id="tab-expr"', html_txt)
        self.assertIn('id="view-browse-shards"', html_txt)
        self.assertIn('data-tab="expr"', html_txt)
        self.assertIn("data/manifest.json", html_txt)
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh_ex:
            ex_txt = fh_ex.read()
        self.assertIn(f"const EXPR_REL_STAMP = '?r={sid}';", ex_txt)
        self.assertNotIn("confound-note", ex_txt)
        self.assertNotIn("Math.max(pPro, pPol)", js_txt)
        self.assertIn("function renderTandemSchematicSvg(", js_txt)
        self.assertIn("isTandemCladeCompatible", js_txt)
        # Ensure batch-q is never added inside syncUrlState
        su_s = js_txt.index("function syncUrlState(")
        su_e = js_txt.index("\nasync function copyCurrentViewLink(", su_s)
        self.assertNotIn("batch-q", js_txt[su_s:su_e])

        # Verify Node vm exports for K102, 7p22.1, 11q12.1, acro_type2, and chrX 561/561 ORF
        xp_orf = next(o for o in self.te_orfs if o["lid"] == "HERVH_Xp22.33" and o["ft"] == "pro")
        by_loc = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        payload = {
            "xp_orf": xp_orf,
            "k102": by_loc["HML-2_1q22"],
            "p7": by_loc["HML-2_7p22.1"],
            "q11": by_loc["HML-2_11q12.1"],
            "acro2": by_loc["HML-2_acro_type2"],
        }
        node_code = r"""
const fs = require('fs'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
const p = JSON.parse(process.argv[2]);
function sliceFn(name, nextMarker) {
  const s = src.indexOf(name);
  const e = src.indexOf(nextMarker, s);
  if (s < 0 || e < 0) throw new Error('missing ' + name);
  return src.slice(s, e);
}
const code = sliceFn('const PAN_BUILD_DATE =', '\nfunction toggleMobileFilters(')
  + '\nfunction fmtPct(v){return (v!=null&&!Number.isNaN(Number(v)))?(Number(v)*100).toFixed(1):"";}'
  + '\nfunction popExtremes(){return {hi:"",lo:""};}'
  + '\nfunction formatOrfLabel(o){return {title:o.ft,note:""};}'
  + '\nlet captured=null; function exportTable(h,r){captured={hdr:h,rows:r};}'
  + '\n' + sliceFn('function buildUnifiedExportRows(', '\nfunction exportUnifiedBed6(')
  + '\n' + sliceFn('function exportLookupOrfs(', '\nfunction exportActiveTable(')
  + '\nconst mk = (x, kind="hml2") => ({uid: kind+":"+x.id, kind, name:x.loc||x.id, subId:x.id, chrom:x.c, start:x.s, end:x.e, strand:x.st, globalFreq:x.pf, cnv:x.cnv, raw:x, isUnlocalized:isUnlocalizedBucket(x.cnv,x), how:"", varLabel:"", typeLabel:"", origin:"", note:""});'
  + '\nconst synthWithheld = Object.assign({}, p.xp_orf, { uid: "teorf:SYNTH:orf:chr1:1-2:+", nh: null, freq: null, nh_flag: "denom_mismatch_hg002_split", nh_753: 560 });'
  + '\nconst DB = { orfsByLocus: { [p.xp_orf.lid]: [p.xp_orf, synthWithheld] } };'
  + '\nconst xpRec = { uid:"loc:"+p.xp_orf.lid, kind:"locus", name:p.xp_orf.lid, subId:p.xp_orf.lid, chrom:"chrX", start:1, end:2, strand:"+", raw:{id:p.xp_orf.lid, c:"chrX", nh:561, np:561}, cnv:null };'
  + '\nconst lookupHits = [xpRec];'
  + '\nexportLookupOrfs();'
  + '\nconst uni = buildUnifiedExportRows([mk(p.k102), mk(p.p7), mk(p.q11), mk(p.acro2), xpRec]);'
  + '\nconsole.log(JSON.stringify({ orfExp: captured, uni }));';
const ctx = { p, fullCatalogLoaded: true, console, JSON, Number, String, Boolean, Math, Array, Object, Set, Map, Date };
vm.runInNewContext(code, ctx);
"""
        ev = subprocess.run(["node", "-e", node_code, os.path.join(DOCS, "js", "app.js"), json.dumps(payload)], capture_output=True, text=True, check=True)
        out = json.loads(ev.stdout)
        oh = out["orfExp"]["hdr"]
        orow = dict(zip(oh, out["orfExp"]["rows"][0]))
        self.assertEqual(orow["record_uid"], xp_orf["uid"])
        self.assertEqual(orow["release_id"], rid)
        self.assertEqual(orow["intact_haps"], 561)
        self.assertEqual(orow["total_haps"], 561)
        self.assertEqual(orow["intact_pct"], "100.0")
        self.assertEqual(orow["denom_flag"], "")
        self.assertEqual(orow["denom_source"], "singleframe_754_sexgated")
        # Defensive check: a synthetic null-denominator row still exports blank & withheld (never capped)
        srow = dict(zip(oh, out["orfExp"]["rows"][1]))
        self.assertEqual(srow["total_haps"], "")
        self.assertEqual(srow["intact_pct"], "")
        self.assertEqual(srow["denom_flag"], "denom_mismatch_hg002_split")
        uh = out["uni"]["hdr"]
        urows = [dict(zip(uh, r)) for r in out["uni"]["rows"]]
        self.assertEqual(urows[0]["series_292_canon_gag_of_provirus"], "223/581")
        self.assertEqual(urows[1]["series_292_canon_gag_of_provirus"], "295/335")
        self.assertEqual(urows[1]["series_292_canon_gag_of_provirus_incl_mc"], "421/582")
        self.assertEqual(urows[1]["series_292_table_s8_gag_of_proviral_copies"], "494/852")
        self.assertEqual(urows[2]["series_292_canon_gag_of_provirus"], "")
        self.assertTrue(urows[2]["series_292_canon_gag_reason"])
        self.assertEqual(urows[2]["series_292_fragment_gag_of_fragments"], "0/584")
        self.assertEqual(urows[3]["global_freq_pct"], "")
        self.assertEqual(urows[3]["series_292_eligible_haps"], "")
        self.assertEqual(urows[3]["series_292_group_observed_haps"], 277)
        self.assertIn("561/561", urows[4]["series_377_pfam_orfs"])
        self.assertNotIn("561/560", urows[4]["series_377_pfam_orfs"])

    def test_audit2_settings_import_preserves_chip_sort_and_privacy(self):
        app_js = os.path.join(DOCS, "js", "app.js")
        node_code = r"""
const fs = require('fs'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
function sliceFn(a, b) {
  const s = src.indexOf(a), e = src.indexOf(b, s);
  if (s < 0 || e < 0) throw new Error('missing ' + a);
  return src.slice(s, e);
}
const els = {};
const mkEl = (id) => ({ id, value: '', style: {}, textContent: '', classList: { contains: () => false, toggle: () => {} }, options: [{ value: '0' }, { value: '10000' }] });
const getEl = (id) => (els[id] ||= mkEl(id));
const document = {
  getElementById: getEl,
  querySelector: (sel) => sel === '.nav-btn.active' ? { dataset: { tab: 'browse' } } : null,
  querySelectorAll: () => [],
};
let lastHash = '';
const window = { location: { hash: '' } };
const history = {
  replaceState: (_a, _b, h) => { lastHash = h; window.location.hash = h; },
  pushState: (_a, _b, h) => { lastHash = h; window.location.hash = h; },
};
let lookupMode = 'single', lookupSubFilter = 'all', activeLookupMode = false, suppressHashSync = false, browseSortCustomized = false;
let browseView = 'elements', currentSheetUid = '';
const SORT_STATE = { browse: { col: 'var', dir: 1 } };
const compareMap = new Map();
const DB = { byUid: {}, legacyTeorfByUid: {} };
const calls = [];
function syncAllMasterCheckboxes() {}
function syncSortPresetSelect() { calls.push(['syncSort', browseSortCustomized, { ...SORT_STATE.browse }]); }
function updateCompareBars() {}
function switchTab() {}
function toggleBatchDrawer(v) { calls.push(['batchDrawer', v]); }
function runLookup(pushUrl = true, preserveSubFilter = false) {
  calls.push(['runLookup', pushUrl, preserveSubFilter]);
  if (!preserveSubFilter) browseSortCustomized = false;
  if (!preserveSubFilter) lookupSubFilter = 'all';
  activeLookupMode = true;
}
function setLookupSubFilter(f, syncUrl = true) {
  lookupSubFilter = f;
  calls.push(['setLf', f, syncUrl]);
}
function renderBrowse() {}
function setBrowseView() {}
function showViewCopyNotice() {}
function getActiveTabId() { return 'browse'; }
function dl() {}

const ctx = {
  document, window, history, URLSearchParams, console, JSON, Number, String, Boolean, Array, Object, Set, Map, Date, Error,
  syncAllMasterCheckboxes, syncSortPresetSelect, updateCompareBars, switchTab, toggleBatchDrawer,
  runLookup, setLookupSubFilter, renderBrowse, setBrowseView, showViewCopyNotice, getActiveTabId, dl,
  DB, compareMap, SORT_STATE, calls,
  get lookupMode() { return lookupMode; }, set lookupMode(v) { lookupMode = v; },
  get lookupSubFilter() { return lookupSubFilter; }, set lookupSubFilter(v) { lookupSubFilter = v; },
  get activeLookupMode() { return activeLookupMode; }, set activeLookupMode(v) { activeLookupMode = v; },
  get suppressHashSync() { return suppressHashSync; }, set suppressHashSync(v) { suppressHashSync = v; },
  get browseSortCustomized() { return browseSortCustomized; }, set browseSortCustomized(v) { browseSortCustomized = v; },
  get browseView() { return browseView; }, set browseView(v) { browseView = v; },
  get currentSheetUid() { return currentSheetUid; }, set currentSheetUid(v) { currentSheetUid = v; },
};
const body = 'const PAN_RELEASE_ID="test";\n'
  + sliceFn('async function loadPanSettingsFile(', '\nfunction toggleMobileFilters(')
  + '\n' + sliceFn('function syncUrlState(', '\nasync function copyCurrentViewLink(');
vm.runInNewContext(body, ctx);

(async () => {
  const singleCfg = { resource: 'DarkGenomeDB', tab: 'browse', lookupMode: 'single', q: 'HML-2', flank: '10000', lookupSubFilter: 'internal', browseSortCustomized: true, sort: { col: 'freq', dir: -1 } };
  await ctx.loadPanSettingsFile({ name: 's.json', text: async () => JSON.stringify(singleCfg) });
  const singleRes = { lf: lookupSubFilter, sortCustom: browseSortCustomized, sort: SORT_STATE.browse, flank: getEl('coord-flank').value, hash: lastHash };

  // Also verify legacy PanDarkDB settings files remain backward-compatible on import
  const batchCfg = { resource: 'PanDarkDB', tab: 'browse', lookupMode: 'batch', q: '', batchText: 'SECRET_PATIENT_GENE_1\nchr1\t100\t200', flank: '10000', lookupSubFilter: 'partial', browseSortCustomized: true, sort: { col: 'fst', dir: -1 } };
  await ctx.loadPanSettingsFile({ name: 'b.json', text: async () => JSON.stringify(batchCfg) });
  const batchRes = { lf: lookupSubFilter, sortCustom: browseSortCustomized, sort: SORT_STATE.browse, flank: getEl('coord-flank').value, hash: lastHash, batchVal: getEl('batch-q').value };
  console.log(JSON.stringify({ singleRes, batchRes }));
})();
"""
        ev = subprocess.run(["node", "-e", node_code, app_js], capture_output=True, text=True, check=True)
        out = json.loads(ev.stdout)
        self.assertEqual(out["singleRes"]["lf"], "internal")
        self.assertTrue(out["singleRes"]["sortCustom"])
        self.assertEqual(out["singleRes"]["sort"], {"col": "freq", "dir": -1})
        self.assertEqual(out["singleRes"]["flank"], "10000")
        self.assertIn("lf=internal", out["singleRes"]["hash"])
        self.assertIn("flank=10000", out["singleRes"]["hash"])
        self.assertIn("sort=freq", out["singleRes"]["hash"])
        self.assertEqual(out["batchRes"]["lf"], "partial")
        self.assertTrue(out["batchRes"]["sortCustom"])
        self.assertEqual(out["batchRes"]["sort"], {"col": "fst", "dir": -1})
        self.assertEqual(out["batchRes"]["flank"], "10000")
        self.assertIn("SECRET_PATIENT_GENE_1", out["batchRes"]["batchVal"])
        self.assertNotIn("SECRET_PATIENT_GENE_1", out["batchRes"]["hash"])
        self.assertIn("lf=partial", out["batchRes"]["hash"])

    def test_local_api_health(self):
        sys.path.insert(0, os.path.join(ROOT, "api"))
        import server as pan_api
        srv = ThreadingHTTPServer(("127.0.0.1", 0), pan_api.DarkGenomeHandler)
        port = srv.server_address[1]
        t = threading.Thread(target=srv.serve_forever, daemon=True)
        t.start()
        try:
            with urlopen(f"http://127.0.0.1:{port}/api/health") as resp:
                health = json.loads(resp.read())
            self.assertEqual(health["status"], "ok", health)
            self.assertEqual(health["sqlite_counts"]["ncorfs"], 7391)
            self.assertEqual(health["mismatches"], [])
            self.assertEqual(health["browser_catalog_records"], 76869)
            self.assertEqual(health["release_id"], self.manifest["release_id"])
            xp_uid = next(o["uid"] for o in self.te_orfs if o["lid"] == "HERVH_Xp22.33" and o["ft"] == "pro")
            from urllib.parse import quote
            with urlopen(f"http://127.0.0.1:{port}/api/te_orfs?uid={quote(xp_uid, safe='')}") as resp:
                rows = json.loads(resp.read())["results"]
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["n_intact"], 561)
            self.assertEqual(rows[0]["total_haps"], 561)
            self.assertEqual(rows[0]["intact_freq"], 1.0)
            self.assertEqual(rows[0]["denom_source"], "singleframe_754_sexgated")
            self.assertIsNone(rows[0]["denom_flag"])
            # New rebuild endpoints
            with urlopen(f"http://127.0.0.1:{port}/api/hml2_all?chrom=chr1&limit=5") as resp:
                self.assertEqual(resp.status, 200)
                self.assertEqual(len(json.loads(resp.read())["results"]), 5)
            with urlopen(f"http://127.0.0.1:{port}/api/nonref_herv?hml2=1&limit=5") as resp:
                self.assertEqual(resp.status, 200)
                self.assertEqual(len(json.loads(resp.read())["results"]), 5)
            with urlopen(f"http://127.0.0.1:{port}/api/shards/herv?chrom=chr22&limit=5") as resp:
                self.assertEqual(resp.status, 200)
                sh = json.loads(resp.read())
                self.assertEqual(sh["shard_total"], 5523)
                self.assertEqual(len(sh["results"]), 5)
            with urlopen(f"http://127.0.0.1:{port}/api/shards/te?chrom=chr22&start=10510000&end=10520000&limit=5") as resp:
                self.assertEqual(resp.status, 200)
                st = json.loads(resp.read())
                self.assertGreaterEqual(len(st["results"]), 1)
                self.assertEqual(st["shard_total"], 80685)
            # alt_fix_unplaced column-offset check
            with urlopen(f"http://127.0.0.1:{port}/api/shards/herv?chrom=alt_fix_unplaced&limit=2") as resp:
                self.assertEqual(resp.status, 200)
                af = json.loads(resp.read())["results"]
                self.assertEqual(len(af), 2)
                self.assertIsInstance(af[0]["start"], int)
                self.assertIsInstance(af[0]["end"], int)
                self.assertEqual(af[0]["cytoband"], "alt_or_unplaced")
            # Expansion expression endpoints
            with urlopen(f"http://127.0.0.1:{port}/api/expr/groups") as resp:
                eg = json.loads(resp.read())
                self.assertEqual(eg["n_groups"], 111)
                laml = next(g for g in eg["groups"] if g["code"] == "TCGA_TUM::LAML")
                self.assertTrue(laml["exclude_from_default_cs_tier"])
            with urlopen(f"http://127.0.0.1:{port}/api/expr/search?cls=LTR&tier=CANCER_SPECIFIC_STRICT&limit=5") as resp:
                es = json.loads(resp.read())
                self.assertEqual(es["matched"], 1442)
                self.assertEqual(len(es["results"]), 5)
            with urlopen(f"http://127.0.0.1:{port}/api/expr/junctions?type=retro&tier=CANCER_SPECIFIC_STRICT&limit=3") as resp:
                ej = json.loads(resp.read())
                self.assertEqual(len(ej["results"]), 3)
            with urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?gene=WASH7P&limit=3") as resp:
                ee = json.loads(resp.read())
                self.assertGreaterEqual(len(ee["results"]), 1)
            with urlopen(f"http://127.0.0.1:{port}/api/expr/locus?f_id=0") as resp:
                el = json.loads(resp.read())
                self.assertEqual(len(el["profile"]), 111)
            if os.path.isfile(os.path.join(DATA, "public_kidney_medulla_herv_tpm.json.gz")):
                with urlopen(f"http://127.0.0.1:{port}/api/kidney_medulla?limit=3") as resp:
                    km = json.loads(resp.read())
                    self.assertEqual(len(km["results"]), 3)
                with urlopen(f"http://127.0.0.1:{port}/api/kidney_medulla?nonref=1&limit=5") as resp:
                    kn = json.loads(resp.read())
                    self.assertGreaterEqual(len(kn["results"]), 5)
            if os.path.isfile(os.path.join(DATA, "tandem_754hap_locus_summary.json.gz")):
                with urlopen(f"http://127.0.0.1:{port}/api/tandem_herv?poly_only=1&limit=5") as resp:
                    th = json.loads(resp.read())
                    self.assertGreaterEqual(len(th["results"]), 5)
        finally:
            srv.shutdown()
            srv.server_close()

    def test_rebuild_20261217_invariants(self):
        # Zero HML-2 automated rows & zero cross-sex / denominator violations in te_orfs
        self.assertEqual(sum(1 for o in self.te_orfs if o.get("sub") == "HML-2"), 0)
        self.assertEqual(sum(1 for o in self.te_orfs if o.get("nh_flag") == "denom_mismatch_hg002_split"), 0)
        for o in self.te_orfs:
            self.assertIn(o.get("tier"), ("INTACT_FULL", "PARTIAL_ORF", "DOMAIN_FRAGMENT"))
            self.assertLessEqual(o["n_int"], o["nh"], o["uid"])
            if o["c"] == "chrX":
                self.assertLessEqual(o["nh"], 561, o["uid"])
            elif o["c"] == "chrY":
                self.assertLessEqual(o["nh"], 190, o["uid"])
            else:
                self.assertLessEqual(o["nh"], 754, o["uid"])
        # Ghost CHM13-coord duplicate HML-2_8q24.3c absent; real locus has verified GRCh38 span
        self.assertFalse(any(x.get("id") == "HML-2_8q24.3c" for x in self.hml2))
        self.assertFalse(any(x.get("id") == "HML-2_8q24.3c" for x in self.te_loci))
        real_8q = next(x for x in self.hml2 if x["id"] == "GEVE_HML-2_chr8_145022315")
        self.assertEqual((real_8q["c"], real_8q["s"], real_8q["e"], real_8q["st"]), ("chr8", 145021244, 145028834, "-"))
        # Mislabeled solo-LTR prv fixed
        by_id = {x["id"]: x for x in self.hml2}
        for sid in ("KCON_NOVEL_LTR5_Hs_chr5_4537481", "KCON_NOVEL_LTR5_Hs_chr7_158980690", "POLYLTR_LTR5_chr9_63823057"):
            self.assertEqual(by_id[sid]["prv"], 0, sid)
            self.assertGreater(by_id[sid]["sltr"], 0, sid)
        # Authoritative r754 canonical invariants
        by_loc = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        for x in self.hml2:
            r = x.get("r754")
            if not r:
                continue
            self.assertEqual(r["kn"] + r["err"], r["el"], x.get("loc"))
            self.assertIn(r["el"], (754, 561, 190), x.get("loc"))
            self.assertEqual(r["prv"] + r["mc"] + r["delp"] + r["sltr"] + r["rem"] + r["frag"] + r["pre"], r["kn"], x.get("loc"))
        self.assertEqual(by_loc["HML-2_19p12b"]["r754"]["prv"], 121)
        self.assertEqual(by_loc["HML-2_3q13.2"]["r754"]["sc"]["gag"], 662)
        self.assertEqual(by_loc["HML-2_19q13.42"]["r754"]["dr"]["acc"], 0)
        self.assertEqual(by_loc["HML-2_19q13.42"]["r754"]["rem"], 753)
        self.assertEqual(by_loc["HML-2_1q24.1"]["r754"]["dr"]["acc"], 750)
        self.assertEqual(by_loc["HML-2_19p12d"]["r754"]["prv"], 3)
        self.assertEqual(by_loc["HML-2_19p12d"]["r754"]["pre"], 751)
        # Divergent ancient loci are NOT misclassified as pre-integration
        hr = load_json("hml2_rebuild_754hap.json.gz")
        hr_by = {x["locus_id"]: x for x in hr["loci"]}
        for dloc in ("HML-2_8p22", "HML-2_8q24.3b", "HML-2_17p13.1_hg38"):
            self.assertEqual(hr_by[dloc]["pre"], 0, dloc)
            self.assertGreater(hr_by[dloc]["rem"], 700, dloc)
        # Track 2 catalogs & class labels
        h2_all = load_json("rm424_all_hml2_1259.json.gz")
        nr = load_json("nonref_herv_473.json.gz")
        self.assertEqual(len(h2_all), 1259)
        self.assertEqual(len(nr), 463)
        self.assertEqual(Counter(x["cls"] for x in nr), Counter({"LINE-1": 368, "HML-2": 57, "HERV_LTR": 34, "HERV-E": 2, "HML-3": 1, "HERV-I": 1}))
        self.assertFalse(any(x["sub"] == "INS" for x in nr))
        # Shard manifest & GitHub 100 MB file limit (strictly < 50 MB everywhere)
        self.assertEqual(self.manifest["shards"]["file_count"], 53)
        self.assertLess(self.manifest["shards"]["max_file_bytes"], 10 * 1024 * 1024)
        for root_dir in (DOCS, os.path.join(ROOT, "api")):
            for dp, _, fns in os.walk(root_dir):
                for fn in fns:
                    fp = os.path.join(dp, fn)
                    self.assertLess(os.path.getsize(fp), 50 * 1024 * 1024, fp)

    def test_expansion_20261217_clades_and_expr(self):
        # v2 HERV clade classifier parity across all 26 HERV shards
        hdir = os.path.join(DATA, "shards", "herv")
        clade_prim = Counter()
        total_prim = 0
        for fn in sorted(os.listdir(hdir)):
            if not fn.endswith(".herv.json.gz") or fn == "alt_fix_unplaced.herv.json.gz":
                continue
            with gzip.open(os.path.join(hdir, fn), "rt", encoding="utf-8") as fh:
                for r in json.load(fh):
                    clade_prim[r[5]] += 1
                    total_prim += 1
        self.assertEqual(total_prim, 523082)
        self.assertEqual(clade_prim["HML-2"], 1259)
        self.assertEqual(clade_prim["HML-6"], 503)
        self.assertEqual(clade_prim["HML-7"], 227)
        self.assertEqual(clade_prim["HML-8"], 2221)
        self.assertEqual(clade_prim["MER41"], 5696)
        self.assertEqual(clade_prim["MER4/HERV-4"], 9635)
        hervk_sum = sum(clade_prim[f"HML-{i}"] for i in range(1, 11)) + clade_prim["ERVK-other"]
        self.assertEqual(hervk_sum, 7499)

        # Manifest & receipt checks for recount3 111-group retrotransposon TPM bundle
        em = self.manifest.get("expr")
        self.assertIsNotNone(em)
        self.assertEqual(em["metric"], "recount3_coverage_TPM")
        self.assertEqual(em["clade_classifier_version"], "v2_strict_boundary_repclass_gated")
        self.assertEqual(em["n_groups"], 111)
        self.assertEqual(em["n_samples_ok"], 28858)
        self.assertEqual(em["file_count"], 188)
        self.assertEqual(len(em["group_shards"]), 111)
        self.assertEqual(len(em.get("tx_models") or {}), 25)
        self.assertEqual(len(em.get("rm_arch") or {}), 25)
        self.assertLess(em["max_file_bytes"], 10 * 1024 * 1024)
        self.assertTrue(em["laml_excluded_from_default_cs_tier"])
        # Exact parity between full and indexed counts for every non-LOW tier
        for k, v in em["tier_counts_full"].items():
            if "::LOW" in k:
                continue
            self.assertEqual(em["tier_counts_indexed"][k], v, k)
        # No DNA/RC/Unknown classes in vocab
        edir = os.path.join(DATA, "expr")
        with open(os.path.join(edir, "vocab.json"), "r", encoding="utf-8") as fh:
            vocab = json.load(fh)
        with open(os.path.join(edir, "groups_111.json"), "r", encoding="utf-8") as fh:
            g111 = json.load(fh)
        self.assertEqual(g111.get("gencode_release"), "v50")
        self.assertEqual(vocab["top_class"], ["GENE", "LTR", "LINE", "SINE", "Retroposon", "PLE"])
        # Spot-check binary shard raw lengths for Kidney - Medulla (032) and LAML (067)
        exp_raw = 3 * em["n_features_indexed_web"]
        for gid in ("000", "032", "067", "110"):
            with gzip.open(os.path.join(edir, "g", f"{gid}.bin.gz"), "rb") as fh:
                raw = fh.read()
            self.assertEqual(len(raw), exp_raw, gid)
        # Tandem HERV 754-haplotype & dual-mode public kidney invariants
        tp = os.path.join(DATA, "tandem_754hap_locus_summary.json.gz")
        if os.path.isfile(tp):
            td = load_json("tandem_754hap_locus_summary.json.gz")
            tloci = td.get("loci", [])
            self.assertEqual(len(tloci), 228)
            by_tid = {x["locus_id"]: x for x in tloci}
            self.assertEqual(by_tid["TH_176_HML2_chr7_4582k"]["max_n_units"], 6)
            self.assertEqual(by_tid["TH_176_HML2_chr7_4582k"]["n_hprc_ok"], 754)
            self.assertEqual(by_tid["TH_097_HERVH_chr19_43323k"]["max_n_units"], 12)
            self.assertEqual(by_tid["TH_046_HERVH_chr11_94345k"]["max_n_units"], 8)
            self.assertEqual(by_tid["TH_017_HERVE_chr1_206052k"]["max_n_units"], 4)
            self.assertEqual(sum(1 for x in tloci if x["classification"] == "SINGLE_TO_TANDEM_POLYMORPHIC"), 47)
            self.assertEqual(sum(1 for x in tloci if x["classification"] == "TRUE_DIRECT_TANDEM_POLYMORPHIC"), 13)
            self.assertEqual(sum(1 for x in tloci if x["classification"] == "NESTED_L1_OR_SVA_INSERTION"), 20)
            self.assertGreaterEqual(td.get("expr_crosslink", {}).get("n_loci_linked_ltr", 0), 220)
        kp = os.path.join(DATA, "public_kidney_medulla_herv_tpm.json.gz")
        if os.path.isfile(kp):
            kd = load_json("public_kidney_medulla_herv_tpm.json.gz")
            self.assertEqual(kd.get("n_samples_done"), 12)
            self.assertEqual(kd.get("quantification_mode"), "dual_total_and_indep_shared_denom")
            self.assertGreater(len(kd.get("herv_rows", [])), 30000)
            self.assertGreaterEqual(len(kd.get("nonref_hervs", [])), 40)
            cols = kd["herv_cols"]
            ci = {c: i for i, c in enumerate(cols)}
            by_kid = {r[ci["id"]]: r for r in kd["herv_rows"]}
            # Direction-respecting overlap checks
            r_3q = by_kid["HERVK-int__3q12.3__chr3_101691893_101701015_p"]
            self.assertEqual(r_3q[ci["overlap_class"]], "ANNOTATED_TE_TRANSCRIPT")
            self.assertEqual(r_3q[ci["host_sub_valid"]], 0)
            self.assertGreater(r_3q[ci["med_tot"]], r_3q[ci["med_non_gc"]])
            r_c11 = by_kid["LTR5B__11q21__chr11_93744697_93745652_m"]
            self.assertEqual(r_c11[ci["overlap_class"]], "TE_TSS_INITIATED")
            self.assertEqual(r_c11[ci["host_sub_valid"]], 0)
            self.assertGreater(r_c11[ci["med_tot"]], 1.0)
            r_aco = by_kid["LTR5_Hs__1p32.3__chr1_54636121_54637097_m"]
            self.assertEqual(r_aco[ci["overlap_class"]], "EXONIZED_INTERNAL_OR_3P")
            self.assertEqual(r_aco[ci["host_sub_valid"]], 1)

    def test_wave2_20261218_profiles_repeats_and_freqs(self):
        # Consensus structural profiles + exact breaks + TSDs
        cp = load_json("te_cons_profiles.json.gz")
        self.assertEqual(cp["n_profiles"], 9312)
        loci = cp["loci"]
        nonref_l1_ids = {
            x["id"] for x in self.te_loci
            if x.get("rs") in ("ABSENT", "empty_site")
            and (x.get("cls") == "NonLTR_Retrotransposon_LINE1" or x.get("fam") == "LINE-1")
        }
        self.assertEqual(sum(1 for lid in nonref_l1_ids if lid in loci), len(nonref_l1_ids))
        ervw = loci["CURATED_ERVW-1"]
        self.assertEqual(ervw["l5"][0], "LTR17")
        self.assertEqual(ervw["l3"][0], "LTR17")
        self.assertEqual(ervw["tsd"][:4], ["CAAC", "CAAC", 4, 0])
        self.assertEqual(len(ervw["gb"]["env"]["b"]), 0)
        k102_cp = loci["GEVE_HML-2_chr1_155627590"]
        self.assertEqual(k102_cp["tsd"][:4], ["GGGATG", "GGGATG", 6, 0])
        l1 = loci["GEVE_L1PA3_chr19_43242872"]
        self.assertEqual(len(l1["gb"]["orf2p"]["b"]), 5)
        self.assertGreaterEqual(sum(1 for v in loci.values() if "tsd" in v), 2200)

        # Non-HERV TE repeats & SVA VNTRs
        nh = load_json("nonherv_te_repeats.json.gz")
        self.assertEqual(nh["n_total"], 22928)
        self.assertEqual(nh["n_poly"], 11715)
        self.assertEqual(nh["by_mechanism"]["SVA_VNTR_POLYMORPHIC"], 2148)

        # Zero bogus autosomal 0% frequency on GRCh38-present loci (only verified 463/463-deleted GRCh38-private PRIMA4_LTR)
        rem_tl = [x["id"] for x in self.te_loci if x.get("rs") != "empty_site" and (x.get("nh") or 0) > 0 and x.get("pf") == 0]
        self.assertEqual(rem_tl, ["POLYLTR_PRIMA4_LTR_chr19_54679941"])
        rem_h2 = [x["id"] for x in self.hml2 if x.get("et") != "empty_site" and (x.get("nh") or 0) > 0 and x.get("pf") == 0]
        self.assertEqual(rem_h2, [])
        ltr16 = next(x for x in self.te_loci if x["id"] == "POLYLTR_LTR16D2_chr12_10961538")
        self.assertEqual((ltr16["np"], ltr16["nh"], ltr16["pf"]), (754, 754, 1.0))
        self.assertEqual(ltr16["polyltr_sv"][:3], [22, 463, -431])

        # GENCODE v50 lncRNAs & pseudogenes (incl. 1q22 chimeric locus ENSG00000287839)
        lnc = load_json("lncrna_te_exons.json.gz")
        pg = load_json("pseudogenes_te.json.gz")
        self.assertGreater(len(lnc), 25000)
        self.assertTrue(any(g["ensg"] == "ENSG00000287839" and g.get("tx_fusion") for g in pg))
        k102 = next(x for x in self.hml2 if x["id"] == "GEVE_HML-2_chr1_155627590")
        self.assertEqual(k102["tx_fusion"]["partner_uid"], "pg:ENSG00000287839")

        # Frontend hygiene: zero legacy tandem jargon or generic ORF2p disruption string
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_js = fh.read()
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh:
            expr_js = fh.read()
        self.assertEqual(subprocess.run(["node", "--check", os.path.join(DOCS, "js", "expr.js")], capture_output=True).returncode, 0)
        for bad in ("Internal unit (I", "Expanded copy (>", "ORF2p disrupted by premature stop / frameshift"):
            self.assertNotIn(bad, app_js)
        self.assertIn("renderCatSchematicForExpr", expr_js)
        self.assertIn("openNonhervRepeatSheet", expr_js)
        # Ensure renderCladeArchitectureAndRoutes hits renderTeConsensusSchematicSvg for gamma_class1 (HERVH/ERVW)
        self.assertIn("if (hervProf) {", app_js)
        self.assertNotIn("['beta_hervk', 'spuma_hervl', 'metaviridae', 'other_rt', 'gamma_herv'", app_js)

    def test_audit_20261218_all_classes(self):
        # 1. Single authoritative tier across all 1,259 HML-2 loci (HML-2 vs LTR shards) + all 111 group bins valid
        expr_dir = os.path.join(DATA, "expr")
        vocab = load_json(os.path.join("expr", "vocab.json"))
        g111 = load_json(os.path.join("expr", "groups_111.json"))
        hml2_full = load_json(os.path.join("expr", "hml2_1259_full_111grp.json.gz"))
        K = g111["n_features_indexed"]
        self.assertEqual(len(hml2_full["loci"]), 1259)
        self.assertEqual(len(g111["groups"]), 111)
        h_by_fid = {loc["f_id"]: loc for loc in hml2_full["loci"]}
        ltr_tiers = {}
        for fn in ("features_ltr_0.json.gz", "features_ltr_1.json.gz", "features_ltr_2.json.gz"):
            for r in load_json(os.path.join("expr", fn)):
                if r[0] in h_by_fid:
                    ltr_tiers[r[0]] = (r[2], vocab["tier"][r[16]], r[16])
        self.assertEqual(len(ltr_tiers), 1259)
        tier_diffs = [fid for fid, loc in h_by_fid.items() if loc.get("tier") != ltr_tiers[fid][1] or loc.get("tier_i") != ltr_tiers[fid][2]]
        self.assertEqual(tier_diffs, [], f"HML-2 vs LTR tier mismatch: {tier_diffs[:5]}")
        # Verify all 111 binary group shards exist and match exact byte length 3 * K (u16 med + u8 pct*2)
        for g in g111["groups"]:
            bp = os.path.join(expr_dir, "g", f"{g['id']:03d}.bin.gz")
            self.assertTrue(os.path.isfile(bp), bp)
            with gzip.open(bp, "rb") as fh:
                raw = fh.read()
            self.assertEqual(len(raw), 3 * K, f"Bad bin size for group {g['id']}: {len(raw)} vs {3 * K}")

        # 2. Exonized TE links: zero disjoint TSS rows, 100% of te_f_ids resolved in exonized_te_meta.json.gz
        te_meta_doc = load_json(os.path.join("expr", "exonized_te_meta.json.gz"))
        meta_fids = {r[0] for r in te_meta_doc["rows"]}
        self.assertEqual(len(meta_fids), len(te_meta_doc["rows"]))
        disjoint = 0
        unresolved = 0
        tot_ex = 0
        row_tss = 0
        for i in range(5):
            for r in load_json(os.path.join("expr", f"exonized_tx_links_{i}.json.gz")):
                tot_ex += 1
                if r[0] not in meta_fids:
                    unresolved += 1
                txs = {x for x in (r[13] or "").split(",") if x}
                tsxs = {x for x in (r[14] or "").split(",") if x}
                if r[11]:
                    row_tss += 1
                    if not tsxs or not tsxs.issubset(txs):
                        disjoint += 1
                else:
                    self.assertEqual(tsxs, set())
        self.assertEqual(tot_ex, 417814)
        self.assertEqual(unresolved, 0)
        self.assertEqual(disjoint, 0)
        self.assertEqual(row_tss, 46555)

        # 3 & 4. Manifest tracks js/expr.js, 76,885 total after DISCOV audit cleanup, 168 classified arrays, zero /754 literals in app.js
        self.assertIn("js/expr.js", self.manifest["assets"])
        self.assertEqual(self.manifest["counts"]["browser_catalog_records"], 76869)
        self.assertEqual(self.manifest["counts"]["tandem_herv_classified_arrays"], 168)
        self.assertEqual(self.manifest["counts"]["tandem_herv_standalone_records"], 97)
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_js = fh.read()
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh:
            expr_js = fh.read()
        self.assertIn("const PAN_BUILD_DATE = '2026-12-31';", app_js)
        self.assertNotIn("/754", app_js)
        self.assertNotIn("/ 754", app_js)
        self.assertNotIn("MAX_EXPORT_ROWS", expr_js)
        self.assertNotIn("# warning: Truncated", expr_js)
        self.assertNotIn("browser export cap", expr_js)
        self.assertIn("e - s > 25000", app_js)
        self.assertIn("e - r.start > 25000", app_js)
        self.assertIn("x.bp <= 25000", app_js)
        self.assertIn("function buildRecordSearchText(", app_js)
        self.assertIn("function getRecordExons(", app_js)
        self.assertIn("function ensureDetailData(", app_js)
        self.assertIn("function ensureFullCatalog(", app_js)
        self.assertIn("function runWhenFullCatalogReady(", app_js)
        self.assertIn("function applyBrowseBootstrap(", app_js)
        self.assertIn("function renderRmArchAndExonSvg(", expr_js)
        self.assertIn("function renderHostTranscriptContextSvg(", expr_js)
        self.assertIn("function formatStructLabel(", expr_js)
        self.assertIn("__TRUE_HERV__", expr_js)
        self.assertIn("LTR_HERV", expr_js)
        # Verify THE1A__1p36.21__chr1_15305545_15308092_p (Dfam 4.0 dual-length MaLR) & FHAD1 per-tx CDS accuracy
        with gzip.open(os.path.join(DATA, "expr", "rm_arch", "chr1.rm.json.gz"), "rt", encoding="utf-8") as fh:
            rm1 = json.load(fh)
        with open(os.path.join(DATA, "expr", "rm_arch", "vocab.json"), "r", encoding="utf-8") as fh:
            rmv = json.load(fh)
        the1a_id = "THE1A__1p36.21__chr1_15305545_15308092_p"
        self.assertIn(the1a_id, rm1)
        the1a_segs, the1a_links = rm1[the1a_id]
        self.assertEqual(len(the1a_segs), 8)
        self.assertTrue(any(rmv["rep"][s[3]] == "THE1A" and s[9] == 1 and s[8] == 1580 for s in the1a_segs))
        self.assertTrue(any(rmv["rep"][s[3]] == "AluY" and s[9] == 3 and s[2] == 0 for s in the1a_segs))
        link_cr_by_tx = {lk[10][0]: lk[4] for lk in the1a_links}
        self.assertEqual(link_cr_by_tx.get("375996.6"), 3)  # FHAD1-204 retained_intron -> PC_GENE_OTHER_EXON (not CDS)
        self.assertEqual(link_cr_by_tx.get("375997.8"), 2)  # FHAD1-205 protein_coding -> CDS
        self.assertEqual(link_cr_by_tx.get("524761.5"), 2)  # FHAD1-220 protein_coding -> CDS
        self.assertEqual(link_cr_by_tx.get("375995.3"), 2)  # FHAD1-203 protein_coding -> CDS
        with gzip.open(os.path.join(DATA, "expr", "tx_models", "chr1.tx.json.gz"), "rt", encoding="utf-8") as fh:
            tx1 = json.load(fh)
        self.assertIn("ENSG00000142621.23", tx1["gc"])
        self.assertEqual(tx1["gc"]["ENSG00000142621.23"][0], "688493.1")
        with gzip.open(os.path.join(DATA, "shards", "herv", "chr1.herv.json.gz"), "rt", encoding="utf-8") as fh:
            h1 = {r[0]: r for r in json.load(fh)}
        self.assertEqual(h1[the1a_id][7], "provirus_2ltr")
        fix_rec = self.manifest["expr"].get("exon_arch_and_coding_role_fix_20261218") or {}
        self.assertEqual(fix_rec.get("coding_role_final_counts", {}).get("CDS"), 23418)
        self.assertEqual(sum((fix_rec.get("coding_role_final_counts") or {}).values()), 417814)
        self.assertIn("if (!summaryViewsBuilt && DB.unified.length) buildSummaryViews();", app_js)
        self.assertIn("|| a.name.localeCompare(b.name);", app_js)
        boot_path = os.path.join(DATA, "browse_bootstrap.json.gz")
        self.assertTrue(os.path.isfile(boot_path), "browse_bootstrap.json.gz missing")
        with gzip.open(boot_path, "rt", encoding="utf-8") as bfh:
            boot_doc = json.load(bfh)
        self.assertEqual(boot_doc.get("total_unified"), 91366)
        self.assertEqual(boot_doc.get("total_catalog"), 76869)
        self.assertEqual(len(boot_doc.get("rows") or []), 50)
        self.assertLess(os.path.getsize(boot_path), 100_000)
        self.assertNotIn("DB.byUid[`nc:${base}`]", expr_js)
        self.assertIn("DB.byUid[`ncg:${base}`]", expr_js)
        self.assertIn("activeBinGid", expr_js)
        self.assertIn("reqSeq", expr_js)
        self.assertIn("setExprExportEnabled", expr_js)
        self.assertIn("cls === 'ltr' ? document.getElementById('ef-clade').value : ''", expr_js)
        self.assertIn("cls !== 'hml2' && document.getElementById('ef-f-tss').checked", expr_js)
        self.assertIn("<th>% of exon covered</th>", expr_js)
        self.assertNotIn("<th>% TE</th>", expr_js)
        self.assertNotIn("pct_ge1", expr_js)
        self.assertNotIn("≥1", expr_js)
        self.assertNotIn("&ge;1 TPM", expr_js)
        self.assertIn("getExprUrlParams", expr_js)
        self.assertIn("setPendingExprParams", expr_js)
        self.assertIn("prev.mode === 'expr'", app_js)
        self.assertIn("panRegisterExprSheet", app_js)
        self.assertIn("x.r754", app_js)
        self.assertIn("Total prv-bearing", app_js)
        self.assertIn("series_754_kcon_total_prv_bearing", app_js)
        self.assertNotIn("if (r.kind === 'hml2' && (r.cnv.mc || 0) > 0) r.hasTandem = true;", app_js)

        # 5. Manifest distinguishes active GENCODE v50 from legacy v49 secondary kidney/EM inputs
        uv = self.manifest["upstream_versions"]
        self.assertEqual(uv.get("gencode_active_release"), "v50")
        self.assertIn("v50", uv.get("gencode", ""))
        self.assertIn("v49", uv.get("gencode_legacy_secondary", ""))
        self.assertIn("v50", uv.get("genome_hg38", ""))

        # 6. check_upstream_versions.py must fail (exit 1) when offline / unreachable
        import sys
        import importlib.util
        import unittest.mock as mock
        import io
        spec = importlib.util.spec_from_file_location("cuv", os.path.join(ROOT, "scripts", "check_upstream_versions.py"))
        cuv = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(cuv)
        buf = io.StringIO()
        with mock.patch.object(cuv, "fetch_text", side_effect=OSError("offline")), \
             mock.patch.object(sys, "stdout", buf):
            with self.assertRaises(SystemExit) as cm:
                cuv.main()
        self.assertEqual(cm.exception.code, 1)
        self.assertNotIn("All checked upstream references match", buf.getvalue())
        self.assertIn("UNKNOWN", buf.getvalue())

        # Execute JS helpers in Node vm: getL1OrfStat, isChm13OnlyRec, exportTsv true total, single renderBrowse on #browse
        node_code = r"""
const fs = require('fs'), vm = require('vm');
const appSrc = fs.readFileSync(process.argv[1], 'utf8');
const exprSrc = fs.readFileSync(process.argv[2], 'utf8');
const s1 = appSrc.indexOf('const PAN_BUILD_DATE =');
const e1 = appSrc.indexOf('\nlet activeLookupMode', s1);
const ctx = { console };
vm.runInNewContext(appSrc.slice(s1, e1), ctx);
const l1x = ctx.getL1OrfStat({ c: 'chrX', o1h: 561, o2h: 557 }, { c: 'chrX', nh: 561 }, 'orf1', []);
const l1x2 = ctx.getL1OrfStat({ c: 'chrX', o1h: 561, o2h: 557 }, { c: 'chrX', nh: 561 }, 'orf2', []);
const l1xtr = ctx.getL1OrfStat({ c: 'chrX', o1h: 745, o2h: 0 }, { c: 'chrX', nh: 561 }, 'orf1', [{ ft: 'orf1p', n_int: 561, nh: 561 }]);
const l1y = ctx.getL1OrfStat({ c: 'chrY', o1h: 185, o2h: 190 }, { c: 'chrY', nh: 189 }, 'orf2', [{ ft: 'orf2p', n_int: 189, nh: 189 }]);
const chm = ctx.isChm13OnlyRec({ refGenome: 'CHM13' });
const hg = ctx.isChm13OnlyRec({ refGenome: 'GRCh38' });
// Test exportTsv streams >25,000 rows via chunked Blob with mapRow, escaping, and zero truncation
const es = exprSrc.indexOf('function exportTsv(');
const ee = exprSrc.indexOf('\n  function findCatalogRecord(', es);
let captured = null;
const ectx = { PAN_RELEASE_ID: 'rel-test', Blob, dl: (fn, data) => { captured = data; } };
const items30k = Array.from({ length: 30000 }, (_, i) => i === 0 ? ['x\ty\r\nz', 1] : ['v' + i, i]);
ectx.items30k = items30k;
const expMeta = vm.runInNewContext(exprSrc.slice(es, ee) + '\nexportTsv("t.tsv", ["a", "b"], items30k, 30000, { filters: "cls=hml2", mapRow: x => x });', ectx);
const expIsBlob = captured instanceof Blob;
const expText = expIsBlob ? '' : String(captured || '');
// Test describeExprFilters('shards') emits only applicable filters (no stale chrom on hml2/nonref/nhrep; explicit poly_only on nhrep)
const ds1 = exprSrc.indexOf('function describeExprFilters(');
const de1 = exprSrc.indexOf('\n  window.getExprUrlParams =', ds1);
const makeShDom = vals => ({ getElementById: id => vals[id] || null });
const runDesc = (ds, chrom, vals) => {
  const sctx = { STATE: { feat: { cls: 'hml2' }, spl: { ds: 'retro' }, kid: { mode: 'herv' }, shards: { ds, chrom } }, CACHE: { teVocab: { classes: ['LINE/L1', 'SINE/Alu'] } }, document: makeShDom(vals) };
  return vm.runInNewContext(exprSrc.slice(ds1, de1) + '\ndescribeExprFilters("shards");', sctx);
};
const shHerv = runDesc('herv', 'chr1', { 'sh-clade': { value: 'HERV-H' }, 'sh-struct': { value: 'provirus' } });
const shHml2 = runDesc('hml2', 'chr1', { 'sh-pcls': { value: 'polymorphic_del' } });
const shNonref = runDesc('nonref', 'chr1', { 'sh-nrcls': { value: 'HML-2' } });
const shNhPoly1 = runDesc('nhrep', 'chr1', { 'sh-nhpoly': { checked: true }, 'sh-nhnosd': { checked: true }, 'sh-nhn': { value: '3' } });
const shNhPoly0 = runDesc('nhrep', 'chr1', { 'sh-nhpoly': { checked: false }, 'sh-nhnosd': { checked: false } });
const shTe = runDesc('te', 'chr22', { 'sh-tecls': { value: '0' } });
// Test runWhenFullCatalogReady fails visibly without looping or calling action on failed load
const rf1 = appSrc.indexOf('function showCatalogActionError(');
const rf2 = appSrc.indexOf('\nfunction ensureFullCatalog(', rf1);
let actionCalls = 0, noticeMsg = '', ensureCalls = 0;
const fctx = {
  fullCatalogLoaded: false, catalogYieldUrgent: false, activeLookupMode: false, fullCatalogError: new Error('HTTP 500'),
  document: { getElementById: () => ({ textContent: '', innerHTML: '' }) },
  esc: s => String(s), showViewCopyNotice: m => { noticeMsg = m; }, console,
  ensureFullCatalog: () => { ensureCalls++; return Promise.resolve(false); },
};
vm.runInNewContext(appSrc.slice(rf1, rf2), fctx);
const failPromise = fctx.runWhenFullCatalogReady(() => { actionCalls++; return true; }, 'export');
// Test applyUrlState on #browse invokes renderBrowse exactly once
const as1 = appSrc.indexOf('function applyUrlState()');
const ae1 = appSrc.indexOf('\nfunction handleBrowserHistoryNav()', as1);
const ss1 = appSrc.indexOf('function switchTab(');
const se1 = appSrc.indexOf('\ndocument.querySelectorAll(\'.nav-btn\')', ss1);
let rbCount = 0;
const fakeEl = () => ({ value: '', options: [], selectedIndex: -1, style: {}, classList: { toggle() {}, contains() { return false; } }, setAttribute() {} });
const els = { 'tab-browse': fakeEl(), 'single-q': fakeEl(), 'lookup-results': fakeEl() };
const rctx = {
  suppressHashSync: false, lastAppliedHash: '', browseView: 'elements', activeLookupMode: false,
  lookupMode: 'single', lookupSubFilter: 'all', browseSortCustomized: false,
  SORT_STATE: { browse: { col: 'var', dir: 1 } }, compareMap: new Map(), DB: { byUid: {}, legacyTeorfByUid: {} },
  URLSearchParams, window: { location: { hash: '#browse' } },
  document: { getElementById: id => els[id] || null, querySelectorAll: () => [] },
  syncAllMasterCheckboxes() {}, syncSortPresetSelect() {}, updateCompareBars() {},
  toggleBatchDrawer() {}, runLookup() {}, setLookupSubFilter() {}, syncUrlState() {},
  renderBrowse() { rbCount++; }, renderLookupPage() {}, renderSubfamSummary() {}, renderTfSummary() {},
  setBrowseView(v, doRender) { rctx.browseView = v; if (doRender && v === 'elements') rbCount++; },
};
vm.runInNewContext(appSrc.slice(as1, ae1) + '\n' + appSrc.slice(ss1, se1) + '\napplyUrlState();', rctx);
Promise.all([expIsBlob ? captured.text() : Promise.resolve(expText), failPromise]).then(([txt, failRes]) => {
  const expLines = txt.trimEnd().split('\n');
  const expHdrComments = expLines.filter(l => l.startsWith('# '));
  console.log(JSON.stringify({
    l1x: l1x.text, l1x2: l1x2.text, l1xtr: l1xtr.text, l1y: l1y.text, chm, hg,
    expIsBlob, expMeta, hdrComments: expHdrComments.join('\n'),
    headerLine: expLines[expHdrComments.length],
    firstRow: expLines[expHdrComments.length + 1],
    lastLine: expLines[expLines.length - 1],
    dataRows: expLines.length - expHdrComments.length - 1,
    shHerv, shHml2, shNonref, shNhPoly1, shNhPoly0, shTe,
    failRes, actionCalls, ensureCalls, noticeMsg,
    rbCount,
  }));
});
"""
        ev = subprocess.run(["node", "-e", node_code, os.path.join(DOCS, "js", "app.js"), os.path.join(DOCS, "js", "expr.js")], capture_output=True, text=True, check=True)
        out = json.loads(ev.stdout)
        self.assertEqual(out["l1x"], "561/561")
        self.assertEqual(out["l1x2"], "557/561")
        self.assertEqual(out["l1xtr"], "561/561")
        self.assertEqual(out["l1y"], "189/189")
        self.assertTrue(out["chm"])
        self.assertFalse(out["hg"])
        self.assertTrue(out["expIsBlob"])
        self.assertEqual(out["expMeta"]["exportedRows"], 30000)
        self.assertEqual(out["expMeta"]["totalRows"], 30000)
        self.assertGreater(out["expMeta"]["chunks"], 1)
        self.assertEqual(out["dataRows"], 30000)
        self.assertNotIn("Truncated", out["hdrComments"])
        self.assertIn("# exported_rows: 30000", out["hdrComments"])
        self.assertIn("total_matching_rows: 30000", out["hdrComments"])
        self.assertIn("# release: rel-test", out["hdrComments"])
        self.assertIn("# assembly: GRCh38.p14", out["hdrComments"])
        self.assertIn("# filters: cls=hml2", out["hdrComments"])
        self.assertEqual(out["headerLine"], "a\tb")
        self.assertEqual(out["firstRow"], "x y z\t1")
        self.assertEqual(out["lastLine"], "v29999\t29999")
        self.assertIn("chrom=chr1", out["shHerv"])
        self.assertIn("clade=HERV-H", out["shHerv"])
        self.assertNotIn("chrom=", out["shHml2"])
        self.assertIn("pcls=polymorphic_del", out["shHml2"])
        self.assertNotIn("chrom=", out["shNonref"])
        self.assertIn("cls=HML-2", out["shNonref"])
        self.assertNotIn("chrom=", out["shNhPoly1"])
        self.assertIn("poly_only=1", out["shNhPoly1"])
        self.assertIn("exclude_segdup=1", out["shNhPoly1"])
        self.assertIn("min_copies=3", out["shNhPoly1"])
        self.assertIn("poly_only=0", out["shNhPoly0"])
        self.assertNotIn("exclude_segdup=", out["shNhPoly0"])
        self.assertIn("chrom=chr22", out["shTe"])
        self.assertIn("rm_class=LINE/L1", out["shTe"])
        self.assertFalse(out["failRes"])
        self.assertEqual(out["actionCalls"], 0)
        self.assertEqual(out["ensureCalls"], 1)
        self.assertIn("HTTP 500", out["noticeMsg"])
        self.assertEqual(out["rbCount"], 1, f"Expected 1 renderBrowse call on #browse, got {out['rbCount']}")

        # 7. API pagination (offset + limit > 500) and /api/files/ direct download
        import threading
        import urllib.request
        import urllib.error
        aspec = importlib.util.spec_from_file_location("pan_api_srv", os.path.join(ROOT, "api", "server.py"))
        pan_api = importlib.util.module_from_spec(aspec)
        aspec.loader.exec_module(pan_api)
        srv = pan_api.ThreadingHTTPServer(("127.0.0.1", 0), pan_api.DarkGenomeHandler)
        port = srv.server_address[1]
        th = threading.Thread(target=srv.serve_forever, daemon=True)
        th.start()
        try:
            p0 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/hml2_all?limit=10&offset=0").read())
            p1 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/hml2_all?limit=10&offset=10").read())
            self.assertEqual(p0["returned"], 10)
            self.assertEqual(p1["returned"], 10)
            self.assertEqual(p1["offset"], 10)
            self.assertTrue({r["locus_id"] for r in p0["results"]}.isdisjoint({r["locus_id"] for r in p1["results"]}))
            big = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/hml2_all?limit=600").read())
            self.assertEqual(big["returned"], 600)
            mf_raw = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/files/manifest.json").read())
            self.assertEqual(mf_raw["release_id"], self.manifest["release_id"])
            with self.assertRaises(urllib.error.HTTPError) as herr:
                urllib.request.urlopen(f"http://127.0.0.1:{port}/api/files/..%2Findex.html")
            self.assertIn(herr.exception.code, (403, 404))
            ex0 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?limit=3&offset=0").read())
            ex1 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?limit=3&offset=3").read())
            self.assertEqual(ex0["returned"], 3)
            self.assertEqual(ex1["returned"], 3)
            self.assertIn("other_gene_tss_tx_ids", ex0["results"][0])
            self.assertNotEqual(ex0["results"][0], ex1["results"][0])
            extss = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?is_tss=1&limit=3").read())
            self.assertEqual(extss["returned"], 3)
            self.assertTrue(all(r["is_tss"] for r in extss["results"]))
            exq0 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?q=LTR5_Hs&limit=2&offset=0").read())
            exq1 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?q=LTR5_Hs&limit=2&offset=2").read())
            self.assertGreaterEqual(exq0["returned"], 1)
            self.assertIn("te_subfamily", exq0["results"][0])
            if exq1["returned"]:
                self.assertNotEqual(exq0["results"][0], exq1["results"][0])
            exte = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/expr/exonized?te=LTR5_Hs&limit=2").read())
            self.assertGreaterEqual(exte["returned"], 1)
            self.assertTrue(all("ltr5_hs" in (r["te_subfamily"] + r["te_id"]).lower() for r in exte["results"]))
            kn0 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/kidney_medulla?nonref=1&offset=0&limit=2").read())
            kn1 = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/kidney_medulla?nonref=1&offset=2&limit=2").read())
            self.assertEqual(kn0["returned"], 2)
            self.assertEqual(kn1["returned"], 2)
            self.assertTrue({r["id"] for r in kn0["results"]}.isdisjoint({r["id"] for r in kn1["results"]}))
            thp = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/tandem_herv?poly_only=1&limit=5").read())
            self.assertEqual(thp["matched"], 105)
            thu = json.loads(urllib.request.urlopen(f"http://127.0.0.1:{port}/api/tandem_herv?unit_var_only=1&limit=5").read())
            self.assertEqual(thu["matched"], 106)
        finally:
            srv.shutdown()
            srv.server_close()

        # 8. Pass 2 checks: 104 embedded r754, 119 twin_primed L1s, 0 chrY LTR12B unlabeled, manifest receipt
        hml2 = load_json("hml2_322.json")
        self.assertEqual(sum(1 for x in hml2 if x.get("r754")), 104)
        for nid in ("POLYLTR_LTR5_Hs_chr4_9979980", "POLYLTR_LTR5_chr6_26734078", "KCON_NOVEL_LTR5_Hs_chr10_132630708", "POLYLTR_LTR5_Hs_chr19_57485569"):
            self.assertTrue(any(x["id"] == nid and x.get("r754") for x in hml2), nid)
        cp_loci = load_json("te_cons_profiles.json.gz")["loci"]
        self.assertEqual(sum(1 for v in cp_loci.values() if v.get("twin_primed")), 361)
        self.assertIn("strand_mismatch_note", cp_loci.get("POLYLTR_LTR12B_chrY_20083088", {}))
        self.assertIn("audit_pass2_20261218", self.manifest)
        self.assertIn("5&prime;-inverted (twin-primed) LINE-1", app_js)
        self.assertIn("Component fragment (", app_js)

        # 9. UI/data polish checks (2026-12-18):
        #    - Kidney Medulla demoted from #expr-sub-tabs & ex-kid-strip removed
        #    - 75bp tooltip present; Exonized TE rows clickable via data-ex-row-fid
        #    - Single unified track in renderTeConsensusSchematicSvg (no row2Bg / Partial/frag amber)
        #    - DOMAIN_FRAGMENT stubs rendered muted (not amber #d97706 or #92400e)
        #    - hap_diversity.json.gz maps Protein_Missing/Deletion accurately (0 miss > 0; 1p31.1b pol abs=115)
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh:
            expr_js = fh.read()
        self.assertNotIn('data-esub="kidney"', expr_js)
        self.assertIn('id="btn-open-kidney-sub"', expr_js)
        self.assertNotIn("ex-kid-strip", expr_js)
        self.assertNotIn("Kidney Med / Cor", expr_js)
        self.assertIn("75 bp RNA-seq reads", expr_js)
        self.assertIn("data-ex-row-fid=", expr_js)
        self.assertNotIn("Partial/frag", app_js)
        self.assertNotIn("aa frag)</span>", app_js)
        self.assertNotIn("${row2Bg}", app_js)
        self.assertNotIn("${row2Ends}", app_js)
        hd_hml2 = load_json("hap_diversity.json.gz")["hml2"]
        self.assertEqual(hd_hml2["HML-2_1p31.1b"]["dis"]["pol"], {"abs": 115, "canon": 874})
        self.assertEqual(hd_hml2["HML-2_12q24.33"]["dis"]["pro"], {"abs": 550, "canon": 334})
        self.assertEqual(hd_hml2["HML-2_21p13"]["dis"]["pro"], {"abs": 403, "canon": 334})
        self.assertEqual(hd_hml2["HML-2_15q25.2"]["dis"]["gag"], {"del": 122, "canon": 666})
        self.assertFalse(
            any(
                isinstance(v, dict) and any(d.get("miss", 0) > 0 for d in v.get("dis", {}).values())
                for v in hd_hml2.values()
            )
        )
        # Verify HML-2 1p31.1b SVG renders "Gag-Pro-Pol deleted" (not 92%) and 11q12.3 gag lists remainder
        svg_chk = subprocess.run(
            [
                "node", "-e",
                r"""
const fs = require('fs'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
const s = src.indexOf('function renderHml2SchematicSvg(');
const e = src.indexOf('\nfunction renderHml2NonProvSchematicSvg(', s);
const p = JSON.parse(process.argv[2]);
const run = (x) => {
  const ctx = { esc: v => String(v ?? ''), getHml2DisruptMap: r => p.dis[r.loc] || null, renderHml2MinimapStrip: () => '' };
  vm.runInNewContext(src.slice(s, e) + '\nout = renderHml2SchematicSvg(x, x.pt, []);', Object.assign(ctx, { x }));
  return ctx.out;
};
console.log(JSON.stringify({ k1p: run(p.k1p), k11: run(p.k11) }));
""",
                os.path.join(DOCS, "js", "app.js"),
                json.dumps({
                    "k1p": next(x for x in hml2 if x.get("loc") == "HML-2_1p31.1b"),
                    "k11": next(x for x in hml2 if x.get("loc") == "HML-2_11q12.3"),
                    "dis": {"HML-2_1p31.1b": hd_hml2["HML-2_1p31.1b"]["dis"], "HML-2_11q12.3": hd_hml2["HML-2_11q12.3"]["dis"]},
                }),
            ],
            capture_output=True, text=True, check=True,
        )
        sv2 = json.loads(svg_chk.stdout)
        self.assertIn("Gag-Pro-Pol deleted", sv2["k1p"])
        self.assertNotIn("Gag-Pro-Pol del (92%)", sv2["k1p"])
        self.assertIn("139 absent/del", sv2["k11"])
        self.assertIn("0% intact", sv2["k11"])

        # 10. Recheck Pass (2026-12-18): single HML-2 SVG, split-bar contrast, two-source labels,
        #     TSS flag exact parity (27,921), KCON crosswalk (104+1+12=117), keyboard rows, Back hash, index.html count
        self.assertEqual(subprocess.run(["node", "--check", os.path.join(DOCS, "js", "app.js")], capture_output=True).returncode, 0)
        self.assertEqual(subprocess.run(["node", "--check", os.path.join(DOCS, "js", "expr.js")], capture_output=True).returncode, 0)
        self.assertNotIn("Two sources differ here:", sv2["k1p"])
        self.assertIn("T1 Env 100%", sv2["k1p"])
        self.assertIn("3' LTR", sv2["k1p"])
        self.assertIn("backbone/LTRs:", sv2["k1p"])
        self.assertIn("tabindex=\"0\" role=\"button\"", expr_js)
        self.assertIn("bindRowClickKey(", expr_js)
        self.assertIn("panRegisterExprSheet", app_js)
        self.assertIn("currentSheetUid = '';", app_js)
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh:
            idx_html = fh.read()
        self.assertIn("136 unique outside GENCODE v50 lncRNA/pseudogene", idx_html)
        self.assertNotIn("1,963 deduped", idx_html)
        krec = self.manifest["audit_pass2_20261218"]["hml2_754_linkage"]
        self.assertEqual(krec["embedded_in_hml2_322"], 104)
        self.assertEqual(krec["embedded_kcon_ids_covered"], 105)
        self.assertEqual(krec["shared_alias_duplicate_count"], 1)
        self.assertEqual(krec["unlinked_count"], 12)
        self.assertEqual(krec["embedded_in_hml2_322"] + krec["shared_alias_duplicate_count"] + krec["unlinked_count"], 117)
        self.assertEqual(sum(1 for u in krec["unlinked"] if u["reason"] == "washu_candidate_proximity_association_le_10kb"), 7)
        self.assertEqual(sum(1 for u in krec["unlinked"] if u["reason"] == "washu_graph_sv_duplicate_of_existing_hml2_322_locus"), 0)
        expr_dir = os.path.join(DATA, "expr")
        tss_any = set()
        for fn in sorted(os.listdir(expr_dir)):
            if fn.startswith("exonized_tx_links_") and fn.endswith(".json.gz"):
                with gzip.open(os.path.join(expr_dir, fn), "rt", encoding="utf-8") as fh:
                    for r in json.load(fh):
                        if r[11]:
                            tss_any.add(int(r[0]))
        tss_flag = 0
        for fn in sorted(os.listdir(expr_dir)):
            if fn.startswith("features_") and fn.endswith(".json.gz"):
                with gzip.open(os.path.join(expr_dir, fn), "rt", encoding="utf-8") as fh:
                    for r in json.load(fh):
                        if int(r[15]) & 4:
                            tss_flag += 1
        self.assertEqual(len(tss_any), 27921)
        self.assertEqual(tss_flag, 27921)

    def test_enrichment_20261227_aliases_evo_sunburst_ont_tcga(self):
        # 1. Frequency-ranked HML-2 aliases + 4 fixed erroneous aliases + Xq21.33 dedup + 4p16.3a coord fix
        by_loc = {x.get("loc"): x for x in self.hml2 if x.get("loc")}
        self.assertIsNone(next((x for x in self.hml2 if x.get("id") == "DISCOV_HERV_K_chrX_94351603_94351604"), None))
        xq = by_loc["HML-2_Xq21.33"]
        self.assertEqual((xq["c"], xq["s"], xq["e"], xq["et"]), ("chrX", 94351603, 94351604, "empty_site"))
        self.assertIn("De9", xq.get("alias", ""))
        self.assertIn("KU054272", xq.get("alias", ""))
        self.assertNotIn("K119", xq.get("alias", ""))
        self.assertEqual((by_loc["HML-2_4p16.3a"]["s"], by_loc["HML-2_4p16.3a"]["e"]), (18253, 20027))
        # Fixed 4 wrong existing aliases
        self.assertIn("ERVK-1", by_loc["HML-2_1p31.1b"]["alias"])
        self.assertNotIn("ERVK-4", by_loc["HML-2_1p31.1b"]["alias"])
        self.assertNotIn("K(C14)", by_loc["HML-2_10p14"]["alias"])
        self.assertIn("K(C11c)", by_loc["HML-2_11q22.1"]["alias"])
        self.assertNotIn("K(C11a)", by_loc["HML-2_11q22.1"]["alias"])
        self.assertNotIn("K(C22)", by_loc["HML-2_22q11.23"]["alias"])
        # Frequency order check (HERV-K102 before ERVK-7; HERV-K108 before ERVK-6; K(HML.2-HOM) collapsed)
        self.assertTrue(by_loc["HML-2_1q22"]["alias"].startswith("HERV-K102, ERVK-7"))
        self.assertTrue(by_loc["HML-2_7p22.1"]["alias"].startswith("HERV-K108, ERVK-6"))
        self.assertNotIn("K(HML.2-HOM)", by_loc["HML-2_7p22.1"]["alias"])
        for x in self.hml2:
            als = x.get("aliases")
            if als:
                hits = [a[1] for a in als]
                self.assertEqual(hits, sorted(hits, reverse=True), f"Unsorted aliases on {x['id']}")

        # 2. Non-HML-2 HERV & Non-HERV TE aliases + uppercase Alu normalization
        te_by_id = {x["id"]: x for x in self.te_loci}
        self.assertIn("Syncytin-1", te_by_id["CURATED_ERVW-1"].get("alias", ""))
        self.assertIn("Syncytin-2", te_by_id["CURATED_ERVFRD-1"].get("alias", ""))
        self.assertIn("HEMO", te_by_id["CURATED_ERVMER34-1"].get("alias", ""))
        self.assertIn("L1.2", te_by_id["DISCOV_LINE_1_chr22_22361254_22361255"].get("alias", ""))
        meis = load_json("mei_alu_sva.json.gz")
        self.assertEqual(sum(1 for m in meis if m.get("cls") == "Alu" and str(m.get("sub", "")).isupper()), 0)
        self.assertTrue(any("ACE Alu" in (m.get("alias") or "") for m in meis))

        # 3. te_evolution_age.json.gz invariants: zero lazy undefined, clean human-specific HML-2s, verified HCG ILS, 1k-ONT coord guard
        evo = load_json("te_evolution_age.json.gz")
        loci = evo["loci"]
        by_id = evo["by_id"]
        self.assertGreater(len(loci), 25000)
        for k, v in loci.items():
            lbl = (v.get("phylo") or {}).get("lbl") or ""
            self.assertTrue(lbl and "undefined" not in lbl.lower(), f"Lazy undefined label on {k}: {lbl}")
        # Curated human-specific HML-2s must NOT be miscalled old or present in chimp/gorilla
        for loc in ("HML-2_1q22", "HML-2_10p12.1", "HML-2_8q11.23_new", "HML-2_12q14.1", "HML-2_7p22.1", "HML-2_Xq21.33"):
            rec = loci[by_id[loc]]
            self.assertIn("Human-specific", rec["phylo"]["lbl"], f"{loc}: {rec['phylo']}")
            if rec.get("sp"):
                self.assertEqual(rec["sp"][0], "A", f"{loc} chimp should be A, got {rec['sp']}")
        # Ancient >40 Ma T2T-rescued HML-2s
        self.assertEqual(loci[by_id["HML-2_17p13.1_hg38"]]["sp"][0], "P")
        # Verified HML-2 HCG ILS locus
        ils_rec = loci["chr2:228363634-228364613"]
        self.assertEqual((ils_rec.get("ils") or {}).get("code"), "ILS_VERIFIED_HCG")
        # Chimeric LTR pairing caught on HML-2_4q13.2 (THE1B)
        q4 = loci[by_id["HML-2_4q13.2"]]
        if q4.get("ltr"):
            self.assertEqual(q4["ltr"]["flag"], "LTR_CHIMERIC_OR_MISMATCHED_PAIR")
        # 1k-ONT coordinate guard: K113 (19p12b) MUST NOT inherit fixed chr19:21669094 ONT carrier freq!
        k113_evo = loci[by_id["HML-2_19p12b"]]
        self.assertIsNone(k113_evo.get("ont"), "19p12b K113 collided with fixed chr19:21669094 ONT locus")
        # 1k-ONT route guard: Xq21.33 is unrouted -> routed=False
        self.assertFalse(loci[by_id["HML-2_Xq21.33"]]["ont"]["routed"])
        self.assertTrue(loci[by_id["HML-2_1q22"]]["ont"]["routed"])
        # Archaic hominin QC invariants (Agent 712d6016):
        #  - Curated overlap recovers HML-2_22q11.21 & HML-2_3q24_hg38 as PRESENT (never false ABSENT_NO_JUNC)
        #  - Curated PARALOG_RISK (11p15.4, 4p16.3c, 21q21.1) never over-called PRESENT
        #  - Verified high-AF MHS candidates (POLYLTR_LTR5_Hs_chr15_63082393, chr8-74463099-INS-320, chr5-79130727-INS-2533) carry mhs_hi=True
        #  - PF-bugged DISCOV_HERV_ORF_Discovery_chr3_128694886_128694887 & low-ratio chr19-23828484-INS-1557 carry mhs_hi=False
        self.assertEqual(loci[by_id["HML-2_22q11.21"]]["arc"]["al"], "P")
        self.assertEqual(loci[by_id["HML-2_3q24_hg38"]]["arc"]["al"], "P")
        self.assertEqual(loci[by_id["HML-2_11p15.4"]]["arc"]["al"], "L")
        self.assertTrue(loci[by_id["POLYLTR_LTR5_Hs_chr15_63082393"]]["arc"]["mhs_hi"])
        self.assertTrue(loci[by_id["chr8-74463099-INS-320"]]["arc"]["mhs_hi"])
        self.assertTrue(loci[by_id["chr5-79130727-INS-2533"]]["arc"]["mhs_hi"])
        self.assertFalse(loci[by_id["DISCOV_HERV_ORF_Discovery_chr3_128694886_128694887"]]["arc"]["mhs_hi"])
        self.assertFalse(loci[by_id["chr19-23828484-INS-1557"]]["arc"]["mhs_hi"])
        # Subramanian cytoband-shifted HML-2 aliases mapped cleanly
        self.assertIn("K50e", by_loc["HML-2_12p11.21"].get("alias", ""))
        self.assertIn("K29", by_loc["HML-2_8q24.3c"].get("alias", ""))
        self.assertIn("K70", by_loc["HML-2_8q11.21"].get("alias", ""))

        # 4. te_sunburst_nets.json.gz invariants: strictly long-read HPRC sources (zero short-read 1kGP), zero 'NA' superpop keys
        sb = load_json("te_sunburst_nets.json.gz")
        self.assertGreater(len(sb["loci"]), 10000)
        for k, v in sb["loci"].items():
            self.assertIn(v.get("src"), ("hml2_kcon_msa", "hprc_r2_wave_vcf"), f"Non-long-read diversity source on {k}: {v.get('src')}")
        for k, v in list(sb["loci"].items())[:500]:
            for nd in (v.get("net") or {}).get("nodes", []):
                self.assertNotIn("NA", nd.get("sp") or {}, f"Unnormalized NA superpop on {k}")
        self.assertIn("8q11.23", sb["loci"])
        self.assertEqual(sb["loci"]["8q11.23"]["src"], "hml2_kcon_msa")

        # 5. TCGA full-name hoverovers cover all 33 TCGA studies in app.js & expr.js
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_txt = fh.read()
        with open(os.path.join(DOCS, "js", "expr.js"), encoding="utf-8") as fh:
            expr_txt = fh.read()
        self.assertIn("window.TCGA_FULL_NAME = TCGA_FULL_NAME;", app_txt)
        self.assertIn("window.annotateTcgaAcronymsHtml = annotateTcgaAcronymsHtml;", app_txt)
        self.assertIn("function renderEvolutionaryAgeSection(", app_txt)
        self.assertIn("function renderHaplotypeSunburstSection(", app_txt)
        self.assertIn("function lookupOnt1019ForRecord(", app_txt)
        self.assertNotIn("function renderOnt932Section(", app_txt)
        self.assertNotIn("function renderPanHerv1kOntSection(", app_txt)
        self.assertIn("function renderProvirusExprMechSection(", app_txt)
        self.assertIn("function openHapPick(", app_txt)
        self.assertIn("function tcgaAbbr(", expr_txt)
        tcga_codes = {"ACC","BLCA","BRCA","CESC","CHOL","COAD","DLBC","ESCA","GBM","HNSC","KICH","KIRC","KIRP","LAML","LGG","LIHC","LUAD","LUSC","MESO","OV","PAAD","PCPG","PRAD","READ","SARC","SKCM","STAD","TGCT","THCA","THYM","UCEC","UCS","UVM"}
        for code in tcga_codes:
            self.assertIn(f"  {code}: '", app_txt, f"Missing TCGA_FULL_NAME for {code}")
        self.assertNotIn("≥1", expr_txt)
        self.assertNotIn("&ge;1 TPM", expr_txt)

        # 6. Per-haplotype sample membership index across ALL TE classes (hap_members.json.gz + hap_members_mei.json.gz)
        hm = load_json("hap_members.json.gz")
        self.assertGreater(len(hm["haps"]), 800)
        self.assertIn("HML-2_1q22", hm["hml2"])
        q22_rows = hm["hml2"]["HML-2_1q22"]["r"]
        q22_sltr = [hm["haps"][i] for st, _, _, idxs in q22_rows if st == "S" for i in idxs]
        self.assertEqual(len(q22_sltr), 3)
        self.assertEqual(sum(len(idxs) for _, _, _, idxs in q22_rows), 584)
        # HML-2_Yq11.23b exact Table S5 state parity (S=88, A=20, M=6) + 100% physical HML-2 state parity
        hd = load_json("hap_diversity.json.gz")
        for loc_k, hd_ent in hd["hml2"].items():
            if isinstance(hd_ent, str) or hd_ent.get("scope") != "physical_locus":
                continue
            self.assertIn(loc_k, hm["hml2"], f"Missing physical HML-2 locus in hap_members: {loc_k}")
            hd_st = Counter()
            for rw in hd_ent.get("rows", []):
                hd_st[rw[1]] += rw[-1]
            hm_st = Counter()
            for st_c, _, _, idxs in hm["hml2"][loc_k]["r"]:
                hm_st[st_c] += len(idxs)
            self.assertEqual(hd_st, hm_st, f"State mismatch on {loc_k}: {dict(hd_st)} vs {dict(hm_st)}")
        yq_st = {st_c: len(idxs) for st_c, _, _, idxs in hm["hml2"]["HML-2_Yq11.23b"]["r"]}
        self.assertEqual(yq_st, {"S": 88, "A": 20, "M": 6})
        self.assertEqual(len(hm["poly"]), 2098)
        self.assertEqual(len(hm["tandem"]), 228)
        self.assertGreaterEqual(len(hm["pres"]), 8800)
        self.assertGreaterEqual(len(hm["orfs"]), 12500)
        self.assertGreaterEqual(len(hm["hp2"]), 1000)
        # HERVH_17p12 exact presence, hp2 SV alleles, and Pol ORF membership
        self.assertIn("HERVH_17p12", hm["pres"])
        h17_abs = [hm["haps"][i].split("|")[0] for i in hm["pres"]["HERVH_17p12"][1]]
        self.assertEqual(sorted(h17_abs), ["HG00597#2", "HG04160#1"])
        self.assertEqual(len(hm["hp2"]["HERVH_17p12"]["sl"]), 2)
        self.assertEqual(len(hm["hp2"]["HERVH_17p12"]["in"]), 185)
        self.assertEqual([len(a) for a in hm["hp2"]["HERVH_17p12"]["sv"]], [179, 5, 2])
        self.assertIn("HERVH_17p12|pol", hm["orfs"])
        # Lazy-loaded HGSVC3 MEI haplotype index (all 14,790 Alus/SVAs/L1s, incl. explicit #unphased slot-3 calls)
        mm = load_json("hap_members_mei.json.gz")
        self.assertEqual(len(mm["mei"]), 14790)
        self.assertEqual(len(mm["haps"]), 195)
        self.assertEqual(mm["_meta"]["n_unphased_third_slot_calls"], 1602)
        self.assertEqual(mm["_meta"]["n_unphased_third_slot_loci"], 1399)
        # Verify POP_FULL_NAME (all 26 1kGP/HPRC codes), rich splice SVG tooltip, and 3'-bias note
        self.assertIn("window.POP_FULL_NAME = POP_FULL_NAME;", app_txt)
        for pop_code in ("YRI", "LWK", "GWD", "MSL", "ESN", "ACB", "ASW", "MXL", "PUR", "CLM", "PEL", "CHB", "JPT", "CHS", "CDX", "KHV", "CEU", "TSI", "FIN", "GBR", "IBS", "GIH", "PJL", "BEB", "STU", "ITU"):
            self.assertIn(f"  {pop_code}: '", app_txt, f"Missing POP_FULL_NAME for {pop_code}")
        self.assertIn("buildSpliceHoverHtml", app_txt)
        self.assertIn("buildSpliceIsoformModel", app_txt)
        self.assertIn("renderSpliceIsoformComparisonSvg", app_txt)
        self.assertIn("splices: true", app_txt)
        self.assertIn("recount3 Splice Isoforms", app_txt)
        self.assertNotIn("QUAAK flank CN=1 (awaiting R3 QC BAM)", app_txt)
        self.assertIn("data-tip-html-key", app_txt)
        self.assertIn("Poly(A)-selected RNA-seq carries 3&prime; transcript bias", app_txt)
        self.assertIn("Identical LTRs (upper bound &le;", app_txt)

        # 7. All-TE expression, host-vs-self exonization & context-switching dataset (provirus_expr_mech.json.gz)
        pm = load_json("provirus_expr_mech.json.gz")
        self.assertGreaterEqual(len(pm["loci"]), 9900)
        self.assertGreaterEqual(pm["_meta"]["n_proviruses_bw6"], 2700)
        self.assertGreaterEqual(pm["_meta"]["n_burn2022"], 35)
        self.assertGreaterEqual(pm["_meta"]["n_lit_curated"], 25)
        self.assertGreaterEqual(pm["_meta"]["n_context_switching"], 1200)
        # Strict guardrail: ZERO self-annotated ERV/HERV/PCAT14/ESRG/RTL genes leak into host pc/nc!
        import re as _re
        self_re = _re.compile(r"^(ERV|HERV|PCAT14|ESRG|SCHLAP1|LINC-ROR|RTL\d|PEG10)", _re.I)
        for tid, rec in pm["loci"].items():
            for grp in ("pc", "nc"):
                for g in rec.get(grp) or []:
                    self.assertIsNone(self_re.match(g["g"]), f"Self-annotated TE gene {g['g']} leaked into {grp} on {tid}")
        # Self-annotated TE transcripts strictly isolated from host-gene exonization
        for tid in ("CURATED_ERVW-1", "CURATED_ERVFRD-1", "GEVE_HML-2_chr22_23543191", "GEVE_HML-2_chr7_4591854", "GEVE_HML-2_chr3_101696709", "POLYLTR_LTR7_chr3_54634483"):
            self.assertEqual(pm["loci"][tid]["ex"], "SELF_ONLY", f"{tid} should be SELF_ONLY, got {pm['loci'][tid]['ex']}")
        # Genuine host-gene exonizations preserved
        self.assertEqual(pm["loci"]["CURATED_ERV3-1"]["ex"], "HOST_PC")
        self.assertTrue(any(g["g"] == "ZNF117" for g in pm["loci"]["CURATED_ERV3-1"]["pc"]))
        self.assertEqual(pm["loci"]["POLYLTR_LTR5_Hs_chr1_54636120"]["ex"], "HOST_PC")
        self.assertTrue(any(g["g"] == "ACOT11" for g in pm["loci"]["POLYLTR_LTR5_Hs_chr1_54636120"]["pc"]))
        self.assertIsNone(pm["loci"]["POLYLTR_LTR5_Hs_chr1_54636120"].get("l5"), "Solo-LTR must never be tagged 2-LTR provirus")
        self.assertNotIn("2-LTR provirus", pm["loci"]["POLYLTR_LTR5_Hs_chr1_54636120"].get("ev", ""))
        # Landmark mechanisms & healthy-vs-cancer context switches
        self.assertEqual(pm["loci"]["GEVE_HML-2_chr1_155627590"]["cls"], "CHIMERIC_UPSTREAM")
        self.assertEqual(pm["loci"]["GEVE_HML-2_chr22_23543191"]["cls"], "CHIMERIC_UPSTREAM")
        self.assertEqual(pm["loci"]["GEVE_HML-2_chr7_4591854"]["cls"], "5LTR_DRIVEN")
        self.assertEqual(pm["loci"]["CURATED_ERVW-1"]["cls"], "5LTR_DRIVEN")
        self.assertEqual(pm["loci"]["CURATED_ERVW-1"]["sw"], "RT_TO_5LTR")
        self.assertEqual(pm["loci"]["HERVH_17q25.1c"]["sw"], "RT_TO_5LTR")
        self.assertEqual(pm["loci"]["HERV9_10p11.21"]["sw"], "SILENT_TO_5LTR")
        self.assertEqual(pm["loci"]["LINE1_L1PA2_chrX_155299575"]["sw"], "CANCER_SPLICE")
        self.assertEqual(pm["loci"]["CURATED_ERV3-1"]["cls"], "MIXED_LTR_HOST")
        self.assertIn("lit", pm["loci"]["CURATED_ERVW-1"])
        self.assertIn("lit", pm["loci"]["HML6_19q13.43b"])
        self.assertIn("burn", pm["loci"]["GEVE_HML-2_chr3_101696709"])
        self.assertGreaterEqual(pm["_meta"]["counts_by_exonization"]["NEVER_EXON"], 6000)

    def test_panherv_1k_ont_1019_integration(self):
        ph = load_json("panherv_1k_ont_1019.json.gz")
        meta = ph["_meta"]
        self.assertEqual(meta["n_samples"], 1019)
        self.assertEqual(meta["superpopulation_assigned"], 1006)
        self.assertEqual(meta["superpopulation_unassigned"], 13)
        self.assertEqual(len(ph["loci"]), 1180)
        self.assertEqual(len(ph["conversions"]), 212)
        self.assertEqual(meta["tier2_orthology_clock_audited"], 364)
        self.assertEqual(meta["beast2_chains_converged"], 8)
        self.assertEqual(meta["beast2_chains_total"], 8)
        self.assertGreaterEqual(meta["beast2_min_ess"], 200.0)
        # All concordant young human-specific proviruses across 1,019 genomes are ERV2_HML2
        young = [x for x in ph["loci"] if x.get("flag") == "HUMAN_SPECIFIC_CONCORDANT_YOUNG"]
        self.assertEqual(len(young), 3)
        self.assertTrue(all(x["sf"] == "ERV2_HML2" for x in young))
        # Direct ape-proven LTR gene-conversion resets preserved
        resets = [x for x in ph["loci"] if x.get("flag") == "ANCIENT_APE_ORTHOLOG_LTR_RESET"]
        self.assertEqual(len(resets), 9)
        # 183x monotonic conversion gradient across 13,215 GRCh38 paired-LTR proviruses
        rates = [g["conversion_rate_pct"] for g in ph["conversion_gradient"]]
        self.assertEqual(len(rates), 5)
        self.assertEqual(rates, sorted(rates, reverse=True))
        self.assertGreater(rates[0], 60.0)
        self.assertLess(rates[-1], 1.0)
        # Cohort block in manifest & summary
        self.assertEqual(self.manifest["cohorts"]["panherv_1k_ont_1019"]["donors"], 1019)
        self.assertEqual(self.manifest["cohorts"]["panherv_1k_ont_1019"]["haplotypes"], 2038)
        self.assertEqual(self.summary["counts"]["panherv_1k_ont_loci"], 1180)
        self.assertEqual(self.summary["counts"]["panherv_1k_ont_conversions"], 212)
        self.assertEqual(self.summary["counts"]["panherv_1k_ont_tier3_elements"], 6283)
        self.assertEqual(self.summary["counts"]["panherv_1k_ont_tier3_orfs"], 5315)
        self.assertEqual(self.summary["counts"]["panherv_1k_ont_tier3_unique_alleles"], 2724863)
        self.assertEqual(self.summary["counts"]["panherv_1k_ont_tier3_recurrent_alleles"], 795611)
        # Tier 3 Option B+ bundle verification
        t3 = load_json("panherv_1k_ont_tier3_1019.json.gz")
        self.assertEqual(len(t3["elements"]), 6283)
        self.assertEqual(len(t3["orfs"]), 5315)
        self.assertEqual(t3["summary"]["n_samples"], 1019)
        self.assertEqual(t3["summary"]["n_struct_poly_maf1pct"], 857)
        self.assertEqual(t3["summary"]["n_struct_poly_maf5pct"], 509)
        self.assertEqual(t3["summary"]["n_multistate_ge3_ge10haps"], 128)
        self.assertEqual(t3["summary"]["n_ref_provirus_t2x_zero_depth_support"], 2550)
        self.assertEqual(t3["summary"]["n_catalog_mode_mismatches_flagged"], 99)
        self.assertEqual(t3["summary"]["n_vntr_nested_sololtrs_flagged"], 87)
        self.assertEqual(t3["summary"]["n_clean_poly_orfs_maf5pct"], 705)
        self.assertEqual(t3["summary"]["n_restored_orfs_ge20haps"], 178)
        val91 = t3["hprc_91donor_validation"]
        self.assertEqual(val91["n_overlap_donors"], 91)
        self.assertGreater(val91["categories"]["HERV_PROVIRUS_STRUCTURAL"]["exact_dosage_pct"], 90.0)
        self.assertGreater(val91["categories"]["HERV_ORF_POLYMORPHIC_LOSS"]["exact_dosage_pct"], 84.0)
        self.assertGreater(val91["categories"]["HERV_ORF_RESTORED"]["carrier_precision_pct"], 90.0)
        # Live API check for /api/panherv_1k_ont (Tier 2 + Tier 3)
        sys.path.insert(0, os.path.join(ROOT, "api"))
        import server as api_server
        srv = ThreadingHTTPServer(("127.0.0.1", 0), api_server.DarkGenomeHandler)
        port = srv.server_address[1]
        th = threading.Thread(target=srv.serve_forever, daemon=True)
        th.start()
        try:
            with urlopen(f"http://127.0.0.1:{port}/api/panherv_1k_ont?flag=HUMAN_SPECIFIC_CONCORDANT_YOUNG") as resp:
                body = json.loads(resp.read().decode("utf-8"))
                self.assertEqual(body["cohort_n"], 1019)
                self.assertEqual(body["returned"], 3)
            with urlopen(f"http://127.0.0.1:{port}/api/panherv_1k_ont?kind=conversions&superfamily=ERV1_HERVH&limit=5") as resp:
                body = json.loads(resp.read().decode("utf-8"))
                self.assertEqual(body["returned"], 5)
            with urlopen(f"http://127.0.0.1:{port}/api/panherv_1k_ont?kind=tier3_elements&multistate=1&hml2=1&limit=10") as resp:
                body = json.loads(resp.read().decode("utf-8"))
                self.assertEqual(body["cohort_n"], 1019)
                self.assertEqual(body["haplotypes_n"], 2038)
                self.assertGreaterEqual(body["returned"], 5)
            with urlopen(f"http://127.0.0.1:{port}/api/panherv_1k_ont?kind=tier3_orfs&min_restored=20&limit=10") as resp:
                body = json.loads(resp.read().decode("utf-8"))
                self.assertEqual(body["returned"], 10)
            with urlopen(f"http://127.0.0.1:{port}/api/panherv_1k_ont?kind=summary") as resp:
                body = json.loads(resp.read().decode("utf-8"))
                self.assertEqual(body["_meta"]["n_samples"], 1019)
                self.assertEqual(body["tier3_summary"]["n_loci"], 6283)
                self.assertEqual(body["tier3_hprc_91donor_validation"]["n_overlap_donors"], 91)
        finally:
            srv.shutdown()
            srv.server_close()

        # Verify folded-in 1000G ONT renderers on real catalog records (zero jargon, zero neighbor bleed, zero undefined/NaN)
        app_js = os.path.join(DOCS, "js", "app.js")
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh:
            index_html = fh.read()
        for bad in ("Vienna", "Tier 1", "Tier 2", "Tier 3", "Option B+", "1,019 / 2,038", "probabilistic ORF"):
            self.assertNotIn(bad, index_html, f"Pipeline jargon '{bad}' still present in docs/index.html")
        k102 = next(x for x in self.hml2 if x.get("loc") == "HML-2_1q22")
        p7 = next(x for x in self.hml2 if x.get("loc") == "HML-2_7p22.1")
        q11 = next(x for x in self.hml2 if x.get("loc") == "HML-2_11q22.1")
        yq = next(x for x in self.hml2 if x.get("c") == "chrY" and (x.get("s") or 0) > 5000000)
        node_smoke = r"""
const fs = require('fs'), zlib = require('zlib'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
const s = src.indexOf('function buildPanHerv1kOntIndex(');
const e = src.indexOf('\nlet ph1kUiState =', s);
if (s < 0 || e < 0) throw new Error('Pan-HERV section not found');
const ph2 = JSON.parse(zlib.gunzipSync(fs.readFileSync(process.argv[2])).toString('utf8'));
const ph3 = JSON.parse(zlib.gunzipSync(fs.readFileSync(process.argv[3])).toString('utf8'));
const recs = JSON.parse(process.argv[4]);
const DB = {};
const ctx = {
  DB,
  esc: v => String(v ?? '').replace(/[&<>"]/g, m => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[m])),
  fmtAgeMa: v => v == null ? '—' : Number(v).toFixed(2) + ' Ma',
  trimText: (v, n) => String(v ?? '').slice(0, n || 50),
  humanizePfamDomains: v => String(v ?? ''),
  popAbbrHtml: p => String(p ?? ''),
  isChrXPar: () => false,
  fmtDeltaPct: (a, b) => `(${(a - b >= 0 ? '+' : '')}${(a - b).toFixed(1)}%)`,
  registerHapPick: () => null,
  renderProbRow: (title, sub, segs, extra) => `<div class="prob-item"><strong>${title}</strong> (${sub}) ${segs.map(g => `${g.lbl}:${g.pct.toFixed(1)}%${g.cnt ? '[' + g.cnt + ']' : ''}`).join('|')}${extra || ''}</div>`,
  fetchJsonMaybeGz: async () => null,
  window: {},
  Number, String, Boolean, Array, Object, Set, Map, Math, JSON, Promise,
};
vm.runInNewContext(src.slice(s, e) + `
DB.panHerv1kOnt=ph2; DB.panHerv1kOntIdx=buildPanHerv1kOntIndex(ph2);
DB.panHervT3=ph3; DB.panHervT3Idx=buildPanHervT3Index(ph3);
out = recs.map(r => {
  const lk = lookupOnt1019ForRecord(r);
  return {
    t3Ids: lk.t3Hits.map(h => h.id),
    orfCount: lk.t3Orfs.length,
    pres: renderOnt1019PresenceSub(r),
    sub: renderOnt1019Hml2SubtypeSub(r),
    prob: renderOnt1019ProbRowsHtml(r),
    cohort: renderOnt1019CohortCountsBlock(r),
    anc: appendOnt1019AncestryToSection('', r),
    orfs: renderOnt1019OrfsBlock(r),
    evo: renderOnt1019EvoRowsAndStrip(r, false),
  };
});`, Object.assign(ctx, { ph2, ph3, recs }));
console.log(JSON.stringify(ctx.out));
"""
        test_recs = [
            {"kind": "hml2", "subId": k102["id"], "name": k102["loc"], "chrom": k102["c"], "start": k102["s"], "end": k102["e"], "raw": k102, "cnv": k102.get("cnv")},
            {"kind": "hml2", "subId": p7["id"], "name": p7["loc"], "chrom": p7["c"], "start": p7["s"], "end": p7["e"], "raw": p7, "cnv": p7.get("cnv")},
            {"kind": "hml2", "subId": q11["id"], "name": q11["loc"], "chrom": q11["c"], "start": q11["s"], "end": q11["e"], "raw": q11, "cnv": q11.get("cnv")},
            {"kind": "hml2", "subId": yq["id"], "name": yq["loc"], "chrom": yq["c"], "start": yq["s"], "end": yq["e"], "raw": yq, "cnv": yq.get("cnv")},
        ]
        ev = subprocess.run(
            ["node", "-e", node_smoke, app_js, os.path.join(DATA, "panherv_1k_ont_1019.json.gz"), os.path.join(DATA, "panherv_1k_ont_tier3_1019.json.gz"), json.dumps(test_recs)],
            capture_output=True, text=True, check=True,
        )
        outs = json.loads(ev.stdout)
        # 1q22 must match ONLY HML-2 1q22 (PHERV_T3_00359), never neighboring HERV-W (PHERV_T3_00358)
        self.assertEqual(outs[0]["t3Ids"], ["PHERV_T3_00359"])
        for idx, o in enumerate(outs[:3]):
            joined = o["pres"] + o["sub"] + o["prob"] + o["cohort"] + o["anc"] + o["orfs"]
            self.assertIn("1000G ONT", joined, f"Missing 1000G ONT source label for rec {idx}")
            self.assertNotIn("undefined", joined, f"Rendered undefined in rec {idx}")
            self.assertNotIn("NaN", joined, f"Rendered NaN in rec {idx}")
            for bad in ("Vienna", "Tier 1", "Tier 2", "Tier 3", "Option B+", "1,019 / 2,038", "TANDEM_2x", "FULL_PROVIRUS"):
                self.assertNotIn(bad, joined, f"Unformatted jargon/code '{bad}' leaked in rec {idx}")
        self.assertIn("1000G ONT long-read single-frame ORF scan", outs[0]["orfs"])
        self.assertIn("Type 2", outs[1]["sub"])
        self.assertIn("Multi-state", outs[2]["prob"])
        # chrY must report male donors without doubling to 2x diploid haps
        if outs[3]["t3Ids"]:
            self.assertIn("male donors", outs[3]["prob"])

        # Verify overlap bitmasks in ont1019_donor_states.json.gz, accurate 2x split-read & internal Body bar labels, and live deduplication + concordance
        ods = load_json("ont1019_donor_states.json.gz")
        om = ods["_meta"]
        self.assertEqual(om["donors"], 1019)
        self.assertEqual(om["overlap_hprc377"], 91)
        self.assertEqual(om["overlap_hml2_292"], 58)
        self.assertEqual(om["overlap_hgsvc3"], 16)
        self.assertEqual(om["overlap_any_hprc_hgsvc3"], 107)
        self.assertEqual(om["unique_non_hprc377"], 928)
        self.assertEqual(om["unique_non_hml2_292"], 961)
        self.assertEqual(om["unique_non_any"], 912)
        with open(app_js, encoding="utf-8") as fh_a:
            app_full = fh_a.read()
        self.assertNotIn("2× depth call", app_full)
        self.assertNotIn("3&prime; body bars", app_full)
        self.assertNotIn("inspect HiFi vs ONT QC above", app_full)
        self.assertNotIn("2× split-read (unconfirmed)", app_full)
        self.assertNotIn("unconfirmed &plusmn;20 kb split-read", app_full)
        self.assertNotIn("ONT depth QC:", app_full)
        self.assertIn("Ref-matching (GRCh38 allele)", app_full)
        self.assertIn("internal Body bars", app_full)
        self.assertIn("function computeOnt1019HprcConcordance(", app_full)

        # Live Node VM verification of non-HPRC deduplication, ONT depth QC folding, remnant alignment, and mode-mismatch withholding
        q3 = next(x for x in self.hml2 if x.get("loc") == "HML-2_3q13.2")
        h17 = next(x for x in self.te_loci if x.get("id") == "HERVH_17p12")
        h1q = next(x for x in self.te_loci if x.get("id") == "HERVH_1q31.1b")
        q11rem = next(x for x in self.hml2 if x.get("loc") == "HML-2_11q12.1")
        mm_rec = next(x for x in self.te_loci if x.get("id") == "DISCOV_MaLR_chr5_95706209_95706598")
        conc_recs = [
            {"kind": "hml2", "subId": k102["id"], "name": k102["loc"], "chrom": k102["c"], "start": k102["s"], "end": k102["e"], "raw": k102, "cnv": k102.get("cnv")},
            {"kind": "hml2", "subId": q3["id"], "name": q3["loc"], "chrom": q3["c"], "start": q3["s"], "end": q3["e"], "raw": q3, "cnv": q3.get("cnv")},
            {"kind": "locus", "subId": h17["id"], "name": h17["id"], "chrom": h17["c"], "start": h17["s"], "end": h17["e"], "raw": h17},
            {"kind": "locus", "subId": h1q["id"], "name": h1q["id"], "chrom": h1q["c"], "start": h1q["s"], "end": h1q["e"], "raw": h1q},
            {"kind": "hml2", "subId": q11rem["id"], "name": q11rem["loc"], "chrom": q11rem["c"], "start": q11rem["s"], "end": q11rem["e"], "raw": q11rem, "cnv": q11rem.get("cnv")},
            {"kind": "locus", "subId": mm_rec["id"], "name": mm_rec["id"], "chrom": mm_rec["c"], "start": mm_rec["s"], "end": mm_rec["e"], "raw": mm_rec},
        ]
        node_conc = r"""
const fs = require('fs'), zlib = require('zlib'), vm = require('vm');
const src = fs.readFileSync(process.argv[1], 'utf8');
const s1 = src.indexOf('function initHapMembers(');
const e1 = src.indexOf('\nfunction formatHapPreview(', s1);
const s2 = src.indexOf('function buildPanHerv1kOntIndex(');
const e2 = src.indexOf('\nlet ph1kUiState =', s2);
const ph2 = JSON.parse(zlib.gunzipSync(fs.readFileSync(process.argv[2])).toString('utf8'));
const ph3 = JSON.parse(zlib.gunzipSync(fs.readFileSync(process.argv[3])).toString('utf8'));
const ods = JSON.parse(zlib.gunzipSync(fs.readFileSync(process.argv[4])).toString('utf8'));
const hm = JSON.parse(zlib.gunzipSync(fs.readFileSync(process.argv[5])).toString('utf8'));
const recs = JSON.parse(process.argv[6]);
const DB = {};
const ctx = {
  DB,
  esc: v => String(v ?? '').replace(/[&<>"]/g, m => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;'}[m])),
  fmtAgeMa: v => v == null ? '—' : Number(v).toFixed(2) + ' Ma',
  trimText: (v, n) => String(v ?? '').slice(0, n || 50),
  humanizePfamDomains: v => String(v ?? ''),
  popAbbrHtml: p => String(p ?? ''),
  isChrXPar: () => false,
  fmtDeltaPct: (a, b) => `(${(a - b >= 0 ? '+' : '')}${(a - b).toFixed(1)}%)`,
  registerHapPick: () => ({ key: 'hp1', preview: 'p' }),
  registerConcordancePick: (_t, _s, rows) => ({ key: 'hp_c', preview: 'c:' + rows.length }),
  renderProbRow: (title, sub, segs, extra) => `${title} | ${sub} | ${segs.map(g => `${g.lbl}:${g.pct.toFixed(1)}%`).join(',')} | ${extra || ''}`,
  fetchJsonMaybeGz: async () => null,
  window: {},
  Number, String, Boolean, Array, Object, Set, Map, Math, JSON, Promise,
};
vm.runInNewContext(src.slice(s1, e1) + '\n' + src.slice(s2, e2) + `
DB.hapMembers = initHapMembers(hm);
DB.ont1019Donors = initOnt1019Donors(ods);
DB.panHerv1kOnt = ph2; DB.panHerv1kOntIdx = buildPanHerv1kOntIndex(ph2);
DB.panHervT3 = ph3; DB.panHervT3Idx = buildPanHervT3Index(ph3);
out = recs.map(r => {
  const d = computeOnt1019InteractiveData(r, new Set(), '', { excludeHprc: true });
  return {
    name: r.name,
    isDeduped: d.isDeduped,
    allDonors: d.allDonors,
    nExcluded: d.nExcluded,
    conc: d.concordance ? { ov: d.concordance.nOverlap, ag: d.concordance.nAgree, t2x: d.concordance.nT2xOnPP, prov: d.concordance.nProvAgree } : null,
    structRow: d.structRowHtml,
    pres: renderOnt1019PresenceSub(r),
    anc: appendOnt1019AncestryToSection('', r),
  };
});`, Object.assign(ctx, { ph2, ph3, ods, hm, recs }));
console.log(JSON.stringify(ctx.out));
"""
        ev2 = subprocess.run(
            [
                "node", "-e", node_conc, app_js,
                os.path.join(DATA, "panherv_1k_ont_1019.json.gz"),
                os.path.join(DATA, "panherv_1k_ont_tier3_1019.json.gz"),
                os.path.join(DATA, "ont1019_donor_states.json.gz"),
                os.path.join(DATA, "hap_members.json.gz"),
                json.dumps(conc_recs),
            ],
            capture_output=True, text=True, check=True,
        )
        couts = json.loads(ev2.stdout)
        # 1q22: 58 shared HPRC donors excluded -> 951 non-HPRC ONT donors; non-tandem REF_PROVIRUS 2x split-read artifacts cleanly folded (57/58 agree, no unconfirmed UI noise)
        self.assertTrue(couts[0]["isDeduped"])
        self.assertEqual((couts[0]["allDonors"], couts[0]["nExcluded"]), (951, 58))
        self.assertEqual(couts[0]["conc"], {"ov": 58, "ag": 57, "t2x": 0, "prov": 57})
        self.assertIn("1000G ONT (non-HPRC)", couts[0]["structRow"])
        self.assertNotIn("unconfirmed", couts[0]["structRow"].lower())
        self.assertNotIn("2× split-read", couts[0]["structRow"])
        self.assertNotIn("ONT depth QC", couts[0]["structRow"])
        self.assertIn("HiFi vs ONT QC: 57/58 (98.3%)", couts[0]["structRow"])
        self.assertIn("1000G ONT (non-HPRC)", couts[0]["anc"])
        # 3q13.2: non-tandem REF_PROVIRUS split-read calls folded -> 58/58 (100%), no noisy QC banner
        self.assertEqual(couts[1]["conc"], {"ov": 58, "ag": 58, "t2x": 0, "prov": 58})
        self.assertNotIn("ONT depth QC", couts[1]["structRow"])
        self.assertNotIn("2× split-read", couts[1]["structRow"])
        # HERVH_17p12: 91 shared HPRC-377 donors excluded out of 1,013 called ONT donors -> 922 non-HPRC ONT donors; 91/91 exact match
        self.assertEqual((couts[2]["allDonors"], couts[2]["nExcluded"]), (922, 91))
        self.assertEqual(couts[2]["conc"], {"ov": 91, "ag": 91, "t2x": 0, "prov": 91})
        # HERVH_1q31.1b: split-read calls folded -> 90/90 (100%), no noisy QC banner
        self.assertEqual(couts[3]["conc"], {"ov": 90, "ag": 90, "t2x": 0, "prov": 90})
        self.assertNotIn("ONT depth QC", couts[3]["structRow"])
        # HML-2_11q12.1 (GRCh38 LTR remnant): displays Ref-matching (GRCh38 allele) & high like-with-like concordance
        self.assertIn("Ref-matching (GRCh38 allele)", couts[4]["structRow"])
        self.assertGreaterEqual(couts[4]["conc"]["ag"] / max(1, couts[4]["conc"]["ov"]), 0.95)
        # Mode-mismatched locus (DISCOV_MaLR_chr5_95706209_95706598): cleanly withheld pending re-call
        self.assertIn("withheld", couts[5]["structRow"])
        self.assertIn("withheld", couts[5]["pres"])
        self.assertEqual(couts[5]["anc"], "")
        self.assertIsNone(couts[5]["conc"])

    def test_audit_20261228_hap_membership_tandem_and_tpm(self):
        """Regressions for Dec. 28, 2026 audit: haplotype pickers, tandem HG002 IDs, TPM decoder & feature binding."""
        import struct
        hm = load_json("hap_members.json.gz")
        # 1. Exact sex-gated 754-hap universes (no stale all752 fallback)
        self.assertNotIn("all752", hm)
        self.assertEqual(len(hm["all754"]), 754)
        self.assertEqual(len(hm["chrX_561"]), 561)
        self.assertEqual(len(hm["chrY_190"]), 190)
        haps = hm["haps"]
        hg1 = next(i for i, t in enumerate(haps) if t.startswith("hg002v1#1|"))
        hg2 = next(i for i, t in enumerate(haps) if t.startswith("hg002v1#2|"))
        self.assertEqual(haps[hg1], "hg002v1#1|EUR|AJI|M")
        self.assertEqual(haps[hg2], "hg002v1#2|EUR|AJI|M")
        self.assertIn(hg2, hm["chrX_561"])
        self.assertNotIn(hg1, hm["chrX_561"])
        self.assertIn(hg1, hm["chrY_190"])
        self.assertNotIn(hg2, hm["chrY_190"])

        # 2. All 228/228 tandem HERV arrays match copy_num_dist bin-for-bin (incl. 398 restored hg002v1.1 calls)
        td_doc = load_json("tandem_754hap_locus_summary.json.gz")
        td_loci = td_doc["loci"] if isinstance(td_doc, dict) else td_doc
        self.assertEqual(len(td_loci), 228)
        self.assertEqual(hm["_meta"]["n_tandem_hg002_restored"], 398)
        n_hg1_td = n_hg2_td = 0
        for t in td_loci:
            loc = t["locus_id"]
            want = {}
            for tok in str(t.get("copy_num_dist") or "").split(","):
                if ":" in tok:
                    k, v = tok.split(":", 1)
                    want[k.lstrip("n")] = int(v)
            bins = hm["tandem"].get(loc, {})
            got = {k: len(v) for k, v in bins.items()}
            self.assertEqual(want, got, f"Tandem bin mismatch on {loc}: want={want} vs got={got}")
            flat = [hi for arr in bins.values() for hi in arr]
            self.assertEqual(len(flat), len(set(flat)), f"Duplicate hap across bins on {loc}")
            if hg1 in flat:
                n_hg1_td += 1
            if hg2 in flat:
                n_hg2_td += 1
        self.assertEqual((n_hg2_td, n_hg1_td), (203, 195))

        # 3. Full-catalog static picker audit across all 90,934 records (0 mismatched pickers, 0 duplicates, 0 exceptions)
        node_picks = r"""
const fs = require('fs'), vm = require('vm'), zlib = require('zlib'), path = require('path');
const DOCS = process.argv[1];
function load(rel) {
  const b = fs.readFileSync(path.join(DOCS, rel));
  return JSON.parse(rel.endsWith('.gz') ? zlib.gunzipSync(b).toString('utf8') : b.toString('utf8'));
}
const stubEl = () => ({ style: {}, classList: { add() {}, remove() {}, toggle() {}, contains: () => false }, setAttribute() {}, getAttribute: () => '', appendChild() {}, remove() {}, addEventListener() {}, querySelector: () => null, querySelectorAll: () => [], innerHTML: '', textContent: '', value: '' });
const ctx = vm.createContext({
  console, setTimeout, clearTimeout, URL, URLSearchParams, load,
  addEventListener() {}, removeEventListener() {},
  location: { hash: '', search: '', pathname: '/', origin: 'https://dmworstell.github.io', href: 'https://dmworstell.github.io/DarkGenomeDB/' },
  history: { replaceState() {}, pushState() {} },
  navigator: {},
  document: { getElementById: () => stubEl(), querySelector: () => null, querySelectorAll: () => [], addEventListener: () => {}, createElement: () => stubEl(), body: stubEl() },
  localStorage: { getItem: () => null, setItem() {} },
  fetch: () => Promise.reject(new Error('no fetch')),
});
ctx.window = ctx; ctx.globalThis = ctx;
vm.runInContext(fs.readFileSync(path.join(DOCS, 'js/app.js'), 'utf8'), ctx);
(async () => {
  await vm.runInContext(`(async () => {
    DB.cytobands = load('data/cytobands_hg38.json');
    DB.hapDiv = load('data/hap_diversity.json.gz');
    DB.hapMembers = initHapMembers(load('data/hap_members.json.gz'));
    DB.hapMembersMei = initHapMembers(load('data/hap_members_mei.json.gz'));
    DB.ont1019 = load('data/panherv_1k_ont_1019.json.gz');
    DB.ont1019T3 = load('data/panherv_1k_ont_tier3_1019.json.gz');
    DB.ont1019Donors = initOnt1019Donors(load('data/ont1019_donor_states.json.gz'));
    DB.exprMech = load('data/provirus_expr_mech.json.gz');
    DB.evoAge = load('data/te_evolution_age.json.gz');
    DB.teCons = load('data/te_cons_profiles.json.gz');
    DB.hml2DepthCnv = load('data/hml2_depth_cnv.json');
    DB.segdupDepthCnv = load('data/segdup_depth_cnv.json.gz');
    DB.hml2Rebuild754 = load('data/hml2_rebuild_754hap.json.gz');
    DB.nonrefHerv = load('data/nonref_herv_473.json.gz');
    DB.donors = load('data/donors_377.json');
    await buildUnifiedIndex(
      load('data/ncorfs.json.gz'), load('data/noncoding_1992.json.gz'), load('data/te_loci.json.gz'),
      load('data/te_orfs_16013.json.gz'), load('data/poly_traits.json.gz'), load('data/sololtr_217.json'),
      load('data/epigenome_76.json'), load('data/gwas_qtl_441.json'), load('data/hml2_322.json'),
      load('data/line1_catalog.json.gz'), load('data/mei_alu_sva.json.gz'), load('data/mirnas_1918.json.gz'),
      load('data/lncrna_te_exons.json.gz'), load('data/pseudogenes_te.json.gz'),
      load('data/tandem_754hap_locus_summary.json.gz'), null
    );
    let totalPickers = 0, badPickers = 0, dupIssues = 0, exceptions = 0;
    for (const r of DB.unified) {
      if (!['mei', 'locus', 'teorf', 'hml2', 'tandem_herv'].includes(r.kind)) continue;
      HAP_PICK_REG.clear(); HAP_PICK_SEQ = 0;
      const x = r.raw;
      try {
        const os = (r.kind === 'hml2' || r.kind === 'locus') ? (DB.orfsByLocus[x.id] || []) : [];
        const l1 = (r.kind === 'locus' && (r.cat === 'line1' || x.cls === 'NonLTR_Retrotransposon_LINE1')) ? (r.l1 || DB.l1ByLocus[x.id]) : null;
        const fullHtml = renderWhatVariesHere(r, os, l1) + (r.kind === 'tandem_herv' ? renderTandem754Section(x) : '');
        for (const [key, p] of HAP_PICK_REG) {
          if (!fullHtml.includes("openHapPick('" + key + "'")) continue;
          if (p.cohort === 'ont1019' || p.cohort === 'concordance') continue;
          const m = String(p.subtitle || '').match(/^(\\d[\\d,]*)\\/(\\d[\\d,]*)/);
          if (!m) continue;
          totalPickers++;
          if (new Set(p.idxs).size !== p.idxs.length) dupIssues++;
          if (Number(m[1].replace(/,/g, '')) !== p.idxs.length) badPickers++;
        }
      } catch (e) { exceptions++; }
    }
    const headline = {};
    const headlineHtml = {};
    for (const uid of [
      'loc:GEVE_L1PA3_chr2_193705635',
      'loc:DISCOV_LINE_1_chr5_148202757_148202757',
      'loc:DISCOV_RT_Coding_Retroelement_chr7_154060676_154060676',
      'teorf:GEVE_L1PA3_chr2_193705635:orf1p:chr2:193705635-193708383:-',
    ]) {
      const r = DB.byUid[uid];
      HAP_PICK_REG.clear(); HAP_PICK_SEQ = 0;
      const x = r.raw;
      const os = (r.kind === 'hml2' || r.kind === 'locus') ? (DB.orfsByLocus[x.id] || []) : [];
      const l1 = (r.kind === 'locus' && (r.cat === 'line1' || x.cls === 'NonLTR_Retrotransposon_LINE1')) ? (r.l1 || DB.l1ByLocus[x.id]) : null;
      const html = renderWhatVariesHere(r, os, l1);
      const staticHtml = (LOCUS_STRAT_STATE && LOCUS_STRAT_STATE.data && LOCUS_STRAT_STATE.data.staticRowsHtml) ? LOCUS_STRAT_STATE.data.staticRowsHtml : html;
      headlineHtml[uid] = staticHtml;
      headline[uid] = [...HAP_PICK_REG.entries()]
        .filter(([k]) => staticHtml.includes("openHapPick('" + k + "'"))
        .map(([, p]) => ({ title: p.title, sub: p.subtitle, n: p.idxs.length }));
    }
    console.log(JSON.stringify({ totalPickers, badPickers, dupIssues, exceptions, headline, headlineHtml }));
  })()`, ctx);
})();
"""
        ev_p = subprocess.run(["node", "-e", node_picks, DOCS], capture_output=True, text=True, check=True)
        pk_res = json.loads(ev_p.stdout)
        self.assertGreater(pk_res["totalPickers"], 65000)
        self.assertEqual(pk_res["badPickers"], 0, pk_res)
        self.assertEqual(pk_res["dupIssues"], 0, pk_res)
        self.assertEqual(pk_res["exceptions"], 0, pk_res)
        # Headline cases (ALL THREE restored & source-validated from Pax v2 754-hap extraction!):
        # 1) L1PA3 2q32.3: 754/754 presence + 753/754 full-length ORF1p + 1/754 partial (NA20762#1) + 745/754 & 9/754 ORF2p (pol)
        h_l1 = pk_res["headline"]["loc:GEVE_L1PA3_chr2_193705635"]
        self.assertEqual([p["n"] for p in h_l1], [754, 753, 1, 745, 9])
        html_l1 = pk_res["headlineHtml"]["loc:GEVE_L1PA3_chr2_193705635"]
        self.assertNotIn("Haplotype list unavailable for 753/754 vs. 1/754 length split", html_l1)
        # 2) 5q32 non-ref L1: restored 1/754 presence (NA18612#1) + 753 absent + 1/754 pol (847 aa) + 753 disrupted
        h_5q = pk_res["headline"]["loc:DISCOV_LINE_1_chr5_148202757_148202757"]
        self.assertEqual([p["n"] for p in h_5q], [1, 753, 1, 753])
        html_5q = pk_res["headlineHtml"]["loc:DISCOV_LINE_1_chr5_148202757_148202757"]
        self.assertNotIn("HPRC haplotype list withheld", html_5q)
        # 3) 7q36.2 non-ref RT: restored 16/750 presence + 734 absent + 16/750 pol (182 aa) + 734 disrupted
        h_7q = pk_res["headline"]["loc:DISCOV_RT_Coding_Retroelement_chr7_154060676_154060676"]
        self.assertEqual([p["n"] for p in h_7q], [16, 734, 16, 734])
        html_7q = pk_res["headlineHtml"]["loc:DISCOV_RT_Coding_Retroelement_chr7_154060676_154060676"]
        self.assertNotIn("HPRC haplotype list withheld", html_7q)
        # 4) teorf 2q32.3 ORF1p row: verified 753/754 full + 1/754 partial (or 754 intact)
        h_orf = pk_res["headline"]["teorf:GEVE_L1PA3_chr2_193705635:orf1p:chr2:193705635-193708383:-"]
        self.assertGreaterEqual(len(h_orf), 1)
        self.assertIn(h_orf[0]["n"], (753, 754))
        # 5) Explicit withheld-list accounting present in hap_members.json.gz, summary.json, and manifest.json
        for doc_name, cov in (
            ("hap_members._meta", hm["_meta"]["withheld_summary"]),
            ("summary.json", self.summary["hap_membership_coverage"]),
            ("manifest.json", self.manifest["hap_membership_coverage"]),
        ):
            self.assertEqual(cov["categories"]["tandem_herv_754hap"]["verified"], 228, doc_name)
            self.assertEqual(cov["categories"]["tandem_herv_754hap"]["withheld"], 0, doc_name)
            self.assertLessEqual(cov["categories"]["te_and_hml2_presence_754hap"]["withheld"], 20, doc_name)
            self.assertLessEqual(cov["categories"]["te_orf_mixed_full_vs_partial_splits"]["withheld_split_only"], 25, doc_name)
            ac = cov["audited_cases"]
            self.assertEqual(ac["GEVE_L1PA3_chr2_193705635:orf1p_split"]["status"], "RESTORED_AND_VERIFIED", doc_name)
            self.assertEqual(ac["DISCOV_LINE_1_chr5_148202757_148202757"]["status"], "RESTORED_AND_VERIFIED", doc_name)
            self.assertEqual(ac["DISCOV_RT_Coding_Retroelement_chr7_154060676_154060676"]["status"], "RESTORED_AND_VERIFIED", doc_name)

        # 6) HGSVC3 MEI BED6 & BED9 coordinate convention:
        #    - All 2,178 REF_POLY sites emit exact deleted element spans [POS, POS+SVLEN) (leading VCF anchor stripped)
        #    - All 12,612 NONREF sites emit explicit 2-bp breakpoint-flanking windows [POS-1, POS+1)
        meis_all = load_json("mei_alu_sva.json.gz")
        ref_meis = [m for m in meis_all if m.get("src") == "REF_POLY"]
        nr_meis = [m for m in meis_all if m.get("src") == "NONREF"]
        self.assertEqual(len(ref_meis), 2178)
        self.assertEqual(len(nr_meis), 12612)
        for m in ref_meis:
            self.assertEqual(m["e"] - m["s"] + 1, m["len"], f"REF_POLY 1-based span mismatch on {m['id']}")
        for m in nr_meis:
            self.assertEqual(m["e"] - m["s"], 1, f"NONREF 2-bp flanking span mismatch on {m['id']}")
        # Verify actual JS exportUnifiedBed6 and exportUnifiedBed9 on representative REF_POLY & NONREF rows
        node_bed = r"""
const fs = require('fs'), vm = require('vm'), zlib = require('zlib'), path = require('path');
const DOCS = process.argv[1];
const meis = JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(DOCS, 'data/mei_alu_sva.json.gz'))).toString('utf8'));
const src = fs.readFileSync(path.join(DOCS, 'js/app.js'), 'utf8');
const s0 = src.indexOf('function getUnifiedBedInterval(');
const e0 = src.indexOf('\nfunction exportUnmatched(', s0);
const files = {};
const ctx = {
  isChm13OnlyRec: () => false,
  dl: (fn, txt) => { files[fn] = txt; },
  Math, Number, String, Array, Object,
};
vm.runInNewContext(src.slice(s0, e0), ctx);
const sampleIds = [
  'chr12-129099799-DEL-221',
  'chr1-591438-DEL-313',
  'chr1-1530532-DEL-319',
  'chr1-683234-INS-2747',
  'MEI_5131-chr17-5055892',
];
const recs = sampleIds.map(id => {
  const m = meis.find(x => x.id === id);
  return {
    kind: 'mei', subId: m.id, name: `${m.sub} · ${m.c}`,
    chrom: m.c, start: m.s, end: m.e, strand: m.st || '',
    varTier: m.src === 'NONREF' ? 'nonref' : 'variable',
    varLabel: m.src === 'NONREF' ? 'Non-ref' : 'Variable',
    globalFreq: m.af, hasCcre: false, hasCnv: false, cat: m.cls.toLowerCase(), raw: m,
  };
});
// Verify all 14,790 MEIs via getUnifiedBedInterval too
let badRef = 0, badNr = 0;
for (const m of meis) {
  const iv = ctx.getUnifiedBedInterval({ kind: 'mei', start: m.s, end: m.e, raw: m });
  if (m.src === 'REF_POLY') { if (iv.e0 - iv.s0 !== m.len) badRef++; }
  else { if (iv.e0 - iv.s0 !== 2) badNr++; }
}
ctx.exportUnifiedBed6(recs, 'test_mei');
ctx.exportUnifiedBed9(recs, 'test_mei');
console.log(JSON.stringify({ badRef, badNr, bed6: files['test_mei_hg38.bed'].trim().split('\n'), bed9: files['test_mei_IGV_UCSC_hg38.bed'].trim().split('\n') }));
"""
        ev_b = subprocess.run(["node", "-e", node_bed, DOCS], capture_output=True, text=True, check=True)
        bres = json.loads(ev_b.stdout)
        self.assertEqual((bres["badRef"], bres["badNr"]), (0, 0), bres)
        # Check chr12-129099799-DEL-221 exact 221-bp BED6 and BED9 coordinates: chr12 129099798 129100019
        b6_0 = bres["bed6"][0].split("\t")
        b9_0 = bres["bed9"][1].split("\t")
        self.assertEqual((b6_0[0], int(b6_0[1]), int(b6_0[2]), int(b6_0[2]) - int(b6_0[1]), b6_0[5]), ("chr12", 129099798, 129100019, 221, "-"))
        self.assertEqual((b9_0[0], int(b9_0[1]), int(b9_0[2]), int(b9_0[6]), int(b9_0[7]), int(b9_0[2]) - int(b9_0[1])), ("chr12", 129099798, 129100019, 129099798, 129100019, 221))
        # Check chr1-591438-DEL-313 (313 bp) and chr1-1530532-DEL-319 (319 bp)
        self.assertEqual((bres["bed6"][1].split("\t")[1], bres["bed6"][1].split("\t")[2]), ("591437", "591750"))
        self.assertEqual((bres["bed6"][2].split("\t")[1], bres["bed6"][2].split("\t")[2]), ("1530531", "1530850"))
        # Check chr1-683234-INS-2747 (2-bp breakpoint window 683232..683234) and MEI_5131-chr17-5055892 (5055891..5055893)
        b6_nr1 = bres["bed6"][3].split("\t")
        b9_nr1 = bres["bed9"][4].split("\t")
        self.assertEqual((b6_nr1[0], int(b6_nr1[1]), int(b6_nr1[2]), int(b6_nr1[2]) - int(b6_nr1[1])), ("chr1", 683232, 683234, 2))
        self.assertEqual((b9_nr1[0], int(b9_nr1[1]), int(b9_nr1[2]), int(b9_nr1[6]), int(b9_nr1[7])), ("chr1", 683232, 683234, 683232, 683234))
        b6_nr2 = bres["bed6"][4].split("\t")
        self.assertEqual((b6_nr2[0], int(b6_nr2[1]), int(b6_nr2[2]), int(b6_nr2[2]) - int(b6_nr2[1])), ("chr17", 5055891, 5055893, 2))
        # BED9 header and HTML controls scope 2-bp breakpoint windows specifically to HGSVC3 nonreference MEIs
        self.assertIn("2-bp breakpoint windows for HGSVC3 nonreference MEIs", bres["bed9"][0])
        self.assertIn("source breakpoint intervals for other non-ref insertions", bres["bed9"][0])
        # Check non-HGSVC3 point non-ref locus (5q32 L1: start==end==148202757 -> 1-bp BED [148202756, 148202757))
        l5 = next(x for x in self.te_loci if x["id"] == "DISCOV_LINE_1_chr5_148202757_148202757")
        self.assertEqual((l5["s"] - 1, max(l5["s"], l5["e"])), (148202756, 148202757))
        # Check manifest.json, summary.json, and index.html BED convention documentation
        for doc_name, bc in (("summary.json", self.summary["bed_coordinate_convention"]), ("manifest.json", self.manifest["bed_coordinate_convention"])):
            self.assertIn("chr12-129099799-DEL-221", bc["hgsvc3_ref_poly_2178"], doc_name)
            self.assertIn("221 bp", bc["hgsvc3_ref_poly_2178"], doc_name)
            self.assertIn("2-bp", bc["hgsvc3_nonref_12612"], doc_name)
            self.assertIn("DISCOV_LINE_1_chr5_148202757_148202757", bc["other_nonref_insertions"], doc_name)
        with open(os.path.join(DOCS, "index.html"), encoding="utf-8") as fh_i:
            idx_html = fh_i.read()
        self.assertIn("2-bp breakpoint windows", idx_html)
        self.assertIn("HGSVC3 nonreference MEIs", idx_html)
        self.assertNotIn("2-bp breakpoint windows [POS-1, POS+1) for non-reference insertions", idx_html)
        self.assertNotIn("2-bp breakpoint windows [POS&minus;1, POS+1) for non-ref insertions", idx_html)
        self.assertIn("VCF anchor stripped", idx_html)

        # 4. Expression mechanism compact TPM decoding & source-feature identity binding
        sys.path.insert(0, os.path.join(ROOT, "scripts"))
        import scan_gencode_v50_and_tpm_local as sc_tpm
        # Decoder parity across all 3 piecewise linear segments
        for u, expected in ((0, 0.0), (9, 0.09), (102, 1.02), (1013, 10.13), (10000, 100.0), (10010, 101.0), (55000, 4600.0), (55100, 4700.0)):
            self.assertAlmostEqual(sc_tpm.decode_u16_tpm(u), expected, places=4)
        # Verify nested high-TPM repeat CANNOT replace parent HERV feature in bind_candidate_rank
        fake_herv = {"id": "TEST_HML2", "kind": "hml2", "c": "chr6", "s": 77716852, "e": 77726460, "st": "-", "cls": "HERV_Retroviridae", "fam": "HERV-K", "sub": "HML-2", "et": "provirus"}
        parent_cand = {"src": "hml2_1259", "fid": 265422, "fname": "HERVK-int__6q14.1__chr6_77716945_77726366_m", "fc": "chr6", "fs": 77716945, "fe": 77726366, "fst": "-", "top_cls": "LTR", "ffam": "LTR/ERVK", "fsub": "HML-2", "tum": 1.49}
        nested_sva = {"src": "features_sva_ple.json.gz", "fid": 1015907, "fname": "SVA_F__chr6_77717905_77717993__TE_3443854", "fc": "chr6", "fs": 77717905, "fe": 77717993, "fst": "+", "top_cls": "Retroposon", "ffam": "Retroposon/SVA", "fsub": "SVA_F", "tum": 9999.0}
        nested_ltr = {"src": "features_ltr_1.json.gz", "fid": 999999, "fname": "LTR13__nested", "fc": "chr6", "fs": 77718000, "fe": 77719000, "fst": "-", "top_cls": "LTR", "ffam": "LTR/ERVK", "fsub": "LTR13", "tum": 9999.0}
        self.assertIsNotNone(sc_tpm.bind_candidate_rank(fake_herv, parent_cand))
        self.assertIsNone(sc_tpm.bind_candidate_rank(fake_herv, nested_sva))
        self.assertIsNone(sc_tpm.bind_candidate_rank(fake_herv, nested_ltr))

        # Check published provirus_expr_mech.json.gz against atlas & cohort binary!
        pm = load_json("provirus_expr_mech.json.gz")
        self.assertEqual(pm["_meta"]["tpm_decoder"], "piecewise_linear_u16_v1")
        self.assertEqual(pm["_meta"]["tpm_binding"], "class_family_interval_identity_bound")
        # HERV9N 19q13.11: ESCA 1.02 TPM (code 102 in g/061.bin.gz at fid 172511), somatic 1.65 TPM
        h9 = pm["loci"]["HERV9N_19q13.11"]["tpm"]
        self.assertEqual(h9["fid"], 172511)
        self.assertEqual(h9["tc"], "ESCA")
        self.assertAlmostEqual(h9["tum"], 1.02, places=2)
        self.assertAlmostEqual(h9["som"], 1.65, places=2)
        self.assertEqual(h9["unit"], "TPM")
        g61_path = os.path.join(DATA, "expr", "g", "061.bin.gz")
        with gzip.open(g61_path, "rb") as gfh:
            buf61 = gfh.read()
        self.assertEqual(struct.unpack_from("<H", buf61, 172511 * 2)[0], 102)
        # ERV3-1: ACC 10.13 TPM (code 1013), somatic 30.07 TPM
        e3 = pm["loci"]["CURATED_ERV3-1"]["tpm"]
        self.assertEqual(e3["fid"], 278414)
        self.assertEqual(e3["tc"], "ACC")
        self.assertAlmostEqual(e3["tum"], 10.13, places=2)
        self.assertAlmostEqual(e3["som"], 30.07, places=2)
        # HML-2 6q14.1: stays 1.49 TPM (TGCT); nested SVA_F (25.86 TPM) separated in ov_rep
        k6_rec = pm["loci"]["GEVE_HML-2_chr6_77717861"]
        self.assertEqual(k6_rec["tpm"]["fid"], 265422)
        self.assertAlmostEqual(k6_rec["tpm"]["tum"], 1.49, places=2)
        self.assertEqual(k6_rec["tpm"]["tc"], "TGCT")
        self.assertTrue(any("SVA_F" in o["fname"] and abs(o["tum"] - 25.86) < 0.01 for o in k6_rec.get("ov_rep") or []))
        # HML-2 19q13.42: stays on HERVK-int (fid 175459, 0.90 somatic), NOT replaced by nested SVA_F / LTR13
        k19_rec = pm["loci"]["GEVE_HML-2_chr19_53359343"]
        self.assertEqual(k19_rec["tpm"]["fid"], 175459)
        self.assertAlmostEqual(k19_rec["tpm"]["som"], 0.90, places=2)
        self.assertTrue(any("SVA_F" in o["fname"] for o in k19_rec.get("ov_rep") or []))
        # CURATED_RTL1: bound to domesticated gene ENSG00000254656.3 (NOT nested L1ME3G)
        rtl_rec = pm["loci"]["CURATED_RTL1"]
        self.assertEqual(rtl_rec["tpm"]["fid"], 20859)
        self.assertNotIn("L1ME3G", rtl_rec["tpm"]["fname"])
        self.assertTrue(any("L1ME3G" in o["fname"] for o in rtl_rec.get("ov_rep") or []))

    def test_ont1019_orf_and_route_integration(self):
        """Regression guard for full 1000G ONT ORF, ancestry, trait, and HML-2 377-donor route integration."""
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_js = fh.read()
        # 1. What varies here combined HML-2 & polymorphic branches must wire up ontLive.orfRowsByKey
        self.assertIn("usedOntOrfKeys.add(gKey);", app_js)
        self.assertIn("usedOntPolyOrfKeys.add(fk);", app_js)
        self.assertNotIn("hprcOrfKeysPoly.size === 0", app_js)
        # 2. Canonical translation & frameshift routes integrates 377-donor & 1000G ONT KCON columns + fallback scope note
        self.assertIn("HPRC 377-donor (n=${n7})", app_js)
        self.assertIn("1000G ONT (n=${nO.toLocaleString()})", app_js)
        self.assertIn("ran the same KCON-MSA frameshift and spliced-exon caller on Tier 3 polished haplotypes", app_js)
        # 3. Fusion Pol-Env naming, Polymorphic event ONT pairing, and ORF ancestry pairing exist
        self.assertIn("function isOnt1019PolEnvFusion(o)", app_js)
        self.assertIn("return 'Pol-Env fusion';", app_js)
        self.assertIn("renderOnt1019TraitSub(r, tr)", app_js)
        self.assertIn("appendOnt1019AncestryToSection(hprcPopHtml, r, tr)", app_js)

        # 4. Live JS evaluation check on 1q22 and 5p13.3 data objects
        node_chk = r"""
const fs = require('fs');
const path = require('path');
const zlib = require('zlib');
const vm = require('vm');
const docsDir = process.argv[1];
const appSrc = fs.readFileSync(path.join(docsDir, 'js', 'app.js'), 'utf8');
const ctx = { console, Math, Number, String, Array, Object, Set, Map, JSON, RegExp, Date, encodeURIComponent, decodeURIComponent };
ctx.window = ctx;
ctx.document = { getElementById: () => null, querySelector: () => null, querySelectorAll: () => [], addEventListener: () => {} };
vm.createContext(ctx);
const loadGz = rel => JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(docsDir, 'data', rel))).toString('utf8'));
const hml2 = JSON.parse(fs.readFileSync(path.join(docsDir, 'data', 'hml2_322.json'), 'utf8'));
const t3 = loadGz('panherv_1k_ont_tier3_1019.json.gz');
const traits = loadGz('poly_traits.json.gz');
// Extract needed helpers cleanly
function extractFn(name) {
  const re = new RegExp(`function ${name}\\b`);
  const m = re.exec(appSrc);
  if (!m) throw new Error('missing ' + name);
  let i = m.index, d = 0, st = false;
  for (; i < appSrc.length; i++) {
    if (appSrc[i] === '{') { d++; st = true; }
    else if (appSrc[i] === '}') { d--; if (st && d === 0) return appSrc.slice(m.index, i + 1); }
  }
  throw new Error('unclosed ' + name);
}
const helpers = [
  'esc', 'trimText', 'humanizePfamDomains', 'isRestoredOrfTrait', 'fmtOnt1019Denom',
  'isOnt1019PolEnvFusion', 'getOnt1019OrfPairKey', 'fmtOnt1019OrfName',
  'parseOnt1019DisrTokens',
  'buildPanHervT3Index', 'lookupOnt1019ForRecord', 'findMatchingOnt1019OrfForTrait',
  'renderOnt1019TraitSub', 'renderOnt1019OrfsBlock', 'renderSingleRouteBlock',
  'renderFrameshiftRoutesTable',
];
vm.runInContext(
  'var DB = {};\n' + helpers.map(extractFn).join('\n'),
  ctx
);
ctx.DB.panHervT3 = t3;
ctx.DB.panHervT3Idx = ctx.buildPanHervT3Index(t3);
const x1q22 = hml2.find(x => x.id === 'GEVE_HML-2_chr1_155627590');
const r1q22 = { kind: 'hml2', subId: x1q22.id, name: 'HML-2 1q22', chrom: x1q22.c, start: x1q22.s, end: x1q22.e, raw: x1q22 };
const tr1q22 = traits.find(t => t.lid === 'GEVE_HML-2_chr1_155627590' && t.ft === 'gag');
const x5p13 = hml2.find(x => x.id === 'GEVE_HML-2_chr5_30487569');
const r5p13 = { kind: 'hml2', subId: x5p13.id, name: 'HML-2 5p13.3', chrom: x5p13.c, start: x5p13.s, end: x5p13.e, raw: x5p13 };
const tr5p13Env = traits.find(t => t.lid === 'GEVE_HML-2_chr5_30487569' && t.ft === 'env');

const ontBlock1q22 = ctx.renderOnt1019OrfsBlock(r1q22);
const routes1q22 = ctx.renderFrameshiftRoutesTable(x1q22.routes, x1q22.pt, x1q22, ontBlock1q22, true);
const traitSub1q22 = ctx.renderOnt1019TraitSub(r1q22, tr1q22);
const traitSub5p13 = ctx.renderOnt1019TraitSub(r5p13, tr5p13Env);
const t3Orfs1q22 = ctx.lookupOnt1019ForRecord(r1q22).t3Orfs;
const polEnvO = t3Orfs1q22.find(o => o.oid === 'T3ORF_00222');
console.log(JSON.stringify({
  polEnvName: ctx.fmtOnt1019OrfName(polEnvO.ft, polEnvO.dom),
  polEnvPairKey: ctx.getOnt1019OrfPairKey(polEnvO),
  has751Col: routes1q22.includes('HPRC 377-donor (n=751)'),
  has286Gag: routes1q22.includes('<strong>286</strong> / 751'),
  hasOntScopeNote: routes1q22.includes('reference-pinned single-frame ORF scans'),
  hasPolEnvInRoutes: routes1q22.includes('Pol-Env fusion'),
  hasAfrSpInRoutes: routes1q22.includes('AFR 36.3%'),
  has434RefMax666: routes1q22.includes('434 aa ref') && routes1q22.includes('max 666 aa'),
  traitSub1q22,
  traitSub5p13,
}));
"""
        ev_o = subprocess.run(["node", "-e", node_chk, DOCS], capture_output=True, text=True, check=True)
        ores = json.loads(ev_o.stdout)
        self.assertEqual(ores["polEnvName"], "Pol-Env fusion")
        self.assertEqual(ores["polEnvPairKey"], "pol")
        for k in ("has751Col", "has286Gag", "hasOntScopeNote", "hasPolEnvInRoutes", "hasAfrSpInRoutes", "has434RefMax666"):
            self.assertTrue(ores[k], (k, ores))
        self.assertIn("434 aa GRCh38 ref frame", ores["traitSub1q22"])
        self.assertIn("59.4% intact", ores["traitSub1q22"])
        self.assertIn("EAS 83.0%", ores["traitSub1q22"])
        self.assertIn("312 aa GRCh38 ref frame", ores["traitSub5p13"])
        self.assertIn("41.1% intact", ores["traitSub5p13"])
        self.assertIn("EAS 67.1%", ores["traitSub5p13"])

    def test_audit_20270101_discov_line1_and_restored_pickers(self):
        """Regression guard for 2027-01-01 DISCOV/LINE-1 truth audit & Pax v2 picker restoration."""
        loc_map = {x["id"]: x for x in self.te_loci}
        orfs_by_loc = {}
        for o in self.te_orfs:
            orfs_by_loc.setdefault(o["lid"], []).append(o)
        l1_map = {x["lid"]: x for x in load_json("line1_catalog.json.gz")}

        # 1. False-positive multi-kb segdup DISCOV_LINE_1 anchors (Daniel's screenshots) purged
        for bad_id in (
            "DISCOV_LINE_1_chr1_196892388_196911503",
            "DISCOV_LINE_1_chr12_11377170_11390043",
            "DISCOV_LINE_1_chr1_86633097_86634521",
            "DISCOV_LINE_1_chr16_46391198_46391198",
        ):
            self.assertNotIn(bad_id, loc_map, bad_id)
            self.assertNotIn(bad_id, orfs_by_loc, bad_id)
            self.assertNotIn(bad_id, l1_map, bad_id)

        # 2. Corrupted empty_site presence & flanking-DNA ORF contamination fixed
        c4 = loc_map["DISCOV_LINE_1_chr4_13594174_13594175"]
        self.assertEqual((c4["np"], c4["nh"], c4["ins_bp"]), (2, 753, 6230))
        c3 = loc_map["DISCOV_LINE_1_chr3_26723090_26723091"]
        self.assertEqual((c3["np"], c3["nh"], c3["ins_bp"]), (4, 753, 5306))
        self.assertEqual([o["ft"] for o in orfs_by_loc[c3["id"]]], ["pol"])
        self.assertEqual(orfs_by_loc[c3["id"]][0]["n_int"], 4)

        # 3. Recovered G2 Pfam ORFs on non-ref LINE-1s (e.g. chr1:41198509 dual-intact RC L1HS!)
        c1 = loc_map["DISCOV_LINE_1_chr1_41198509_41198509"]
        self.assertEqual((c1["np"], c1["nh"], c1["ins_bp"]), (1, 754, 6077))
        self.assertEqual(sorted(o["ft"] for o in orfs_by_loc[c1["id"]]), ["orf1p", "orf2p"])
        self.assertEqual(l1_map[c1["id"]]["tier"], "FULL_DUAL_INTACT_RC")

        # 4. Zero empty_site ORFs with flanking-DNA overcount (n_int > np + 2)
        bad_flank = [
            (o["lid"], o["ft"], o["n_int"], loc_map[o["lid"]]["np"])
            for o in self.te_orfs
            if o["lid"] in loc_map and loc_map[o["lid"]].get("rs") == "empty_site" and o["n_int"] > loc_map[o["lid"]]["np"] + 2
        ]
        self.assertEqual(bad_flank, [], f"Flanking-DNA contaminated empty_site ORFs: {bad_flank[:5]}")

        # 5. Zero vague 'exact break not called' text anywhere in app.js & HML-2 tandem arrays preset filters all 39 multi-copy HML-2 loci
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_js = fh.read()
        self.assertNotIn("exact break not called", app_js)
        self.assertIn("mode: 'facet_filter'", app_js)
        self.assertIn("cats: ['hml2'],\n    feats: ['cnv']", app_js)
        mc_hml2 = [x for x in self.hml2 if ((x.get("cnv") or {}).get("mc", 0) > 0) or ((x.get("cnv") or {}).get("max_cp", 0) > 1) or ((x.get("r754") or {}).get("mc", 0) > 0) or ((x.get("r754") or {}).get("max_cp", 0) > 1)]
        self.assertEqual(len(mc_hml2), 39)

        # 6. Verified Pax v2 haplotype picker coverage (>=99.8% pres, >=98.5% orfs, >=97.5% splits)
        hm = load_json("hap_members.json.gz")
        self.assertGreaterEqual(hm["_meta"]["n_pres"], 9190)
        self.assertLessEqual(hm["_meta"]["n_pres_withheld"], 20)
        self.assertGreaterEqual(hm["_meta"]["n_orfs"], 14250)
        self.assertGreaterEqual(hm["_meta"]["n_orf_splits_verified"], 760)
        self.assertLessEqual(hm["_meta"]["n_orf_splits_withheld"], 20)
        # Verify exact NA20762#1 partial ORF1p carrier on L1PA3 2q32.3!
        o_enc = hm["orfs"]["GEVE_L1PA3_chr2_193705635|orf1p"]
        self.assertEqual(len(o_enc), 4)
        self.assertEqual(o_enc[3][0], 0)  # complement encoded (1 partial hap)
        self.assertEqual(len(o_enc[3][1]), 1)
        self.assertTrue(hm["haps"][o_enc[3][1][0]].startswith("NA20762#1|EUR|"))
        # Verify exact NA18612#1 carrier on 5q32 non-ref LINE-1!
        p_5q = hm["pres"]["DISCOV_LINE_1_chr5_148202757_148202757"]
        self.assertEqual(p_5q[0], 1)
        self.assertEqual(len(p_5q[1]), 1)
        self.assertTrue(hm["haps"][p_5q[1][0]].startswith("NA18612#1|"))

    def test_audit_20270102_cov_ont_table_schematics_and_classification(self):
        """Regression guard for 2027-01-02 fixes: HML-2 cov/1p31.1b/10p12.1, readable ONT ORF table,
        structural-state mini-schematics, Split-read QC labels, and 0 HERV_HMM_candidate remaining."""
        h_by_id = {x["id"]: x for x in self.hml2}
        # 1. HML-2 1p31.1b retains T1 Env & 3' LTR (6,373 bp cov, Δ2,807 pro+pol + Δ292 Type 1); 10p12.1 is solo_ltr in GRCh38
        p1b = h_by_id["GEVE_HML-2_chr1_75377926"]
        self.assertEqual(p1b["cov"], [[0, 3496], [6303, 6500], [6792, 9472]])
        self.assertEqual(len(p1b["dels"]), 2)
        p10 = h_by_id["DISCOV_HERV_K_chr10_26892758_26894437"]
        self.assertEqual(p10["et"], "solo_ltr")
        self.assertEqual(p10["cov"], [[0, 968]])
        # Zero HML-2 proviruses trigger bogus refDelCohortIntact!
        for r in self.hml2:
            cov = r.get("cov") or []
            rt = r.get("routes") or r.get("routes_all_prv") or r.get("routes_s8") or r.get("frag_routes")
            if not rt or not cov or r.get("et") in ("empty_site", "solo_ltr", "HML2_SOLO_LTR"):
                continue
            is_t1 = r.get("pt") == "Type 1"
            wins = {"gag": (1112, 3112), "pro": (2938, 3918), "pol": (3915, 6500 if is_t1 else 6749), "env": (6792 if is_t1 else 6451, 8550)}
            for g, (w0, w1) in wins.items():
                ov = sum(max(0, min(b, w1) - max(a, w0)) for a, b in cov)
                self.assertFalse(ov / (w1 - w0) < 0.35 and (rt.get(g) or 0) > 0, (r.get("loc"), g))

        # 2. Zero HERV_HMM_candidate and zero RVT_candidate loci remain; chr11 11q13.4 classified as HERV-E; Alu/AT/satellite false positives purged
        rem_hmm = [r for r in self.te_loci if r.get("sub") == "HERV_HMM_candidate" or r.get("fam") == "HERV_ORF_Discovery"]
        self.assertEqual(rem_hmm, [])
        rem_rvt = [r for r in self.te_loci if r.get("sub") == "RVT_candidate" or r.get("fam") == "RT_Coding_Retroelement"]
        self.assertEqual(rem_rvt, [])
        loc_map = {r["id"]: r for r in self.te_loci}
        self.assertEqual(loc_map["DISCOV_HERV_ORF_Discovery_chr11_71903884_71903885"]["sub"], "HERVE-int")
        self.assertEqual(loc_map["DISCOV_HERV_ORF_Discovery_chr13_41442561_41442562"]["sub"], "HERVE-int")
        self.assertEqual(loc_map["DISCOV_HERV_ORF_Discovery_chr14_103240135_103240136"]["sub"], "HERVK9-int")
        self.assertEqual(loc_map["DISCOV_HERV_ORF_Discovery_chr16_72074574_72074575"]["sub"], "HERVI-int")
        for purged in (
            "DISCOV_HERV_ORF_Discovery_chr3_128694886_128694887",
            "DISCOV_HERV_ORF_Discovery_chr3_128695825_128695826",
            "DISCOV_HERV_ORF_Discovery_chrX_95139565_95139566",
            "DISCOV_HERV_ORF_Discovery_chr16_72075833_72075834",
            "DISCOV_RT_Coding_Retroelement_chr18_1840279_1840279",
        ):
            self.assertNotIn(purged, loc_map, purged)

        # 3. Frontend checks: readable ONT ORF table (zero dead T2_CONS_ATG rows / zero SOLO_LTR_CONVERSION raw tokens),
        # structural-state mini-schematics restored, clean Split-read QC label, and cohort-scope notes on MEI & ncORF
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_js = fh.read()
        self.assertNotIn("Two sources differ here:", app_js)
        self.assertIn("function renderHml2StateMiniSvg(", app_js)
        self.assertIn("struct-state-grid", app_js)
        self.assertIn("function parseOnt1019DisrTokens(", app_js)
        self.assertIn("Split-read QC", app_js)
        self.assertIn("Cross-genotyped in HPRC Release 2", app_js)
        self.assertIn("Cohort scope: HPRC Release 2 phased assemblies", app_js)

        node_chk = r"""
const fs = require('fs'), path = require('path'), zlib = require('zlib'), vm = require('vm');
const docsDir = process.argv[1];
const appSrc = fs.readFileSync(path.join(docsDir, 'js', 'app.js'), 'utf8');
const ctx = { console, Math, Number, String, Array, Object, Set, Map, JSON, RegExp, Date };
vm.createContext(ctx);
const loadGz = rel => JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(docsDir, 'data', rel))).toString('utf8'));
const hml2 = JSON.parse(fs.readFileSync(path.join(docsDir, 'data', 'hml2_322.json'), 'utf8'));
const t3 = loadGz('panherv_1k_ont_tier3_1019.json.gz');
function extractFn(name) {
  const re = new RegExp(`function ${name}\\b`);
  const m = re.exec(appSrc);
  if (!m) throw new Error('missing ' + name);
  let i = m.index, d = 0, st = false;
  for (; i < appSrc.length; i++) {
    if (appSrc[i] === '{') { d++; st = true; }
    else if (appSrc[i] === '}') { d--; if (st && d === 0) return appSrc.slice(m.index, i + 1); }
  }
  throw new Error('unclosed ' + name);
}
const fns = ['esc', 'trimText', 'humanizePfamDomains', 'fmtOnt1019Denom', 'isOnt1019PolEnvFusion',
  'fmtOnt1019OrfName', 'parseOnt1019DisrTokens', 'buildPanHervT3Index', 'lookupOnt1019ForRecord',
  'renderOnt1019OrfsBlock', 'renderHml2StateMiniSvg'];
vm.runInContext('var DB = {};\n' + fns.map(extractFn).join('\n'), ctx);
ctx.DB.panHervT3 = t3;
ctx.DB.panHervT3Idx = ctx.buildPanHervT3Index(t3);
const x1p = hml2.find(x => x.id === 'GEVE_HML-2_chr1_75377926');
const html1p = ctx.renderOnt1019OrfsBlock({ kind: 'hml2', subId: x1p.id, name: 'HML-2 1p31.1b', chrom: x1p.c, start: x1p.s, end: x1p.e, raw: x1p });
const miniD = ctx.renderHml2StateMiniSvg('D', x1p);
const miniS = ctx.renderHml2StateMiniSvg('S', x1p);
console.log(JSON.stringify({
  hasRawSoloToken: html1p.includes('SOLO_LTR_CONVERSION'),
  hasRawT2Orf: html1p.includes('t2_orf_'),
  hasCleanStartLost: html1p.includes('Start lost (7)'),
  hasCleanFsChip: html1p.includes('−58 bp FS aa 21 (3)'),
  hasCleanStopChip: html1p.includes('Stop aa 393 (2)'),
  hasAncRow: html1p.includes('ont-orf-anc-row'),
  hasOmittedNote: html1p.includes('5 targets with 0 intact haplotypes omitted'),
  miniDOk: miniD.includes('<svg') && miniD.includes('#d97706'),
  miniSOk: miniS.includes('<svg') && miniS.includes('LTR'),
}));
"""
        ev = subprocess.run(["node", "-e", node_chk, DOCS], capture_output=True, text=True, check=True)
        res = json.loads(ev.stdout)
        self.assertFalse(res["hasRawSoloToken"], res)
        self.assertFalse(res["hasRawT2Orf"], res)
        for k in ("hasCleanStartLost", "hasCleanFsChip", "hasCleanStopChip", "hasAncRow", "hasOmittedNote", "miniDOk", "miniSOk"):
            self.assertTrue(res[k], (k, res))

    def test_ont1019_kcon_routes_and_mei_hprc_xgeno(self):
        """Regression guard for 1000G ONT HML-2 KCON route integration, HPRC Rel. 2 MEI cross-genotyping, and 0 RVT_candidate."""
        kcon = load_json("ont1019_hml2_kcon_routes.json.gz")
        self.assertGreaterEqual(len(kcon.get("loci", {})), 90)
        self.assertGreaterEqual(len(kcon.get("by_id", {})), 85)
        self.assertEqual(kcon["_meta"]["sha1_mismatch"], 0)

        mei_hprc = load_json("mei_hprc_r2_genotypes.json.gz")
        self.assertGreaterEqual(len(mei_hprc.get("loci", {})), 12500)
        alu11 = mei_hprc["loci"].get("chr11-25583578-INS-328")
        self.assertIsNotNone(alu11)
        self.assertEqual(alu11["nh"], 466)
        self.assertGreater(alu11["np"], 250)

        nc_1kg = load_json("ncorf_1kg3202_genotypes.json.gz")
        self.assertGreaterEqual(len(nc_1kg.get("orfs", {})), 7300)
        self.assertLessEqual(nc_1kg["_meta"]["hprc_concordance_mae_pct"], 1.5)
        self.assertGreaterEqual(nc_1kg["_meta"]["track_concordance"]["Aim (a) HPRC Non-Ref ORF"]["r"], 0.95)
        rp4 = nc_1kg["orfs"].get("A1|RP4-566L20.1|102aa")
        self.assertIsNotNone(rp4)
        self.assertEqual(rp4["nh"], 6404)
        self.assertAlmostEqual(rp4["pct"], 38.65, delta=1.0)
        self.assertGreater(rp4["afr"], 70.0)
        self.assertLess(rp4["eur"], 25.0)

        # Verify live Node VM rendering of 1000G ONT KCON column, ancestry pills, and top lesions on 7p22.1 & 11q22.1
        node_chk = r"""
const fs = require('fs'), path = require('path'), zlib = require('zlib'), vm = require('vm');
const docsDir = process.argv[1];
const appSrc = fs.readFileSync(path.join(docsDir, 'js', 'app.js'), 'utf8');
const ctx = { console, Math, Number, String, Array, Object, Set, Map, JSON, RegExp, Date };
vm.createContext(ctx);
const loadGz = rel => JSON.parse(zlib.gunzipSync(fs.readFileSync(path.join(docsDir, 'data', rel))).toString('utf8'));
const hml2 = JSON.parse(fs.readFileSync(path.join(docsDir, 'data', 'hml2_322.json'), 'utf8'));
const kcon = loadGz('ont1019_hml2_kcon_routes.json.gz');
function extractFn(name) {
  const re = new RegExp(`function ${name}\\b`);
  const m = re.exec(appSrc);
  if (!m) throw new Error('missing ' + name);
  let i = m.index, d = 0, st = false;
  for (; i < appSrc.length; i++) {
    if (appSrc[i] === '{') { d++; st = true; }
    else if (appSrc[i] === '}') { d--; if (st && d === 0) return appSrc.slice(m.index, i + 1); }
  }
  throw new Error('unclosed ' + name);
}
const fns = ['esc', 'lookupOnt1019KconForRecord', 'renderOntKconSubSummary', 'renderSingleRouteBlock', 'renderFrameshiftRoutesTable'];
vm.runInContext('var DB = {}; var SUNBURST_SP_COLORS = {AFR:"#d97706",AMR:"#dc2626",EAS:"#0284c7",EUR:"#2563eb",SAS:"#7c3aed"};\n' + fns.map(extractFn).join('\n'), ctx);
ctx.DB.ont1019Kcon = kcon;
const x7p = hml2.find(x => x.loc === 'HML-2_7p22.1' || x.loc === '7p22.1');
const x11q = hml2.find(x => x.loc === 'HML-2_11q22.1' || x.loc === '11q22.1');
const k7p = ctx.lookupOnt1019KconForRecord({ kind: 'hml2', raw: x7p });
const k11q = ctx.lookupOnt1019KconForRecord({ kind: 'hml2', raw: x11q });
const h7p = ctx.renderFrameshiftRoutesTable(x7p.routes, x7p.pt, x7p, '', true, k7p);
const h11q = ctx.renderFrameshiftRoutesTable(x11q.routes, x11q.pt, x11q, '', true, k11q);
console.log(JSON.stringify({
  k7pN: k7p?.n || 0,
  h7pHasOntCol: h7p.includes('1000G ONT (n=2,001)'),
  h7pHasGagCnt: h7p.includes('<strong>570</strong> / 2,001'),
  h7pHasLesion: h7p.includes('Stop@179'),
  h7pHasAnc: h7p.includes('1000G ONT KCON ancestry stratification'),
  h7pNoOldCaveat: !h7p.includes('rather than KCON frameshift/splice calling'),
  k11qEnv: k11q?.env || 0,
  h11qHasOntCol: h11q.includes('1000G ONT (n=881)'),
}));
"""
        ev = subprocess.run(["node", "-e", node_chk, DOCS], capture_output=True, text=True, check=True)
        res = json.loads(ev.stdout)
        self.assertEqual(res["k7pN"], 2001, res)
        self.assertEqual(res["k11qEnv"], 2, res)
        for k in ("h7pHasOntCol", "h7pHasGagCnt", "h7pHasLesion", "h7pHasAnc", "h7pNoOldCaveat", "h11qHasOntCol"):
            self.assertTrue(res[k], (k, res))

    def test_whole_db_audit_fixes_20270102(self):
        """Regression guard for 2027-01-02 whole-DB audit: 0 withheld HPRC pickers,
        1,758 non-ref LINE-1 consensus/RM424 profiles, 0 Unknown TEs, 0 UNRESOLVED_OR_COMPLEX
        solo-LTRs, 0 awaiting-BAM tandems, and resolved PHERV_INS_001159."""
        # 1. Zero withheld HPRC haplotype picker lists
        hm = load_json("hap_members.json.gz")
        self.assertEqual(len(hm["wh_pres"]), 0)
        self.assertEqual(len(hm["wh_orfs"]), 0)
        self.assertEqual(len(hm["wh_splits"]), 0)
        self.assertEqual(hm["_meta"]["n_pres_withheld"], 0)
        self.assertEqual(hm["_meta"]["n_orfs_withheld"], 0)
        self.assertEqual(hm["_meta"]["n_orf_splits_withheld"], 0)
        self.assertIn("HML6_5q13.2e|pro", hm["orfs"])
        self.assertEqual(len(hm["orfs"]["HML6_5q13.2e|pro"]), 4)
        self.assertIn("DISCOV_ERVL_chr12_117748771_117749128|pol", hm["orfs"])
        self.assertEqual(len(hm["orfs"]["DISCOV_ERVL_chr12_117748771_117749128|pol"]), 4)
        self.assertIn("HML2_SCAN_00030", hm["pres"])

        # 2. All 1,758 non-ref LINE-1s profiled (1,705 L1.3 + 53 RM424), 0 'consensus break alignment pending'
        cp = load_json("te_cons_profiles.json.gz")
        self.assertEqual(cp["n_profiles"], 9312)
        self.assertIn("DISCOV_LINE_1_chr8_46619180_46619181", cp["loci"])
        self.assertGreaterEqual(cp["loci"]["DISCOV_LINE_1_chr8_46619180_46619181"]["gb"]["orf2p"]["ns"], 5)
        with open(os.path.join(DOCS, "js", "app.js"), encoding="utf-8") as fh:
            app_js = fh.read()
        self.assertNotIn("consensus break alignment pending", app_js)

        # 3. Zero 'Unknown' TE loci or ORFs
        self.assertEqual(sum(1 for x in self.te_loci if str(x.get("fam", "")).lower() == "unknown"), 0)
        te_orfs = load_json("te_orfs_16013.json.gz")
        self.assertEqual(sum(1 for x in te_orfs if str(x.get("fam", "")).lower() == "unknown"), 0)
        by_id = {x["id"]: x for x in self.te_loci}
        self.assertEqual(by_id["GEVE_Unknown_chr2_69960659"]["gn"], "ASPRV1")
        self.assertEqual(by_id["GEVE_Unknown_chrX_52279581"]["sub"], "ERVL108-int")

        # 4. Zero UNRESOLVED_OR_COMPLEX solo-LTRs across sololtr_217, hml2_322, poly_traits
        for fn in ("sololtr_217.json", "hml2_322.json", "poly_traits.json.gz"):
            self.assertNotIn("UNRESOLVED_OR_COMPLEX", json.dumps(load_json(fn)), fn)
        sl_by_id = {x["lid"]: x for x in load_json("sololtr_217.json")}
        self.assertEqual(sl_by_id["HML2_SCAN_00005"]["pur"], "PURE_SOLO_LTR")
        self.assertEqual(sl_by_id["HML2_SCAN_00005"]["bp"], 968)
        self.assertEqual(sl_by_id["HML2_SCAN_00021"]["pur"], "PURE_SOLO_LTR")
        self.assertEqual(sl_by_id["HML2_SCAN_00021"]["bp"], 962)

        # 5. Zero quaak_flank_clean_awaiting_bam tandems
        td = load_json("tandem_754hap_locus_summary.json.gz")["loci"]
        td_by_id = {x["locus_id"]: x for x in td}
        self.assertNotIn("awaiting", json.dumps(td).lower())
        self.assertEqual(td_by_id["TH_084_HERVH_chr17_11971k"]["raw_read_ver"]["status"], "ont_r10_confirmed")
        self.assertEqual(td_by_id["TH_176_HML2_chr7_4582k"]["raw_read_ver"]["status"], "r2_r3_flagger_nucflag_confirmed")

        # 6. Resolved PHERV_INS_001159 (0 UNRESOLVED_ORTHOLOGY_YOUNG_CLOCK)
        ont = load_json("panherv_1k_ont_1019.json.gz")
        self.assertNotIn("UNRESOLVED_ORTHOLOGY_YOUNG_CLOCK", json.dumps(ont))
        p1159 = next(x for x in ont["loci"] if x["id"] == "PHERV_INS_001159")
        self.assertEqual(p1159["flag"], "INSIDE_REF_ERV_TANDEM")
        self.assertEqual(p1159["o_hi"], 6.4)


if __name__ == "__main__":
    unittest.main()
