#!/usr/bin/env python3
"""
Build docs/data/provirus_expr_mech.json.gz: systematic empirical + literature
expression/transcription mechanism profiles across ALL 2,818 GRCh38 HERV proviruses
(84 HML-2 + 2,734 non-HML-2 HERVs).

Combines 5 independent evidence layers:
  1. RepeatMasker 4.2.4 5'/3' LTR architecture (rm_ltr_flags.json.gz)
  2. GENCODE v50 host-gene intronic/exonic orientation + exonized TSS/TES roles
  3. 24-cohort recount3 6-window RNA-seq coverage (up2, up1, ltr5, body, ltr3, dn1)
  4. 28,858-sample recount3 GTEx+TCGA splice junctions (upstream host/LTR in,
     internal viral splicing, downstream splice-out, antisense splicing)
  5. Published literature mechanisms (Burn et al. 2022 PLOS Biology Table S1 +
     peer-reviewed HML-2 and landmark non-HML-2 HERV citations with DOIs/PMIDs)
"""
import bisect, csv, gzip, json, re, zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

PAN_DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/PanDarkDB/docs/data")
MECH_DIR = Path("/Users/Daniel/.gemini/antigravity/brain/da3eab81-72c3-4f22-a61b-80d417c077d0/scratch/mech_work")
BURN_XLSX = Path("/Users/Daniel/Documents/HML-2 manuscript work/project/working/type1_ltr5hs_matched_control_agent/sources/pbio.3001826.s004.xlsx")

# ---------------------------------------------------------------------
# 1. Load Burn et al. 2022 Table S1 (37 GTEx-expressed HML-2 proviruses)
# ---------------------------------------------------------------------
burn_by_name = {}
if BURN_XLSX.exists():
    with zipfile.ZipFile(BURN_XLSX) as z:
        ns = {"a": "http://schemas.openxmlformats.org/spreadsheetml/2006/main"}
        ss = ["".join(t.text or "" for t in si.findall(".//a:t", ns)) for si in ET.fromstring(z.read("xl/sharedStrings.xml")).findall("a:si", ns)]
        rows = []
        for row in ET.fromstring(z.read("xl/worksheets/sheet1.xml")).findall(".//a:sheetData/a:row", ns):
            vals = []
            for c in row.findall("a:c", ns):
                t = c.attrib.get("t")
                v = c.find("a:v", ns)
                val = v.text if v is not None else ""
                if t == "s" and val.isdigit():
                    val = ss[int(val)]
                vals.append(val.strip())
            rows.append(vals)
        # Header at row index 1
        for r in rows[2:]:
            if len(r) < 14 or not r[0] or r[0].startswith("*"):
                continue
            nm = r[0].strip()
            burn_by_name[nm] = {
                "name": nm, "chr": r[1],
                "s": int(float(r[2])) if r[2].replace(".", "").isdigit() else 0,
                "e": int(float(r[3])) if r[3].replace(".", "").isdigit() else 0,
                "st": r[4], "ltr": r[5], "host": r[7], "gloc": r[8],
                "full5": r[10], "mode": r[11].strip(),
                "top_tis": r[13] if len(r) > 13 else "",
                "n_tis": int(float(r[14])) if len(r) > 14 and r[14].replace(".", "").isdigit() else 0,
            }
print(f"Loaded Burn et al. 2022 Table S1: {len(burn_by_name)} HML-2 proviruses")

# ---------------------------------------------------------------------
# 2. Verified peer-reviewed literature mechanism table (from Agent dec53fcc)
# ---------------------------------------------------------------------
LIT_CURATED = {
    "3q12.3": {
        "cls": "MIXED_LTR_HOST",
        "partner": "Native 5' LTR5Hs + upstream exon (ENSG00000293268, 4.5 kb upstream)",
        "tfs": "HOX-PBX (human-fixed activating 5' LTR variant), Sp1/Sp3",
        "summary": "Broadly expressed across normal human tissues (53/54 GTEx tissues; Burn et al. 2022) via its intact 5' LTR5Hs harboring a human-fixed activating HOX-PBX motif (Montesion et al. 2018); recount3 junctions also show recurrent upstream exon splicing into the 5' leader (ENSG00000293268).",
        "cites": [
            ["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"],
            ["Montesion et al. 2018 (J Virol)", "10.1128/JVI.01258-17"],
            ["Montesion et al. 2018 (Retrovirology)", "10.1186/s12977-018-0441-2"],
        ],
    },
    "1q22": {
        "cls": "CHIMERIC_UPSTREAM",
        "partner": "Upstream GON4L/YY1AP1 pseudogene (ENSG00000287839) + IFN-gamma-inducible solo LTR12F (~1.5 kb upstream) + native 5' LTR5Hs",
        "tfs": "IFN-gamma / IRF1 (induces LTR12F-initiated isoforms, not GON4L-initiated isoforms); NF-kB / macrophage activation",
        "summary": "Transcribed primarily via chimeric splicing from an upstream GON4L pseudogene exon (either directly or through an intervening exonized LTR12F) and from the IFN-gamma-inducible LTR12F promoter itself, alongside canonical internal splicing in germ-cell lines (NCCIT).",
        "cites": [
            ["Murimi-Worstell et al. 2025 (Mob DNA)", "10.1186/s13100-025-00365-w"],
            ["Russ et al. 2023 (Microbiol Spectr)", "10.1128/spectrum.04438-22"],
            ["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"],
            ["Gleason et al. 2025 (NAR)", "10.1093/nar/gkaf011"],
        ],
    },
    "22q11.23": {
        "cls": "CHIMERIC_UPSTREAM",
        "partner": "Upstream solo LTR5Hs (551 bp upstream of proviral 5' LTR5B); sense overlap with prostate lncRNA PCAT14",
        "tfs": "Androgen receptor (AR) in prostate/PRAD; 48 unique predicted TFBS in upstream diverged LTR5Hs",
        "summary": "Carries an older LTR5B 5' LTR, but transcription in normal prostate, prostate adenocarcinoma (PRAD, annotated as PCAT14), and Tera-1 cells is driven by a diverged human-specific solo LTR5Hs 551 bp upstream.",
        "cites": [
            ["Bhardwaj et al. 2015 (Viruses)", "10.3390/v7030939"],
            ["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"],
            ["Shukla et al. 2016 (Neoplasia)", "10.1016/j.neo.2016.07.001"],
            ["Goering et al. 2015 (Prostate)", "10.1002/pros.23095"],
        ],
    },
    "22q11.21": {
        "cls": "BIDIRECTIONAL_3LTR",
        "partner": "Native 5' LTR5Hs bidirectional enhancer/promoter paired head-to-head (2.2 kb) with PRODH",
        "tfs": "SOX2 (brain/hippocampus enhancer for PRODH), OCT4/YY1/Sp1-Sp3, CpG hypomethylation",
        "summary": "Its human-specific 5' LTR5Hs functions both as an autonomous sense promoter in germ-cell tumors (Tera-1, NCCIT) and as a SOX2-dependent, methylation-regulated bidirectional enhancer for the divergently oriented PRODH gene in human brain.",
        "cites": [
            ["Suntsova et al. 2013 (PNAS)", "10.1073/pnas.1318172110"],
            ["Bhardwaj et al. 2015 (Viruses)", "10.3390/v7030939"],
            ["Gleason et al. 2025 (NAR)", "10.1093/nar/gkaf011"],
        ],
    },
    "1q23.3": {
        "cls": "MIXED_LTR_HOST",
        "partner": "CD48 intron 1 (antisense) + upstream MER11C/ENSG00000228863 splice donors + native 5' LTR5Hs",
        "tfs": "EBV LMP2A (ITAM signaling), IFN-alpha, NF-kB / local CD48 enhancer activation",
        "summary": "Integrated antisense inside CD48 intron 1. Shows autonomous 5' LTR transcription in normal GTEx testis (Burn et al. 2022), inducible activation by EBV LMP2A and IFN-alpha in B cells (Sutkowski et al. 2001/2004), and upstream chimeric splicing in recount3 (THYM, SKCM, testis).",
        "cites": [
            ["Sutkowski et al. 2001 (Immunity)", "10.1016/S1074-7613(01)00210-2"],
            ["Sutkowski et al. 2004 (J Virol)", "10.1128/JVI.78.14.7852-7860.2004"],
            ["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"],
        ],
    },
    "7p22.1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5Hs (intergenic tandem provirus sharing central LTR)",
        "tfs": "MITF-M (melanoma, Rec-MITF feedback), OCT4/SOX2 (hESC/embryo/germ cell), Sp1/Sp3, CpG hypomethylation",
        "summary": "Polymorphic tandem HML-2 provirus autonomously transcribed from its intact 5' LTR5Hs with canonical internal splicing across germ-cell tumors, preimplantation embryos, melanoma, and 14 normal GTEx tissues (peak testis).",
        "cites": [
            ["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"],
            ["Grow et al. 2015 (Nature)", "10.1038/nature14308"],
            ["Katoh et al. 2011 (Neoplasia)", "10.1593/neo.11794"],
            ["Fuchs et al. 2011 (J Virol)", "10.1128/JVI.02539-10"],
        ],
    },
    "12q14.1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5Hs (intergenic)",
        "tfs": "Kidney-cortex-restricted transcriptional activation",
        "summary": "Autonomously transcribed from its intact 5' LTR5Hs with strict normal-tissue restriction to kidney cortex in GTEx, accompanied by canonical internal viral splicing.",
        "cites": [["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"]],
    },
    "10p14": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5Hs (intergenic; antisense overlap with LINP1)",
        "tfs": "Active in 13 normal GTEx tissues (peak Brain Caudate)",
        "summary": "Autonomously transcribed from its intact 5' LTR5Hs across 13 normal GTEx tissues (highest in brain caudate).",
        "cites": [["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"]],
    },
    "11q23.3": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5Hs (intergenic)",
        "tfs": "Normal thyroid (GTEx) and germ-cell tumors (TGCT, NCCIT)",
        "summary": "Autonomously driven by its 5' LTR5Hs in normal thyroid (GTEx) and strongly expressed with canonical internal splicing in germ-cell tumors (TGCT, NCCIT).",
        "cites": [
            ["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"],
            ["Gleason et al. 2025 (NAR)", "10.1093/nar/gkaf011"],
        ],
    },
    "4q35.2": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5A (intergenic)",
        "tfs": "Kidney cortex (sole LTR5A-driven HML-2 locus in GTEx)",
        "summary": "Only LTR5A-subfamily provirus in GTEx with autonomous expression from its own intact 5' LTR, restricted to normal kidney cortex.",
        "cites": [["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"]],
    },
    "11q12.3": {
        "cls": "HOST_READTHROUGH",
        "partner": "ASRGL1 intron (antisense)",
        "tfs": "Co-expressed with host gene ASRGL1 (sole significant genic WGCNA correlation in Burn et al. 2022)",
        "summary": "Inserted antisense within an intron of ASRGL1 and transcribed via readthrough; the single genic HML-2 provirus showing statistically significant WGCNA co-expression with its host gene in Burn et al. 2022.",
        "cites": [["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"]],
    },
    "6q25.1": {
        "cls": "CHIMERIC_UPSTREAM",
        "partner": "Lacks 5' LTR completely; upstream PLEKHG1 / intergenic splice donors & readthrough",
        "tfs": "32/54 GTEx tissues (peak Spleen)",
        "summary": "Burn et al. 2022 readthrough exemplar (Fig 4B): lacks its 5' LTR and gag-pro-pol region completely, yet continuous RNA coverage and upstream splice junctions from PLEKHG1 and flanking exons drive expression across 32 normal tissues.",
        "cites": [["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"]],
    },
    "5q33.3": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5Hs (integrated antisense inside SGCD intron)",
        "tfs": "OCT4/SOX2, CpG hypomethylation; top expressed HML-2 in NCCIT embryonal carcinoma & Tera-1, repressed in GTEx somatic tissues",
        "summary": "Prototype HERV-K10 provirus antisense inside an SGCD intron; silenced in normal somatic tissues but strongly 5' LTR5Hs-driven and canonically spliced in germ-cell tumors (NCCIT, Tera-1), pluripotent cells, and melanoma.",
        "cites": [
            ["Gleason et al. 2025 (NAR)", "10.1093/nar/gkaf011"],
            ["Grow et al. 2015 (Nature)", "10.1038/nature14308"],
            ["Schmitt et al. 2013 (GBE)", "10.1093/gbe/evt010"],
        ],
    },
    "6q14.1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5Hs (integrated antisense inside MEI4 intron)",
        "tfs": "Sp1/Sp3, MITF/SOX2/OCT4; melanoma, germ-cell tumors, hESC; repressed in normal somatic tissues",
        "summary": "Polymorphic intact Type II provirus antisense within MEI4; repressed in normal GTEx tissues but autonomously transcribed from its 5' LTR5Hs in germ-cell tumors, pluripotent stem cells, and melanoma.",
        "cites": [
            ["Schmitt et al. 2013 (GBE)", "10.1093/gbe/evt010"],
            ["Bhardwaj et al. 2015 (Viruses)", "10.3390/v7030939"],
            ["Grow et al. 2015 (Nature)", "10.1038/nature14308"],
        ],
    },
    "11q22.1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5Hs (integrated antisense inside TRPC6 intron)",
        "tfs": "OCT4/SOX2, CpG hypomethylation; embryonal carcinoma & transformed mammary models",
        "summary": "Polymorphic full-length LTR5Hs provirus antisense inside TRPC6; repressed in normal somatic tissues but transcribed from its 5' LTR in germ-cell tumors and pluripotent cells.",
        "cites": [
            ["Bhardwaj et al. 2015 (Viruses)", "10.3390/v7030939"],
            ["Montesion et al. 2018 (J Virol)", "10.1128/JVI.01258-17"],
        ],
    },
    "11p15.4": {
        "cls": "MIXED_LTR_HOST",
        "partner": "Native 5' LTR5A carrying a polymorphic neoplastic TFBS (MAF ~51%)",
        "tfs": "Polymorphic TFBS in 5' LTR (breast cancer cell lines); 8 GTEx tissues (peak Thyroid)",
        "summary": "Montesion et al. (2018) showed strong 5' LTR5A promoter activity in tumorigenic breast cells governed by a human-polymorphic TFBS (~51% allele frequency); scored Uncertain in unstranded normal GTEx reads.",
        "cites": [
            ["Montesion et al. 2018 (Retrovirology)", "10.1186/s12977-018-0441-2"],
            ["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"],
        ],
    },
    "4p16.1b": {
        "cls": "MIXED_LTR_HOST",
        "partner": "Native 5' LTR5A (active in mammary transformation) vs readthrough in normal GTEx tissues",
        "tfs": "Tumorigenic mammary transformation (5' LTR-driven) vs normal thyroid readthrough",
        "summary": "Context-dependent transcription: active 5' LTR-driven sense transcription in transformed mammary epithelial cells (Montesion et al. 2018), but readthrough in normal GTEx tissues (Burn et al. 2022).",
        "cites": [
            ["Montesion et al. 2018 (J Virol)", "10.1128/JVI.01258-17"],
            ["Burn et al. 2022 (PLoS Biol)", "10.1371/journal.pbio.3001826"],
        ],
    },
    "8p23.1a": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR5Hs (polymorphic HERV-K115, antisense in DEFB107B intron)",
        "tfs": "Tightly repressed by 5' LTR CpG methylation in somatic tissues; reactivated upon DNA demethylation",
        "summary": "Insertionally polymorphic provirus whose intact 5' LTR5Hs promoter is tightly silenced by CpG methylation in normal somatic tissues and reactivated upon hypomethylation.",
        "cites": [["Lavie et al. 2005 (J Virol)", "10.1128/JVI.79.2.876-883.2005"]],
    },
    "19q11": {
        "cls": "CHIMERIC_UPSTREAM",
        "partner": "Lacks functional 5' LTR; overlaps pericentromeric lncRNA ERVK-28",
        "tfs": "Cancer/teratocarcinoma lines via external upstream initiation",
        "summary": "Pericentromeric provirus lacking an intact 5' LTR; transcripts observed in germ-cell and cancer cell lines depend on external upstream transcriptional initiation.",
        "cites": [
            ["Tönjes et al. 1999 (J Virol)", "10.1128/JVI.73.11.9187-9195.1999"],
            ["Bhardwaj et al. 2015 (Viruses)", "10.3390/v7030939"],
        ],
    },
    # Landmark non-HML-2 HERV proviruses (matched by ID or coordinate)
    "CURATED_ERVW-1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Bipartite 5' LTR core promoter + upstream MaLR Trophoblast-Specific Enhancer (URE/TSE)",
        "tfs": "GCM1 (GCMa), AP-2, Sp1, cAMP/PKA; hypomethylated in placenta & germ-cell tumors (TGCT), hypermethylated in somatic tissues",
        "summary": "Placenta-specific Syncytin-1 expression is driven by a bipartite regulatory module pairing the ERVWE1 5' LTR U3 core promoter with an immediately adjacent upstream MaLR Trophoblast-Specific Enhancer bound by GCM1.",
        "cites": [
            ["Prudhomme et al. 2004 (J Virol)", "10.1128/JVI.78.22.12157-12168.2004"],
            ["Yu et al. 2002 (J Biol Chem)", "10.1074/jbc.M209316200"],
        ],
    },
    "CURATED_ERVFRD-1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR (intergenic Syncytin-2 provirus)",
        "tfs": "GCM1, cAMP/forskolin, strict 5' LTR CpG methylation gating",
        "summary": "Transcribed autonomously from its native 5' LTR promoter under activation by placental master regulator GCM1 and repressed by 5' LTR CpG hypermethylation in somatic tissues.",
        "cites": [
            ["Blaise et al. 2003 (PNAS)", "10.1073/pnas.2132646100"],
            ["Liang et al. 2010 (Biol Reprod)", "10.1095/biolreprod.110.083915"],
        ],
    },
    "CURATED_ERV3-1": {
        "cls": "MIXED_LTR_HOST",
        "partner": "Native 5' LTR driving both ERV3-1 env and downstream chimeric ERV3-1–ZNF117 splicing",
        "tfs": "Syncytiotrophoblast, adrenal cortex, myeloid differentiation, broad epithelial/cancer expression",
        "summary": "Its 5' LTR initiates both canonical spliced ERV3-1 env transcripts and abundant readthrough/spliced chimeric transcripts (ERV3-1–ZNF117) extending downstream into ZNF117 coding exons.",
        "cites": [
            ["Kato et al. 1990 (Mol Cell Biol)", "10.1128/mcb.10.8.4401-4405.1990"],
            ["Bustamante Rivera et al. 2018 (Front Microbiol)", "10.3389/fmicb.2017.02691"],
        ],
    },
    "CURATED_ERVK3-1": {
        "cls": "MIXED_LTR_HOST",
        "partner": "Upstream ZNF8 forming readthrough ZNF8-ERVK3-1 + proviral HML-6 LTR",
        "tfs": "19q13.43 KRAB-ZNF cluster; broadly expressed across normal tissues and tumors",
        "summary": "HML-6 provirus immediately downstream of ZNF8 on 19q13.43; expressed both through annotated ZNF8-ERVK3-1 host readthrough splicing and proviral transcripts retaining an HML-6 Rec domain.",
        "cites": [["Pisano et al. 2019 (J Virol)", "10.1128/JVI.00110-19"]],
    },
    "CURATED_ERVMER34-1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native MER34-family 5' LTR (intergenic HEMO provirus)",
        "tfs": "Pluripotent stem cells (hESC/iPSC), placental syncytiotrophoblast, ovarian/solid tumors",
        "summary": "Ancestral simian MER34 provirus transcribed from its native 5' LTR in stem cells, placenta, and tumors to produce the cleaved blood-shed envelope protein HEMO.",
        "cites": [["Heidmann et al. 2017 (PNAS)", "10.1073/pnas.1702204114"]],
    },
    "CURATED_ERVH48-1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR promoter + downstream ERV internal enhancer (EIE)",
        "tfs": "HIF-1alpha/HIF-2alpha (hypoxia), DNA methylation; preimplantation embryo & cytotrophoblasts",
        "summary": "Suppressyn (SUPYN) is driven in early embryo and placental cytotrophoblasts by its native 5' LTR cooperating with a downstream internal viral enhancer (EIE) and regulated by hypoxia and DNA methylation.",
        "cites": [
            ["Sugimoto et al. 2013 (Sci Rep)", "10.1038/srep01462"],
            ["Frank et al. 2022 (Science)", "10.1126/science.abq7871"],
        ],
    },
    "CURATED_ERVV-1": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native ERV-V 5' LTR in 19q13.41 tandem cluster",
        "tfs": "Placenta-specific trophoblast expression",
        "summary": "Tandem primate HERV-V envelope locus driven specifically in placental trophoblasts from its native retroviral 5' LTR promoter.",
        "cites": [
            ["Blaise et al. 2005 (Retrovirology)", "10.1186/1742-4690-2-19"],
            ["Esnault et al. 2013 (PLoS Genet)", "10.1371/journal.pgen.1003400"],
        ],
    },
    "CURATED_ERVV-2": {
        "cls": "5LTR_DRIVEN",
        "partner": "Native ERV-V 5' LTR in 19q13.41 tandem cluster",
        "tfs": "Placenta-specific trophoblast expression",
        "summary": "Tandem primate HERV-V envelope locus driven specifically in placental trophoblasts from its native retroviral 5' LTR promoter.",
        "cites": [
            ["Blaise et al. 2005 (Retrovirology)", "10.1186/1742-4690-2-19"],
            ["Esnault et al. 2013 (PLoS Genet)", "10.1371/journal.pgen.1003400"],
        ],
    },
    "CURATED_ERVS71-1": {
        "cls": "5LTR_DRIVEN",
        "partner": "HERV-T provirus (hsaHTenv) integrated inside HERVIP10FH on 19p12",
        "tfs": "Hominid-exapted Env restricting HERV-T via MCT-1 receptor depletion",
        "summary": "Conserved HERV-T proviral env gene (hsaHTenv) on 19p12 exapted in hominids to express a receptor-blocking envelope protein.",
        "cites": [["Blanco-Melo et al. 2017 (eLife)", "10.7554/eLife.22519"]],
    },
    "COORD::ERVE4_6q15": {
        "coord": ("chr6", 89368000, 89384000),
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR containing a functional Hypoxia Response Element (HRE)",
        "tfs": "HIF-2alpha (VHL-loss ccRCC / KIRC) + 5' LTR CpG hypomethylation",
        "summary": "CT-RCC HERV-E provirus on 6q15: VHL loss in clear cell renal cell carcinoma (KIRC) stabilizes HIF-2alpha, which binds an HRE in the hypomethylated 5' LTR to drive tumor-restricted spliced env transcripts.",
        "cites": [
            ["Cherkasova et al. 2011 (Oncogene)", "10.1038/onc.2011.179"],
            ["Cherkasova et al. 2016 (Cancer Res)", "10.1158/0008-5472.CAN-15-3139"],
        ],
    },
    "COORD::ESRG_3p14.3": {
        "coord": ("chr3", 54630000, 54659000),
        "cls": "5LTR_DRIVEN",
        "partner": "Native 5' LTR7 (provides TSS and exon 1 of pluripotency lncRNA ESRG)",
        "tfs": "OCT4 (POU5F1), NANOG, KLF4, LBP9 (TFCP2L1); naive pluripotency / hESCs",
        "summary": "Landmark HERV-H / LTR7 locus (ESRG) initiating directly within its 5' LTR7 under OCT4/KLF4/LBP9 control to maintain human pluripotent stem cell identity.",
        "cites": [
            ["Wang et al. 2014 (Nature)", "10.1038/nature13804"],
            ["Lu et al. 2014 (NSMB)", "10.1038/nsmb.2799"],
        ],
    },
    "COORD::HERVK_C4": {
        "coord": ("chr6", 31980000, 32037000),
        "fam_want": "HML-10",
        "cls": "HOST_READTHROUGH",
        "partner": "Complement C4A / C4B intron 9 (antisense HML-10 provirus; 3' LTR also shows promoter activity)",
        "tfs": "Hepatic/immune complement C4 transcription (MHC class III RCCX module)",
        "summary": "6.4 kb HML-10 provirus (HERV-K(C4)) inserted antisense in intron 9 of C4A/C4B; host C4 transcription generates antisense proviral RNA while the 3' LTR shows independent promoter activity.",
        "cites": [
            ["Schneider et al. 2001 (Immunogenetics)", "10.1007/s002510000288"],
            ["Mack et al. 2004 (Immunogenetics)", "10.1007/s00251-004-0705-y"],
        ],
    },
}

# ---------------------------------------------------------------------
# 3. Load Pax empirical datasets + local GENCODE v50 tx_models & TPM
# ---------------------------------------------------------------------
jg = json.loads(gzip.decompress((MECH_DIR / "provirus_junc_cage_gencode.json.gz").read_bytes()))
rm = json.loads(gzip.decompress((MECH_DIR / "rm_ltr_flags.json.gz").read_bytes()))
bw = {}
for p in sorted((MECH_DIR / "bw6win").glob("*.json.gz")):
    d = json.loads(gzip.decompress(p.read_bytes()))
    bw[d["group"]] = d["means"]

# Load exact GENCODE v50 gene spans per chromosome directly from GENCODE v50 GTF (takes ~1.5s)
genes_by_chr = defaultdict(list)
GENCODE_GTF = Path("/Users/Daniel/Documents/HML-2 manuscript work/HML2_ProjectResources/data/ref/gencode/v50/gencode.v50.primary_assembly.annotation.gtf.gz")
if GENCODE_GTF.exists():
    re_gn = re.compile(r'gene_name "([^"]+)"')
    re_gt = re.compile(r'gene_type "([^"]+)"')
    with gzip.open(GENCODE_GTF, "rt") as f:
        for ln in f:
            if not ln or ln[0] == "#":
                continue
            p = ln.split("\t", 9)
            if len(p) < 9 or p[2] != "gene":
                continue
            c, gs, ge, gst, attr = p[0], int(p[3]), int(p[4]), p[6], p[8]
            m1 = re_gn.search(attr)
            m2 = re_gt.search(attr)
            sym = m1.group(1) if m1 else ""
            bt = m2.group(1) if m2 else "gene"
            if sym:
                genes_by_chr[c].append([gs, ge, gst, sym, bt])
    for c in genes_by_chr:
        genes_by_chr[c].sort(key=lambda x: x[0])
print(f"Loaded GENCODE v50 gene spans from GTF: {sum(len(v) for v in genes_by_chr.values())}")

g_starts = {c: [x[0] for x in arr] for c, arr in genes_by_chr.items()}

def find_host_gene(c, s, e, st):
    arr = genes_by_chr.get(c)
    if not arr: return None
    sts = g_starts[c]
    i0 = bisect.bisect_left(sts, s - 2_500_000)
    hits = []
    for i in range(max(0, i0), len(arr)):
        gs, ge, gst, sym, bt = arr[i]
        if gs > e: break
        if ge >= s and gs <= e:
            # Skip self-annotated ERV genes matching the provirus span itself
            if abs(gs - s) < 1500 and abs(ge - e) < 1500 and re.match(r"^(ERV|HERV|ENSG0000)", sym):
                continue
            ov = min(ge, e) - max(gs, s)
            if ov <= 0: continue
            is_pc = ("protein" in str(bt).lower())
            # Prefer protein_coding spanning host gene, then longest overlapping gene
            hits.append((1 if is_pc else 0, 1 if (gs <= s and ge >= e) else 0, ov, sym, bt, "sense" if gst == st else "antisense"))
    if not hits: return None
    hits.sort(reverse=True)
    _, full_in, _, sym, bt, orient = hits[0]
    return {"gene": sym, "bt": bt, "orient": orient, "in_intron": bool(full_in)}

# Load HML-2 111-group max TPM + Fiber-seq FIRE for extra signal
h111 = json.loads(gzip.decompress((PAN_DATA / "expr/hml2_1259_full_111grp.json.gz").read_bytes()))
h111_by_chr = defaultdict(list)
for loc in h111["loci"]:
    med = loc.get("med") or []
    mx = max(med) if med else 0.0
    h111_by_chr[loc["chrom"]].append((loc["start"], loc["end"], mx, loc.get("tier", "")))

def max_hml2_tpm(c, s, e):
    best = (0.0, "")
    for a, b, mx, tr in h111_by_chr.get(c, ()):
        if b >= s and a <= e and mx > best[0]:
            best = (mx, tr)
    return best

# Also load te_loci / hml2 to get exact canonical names and Fiber-seq / cCRE
hml2_raw = {r["id"]: r for r in json.loads((PAN_DATA / "hml2_322.json").read_text())}
te_raw = {r["id"]: r for r in json.loads(gzip.decompress((PAN_DATA / "te_loci.json.gz").read_bytes()))}

# Helper to check if a junction pte is same-family internal HERV (fixes sub-span artifacts like 22q11.23)
def clean_junc_route(j, fam, sub, s, e):
    rt = j["route"]
    if rt == "UPSTREAM_TE_LTR_SPLICE_IN":
        pte = (j.get("pte") or "").upper()
        # If donor is same-family internal (e.g. HERVK-int inside an HML-2 provirus within 6 kb), it's internal!
        if ("HERVK-INT" in pte and ("HML-2" in sub or "HERV-K" in fam)) or (sub and sub.upper() in pte and j["len"] < 7500):
            if abs(j["s"] - s) < 7000 and abs(j["e"] - e) < 7000:
                return "INTERNAL_VIRAL_SPLICE"
    return rt

# ---------------------------------------------------------------------
# 4. Classify EVERY GRCh38 HERV provirus (2,818 loci!)
# ---------------------------------------------------------------------
out_loci = {}
cls_ctr = Counter()
lit_matched = 0
burn_matched = 0

for pid, d in jg.items():
    idx = d["idx"]
    c, s, e, st = d["c"], d["s"], d["e"], d["st"]
    fam, sub, loc_nm = d["fam"], d["sub"], d["loc"]
    rflag = rm.get(pid, {})
    has_l5 = rflag.get("l5")
    has_l3 = rflag.get("l3")
    rm_st = rflag.get("st") or ""

    # Best empirical 6-window BigWig profile across all 24 GTEx + TCGA cohorts
    best_g, best_w = None, [0.0] * 6
    best_gtex_g, best_gtex_w = None, [0.0] * 6
    best_tcga_g, best_tcga_w = None, [0.0] * 6
    for g, mat in bw.items():
        w = mat[idx]
        sig = max(w[3], w[2] * 0.8)  # body or 5'LTR
        if sig > max(best_w[3], best_w[2] * 0.8):
            best_g, best_w = g, w
        if g.startswith("GTEX::") and sig > max(best_gtex_w[3], best_gtex_w[2] * 0.8):
            best_gtex_g, best_gtex_w = g, w
        if g.startswith("TCGA_TUM::") and sig > max(best_tcga_w[3], best_tcga_w[2] * 0.8):
            best_tcga_g, best_tcga_w = g, w

    up2, up1, ltr5, body, ltr3, dn1 = best_w
    step5 = round(body / max(up1, 0.05), 2)
    step5_ltr = round(max(body, ltr5) / max(up1, 0.05), 2)
    dn3_ratio = round(dn1 / max(body, 0.05), 2)

    # Host gene overlap from GENCODE v50
    host = find_host_gene(c, s, e, st)

    # Clean & summarize empirical recount3 junctions
    juncs_clean = []
    up_host_n, up_te_n, int_n, dn_out_n, as_n = 0, 0, 0, 0, 0
    for j in d.get("juncs", []):
        rt = clean_junc_route(j, fam, sub, s, e)
        jj = dict(j, route=rt)
        juncs_clean.append(jj)
        if rt == "UPSTREAM_HOST_SPLICE_IN": up_host_n += j["tot"]
        elif rt == "UPSTREAM_TE_LTR_SPLICE_IN": up_te_n += j["tot"]
        elif rt == "INTERNAL_VIRAL_SPLICE": int_n += j["tot"]
        elif rt == "DOWNSTREAM_SPLICE_OUT": dn_out_n += j["tot"]
        elif rt == "ANTISENSE_SPLICE": as_n += j["tot"]

    # GENCODE v50 TSS & exonization flags
    gc_roles = d.get("gc50_roles", [])
    has_5ltr_tss = any(g["tss"] and g["orient"] == "sense" and g["reg"] == "ltr5" for g in gc_roles)
    has_3ltr_tss = any(g["tss"] and g["reg"] == "ltr3" for g in gc_roles)
    has_sense_exon = any(g["orient"] == "sense" for g in gc_roles)
    ccre = d.get("ccre") or ""
    has_pls = "PLS" in ccre or "pELS" in ccre

    # Match Burn et al. 2022 Table S1 (HML-2 only — by canonical name OR GRCh38 coordinate overlap!)
    is_hml2 = (pid in hml2_raw) or (d["kind"] == "hml2")
    hml2_loc_str = (hml2_raw[pid].get("loc") if pid in hml2_raw else None) or loc_nm
    short_hml2 = re.sub(r"^HML-2[_\s]+", "", str(hml2_loc_str)).replace("_new", "").strip()
    burn = None
    if is_hml2:
        burn = burn_by_name.get(short_hml2) or burn_by_name.get(short_hml2 + "a") or burn_by_name.get(short_hml2.rstrip("ab"))
        if not burn:
            for bv in burn_by_name.values():
                if bv["chr"] == c and bv["s"] > 0 and e >= bv["s"] - 1500 and s <= bv["e"] + 1500:
                    burn = bv
                    break
    if burn:
        burn_matched += 1

    # Match peer-reviewed literature table (by canonical HML-2 name, Burn name, ID, or GRCh38 coords!)
    lit = None
    if is_hml2:
        lit = LIT_CURATED.get(short_hml2) or (LIT_CURATED.get(burn["name"].rstrip("a") if burn["name"] == "7p22.1a" else burn["name"]) if burn else None)
    if not lit:
        lit = LIT_CURATED.get(pid)
    if not lit:
        for lk, lv in LIT_CURATED.items():
            if lk.startswith("COORD::"):
                cc, cs, ce = lv["coord"]
                if c == cc and e >= cs and s <= ce:
                    fw = lv.get("fam_want")
                    if not fw or fw in fam or fw in sub:
                        lit = lv
                        break
    if lit:
        lit_matched += 1

    # Empirical mechanism classifier
    h_tpm, h_tier = max_hml2_tpm(c, s, e) if is_hml2 else (0.0, "")
    active_cov = (body >= 0.4 or ltr5 >= 0.6 or h_tpm >= 0.15 or (up_host_n + up_te_n + int_n + dn_out_n) >= 5)

    has_strong_up_junc = (up_host_n + up_te_n) >= 15
    has_sharp_5ltr = (step5_ltr >= 2.5 and max(body, ltr5) >= 0.8 and (has_l5 is not False)) or (has_5ltr_tss and max(body, ltr5) >= 0.4)
    has_readthrough_cov = (body >= 0.5 and up1 >= 0.45 * body and step5_ltr < 2.2)

    if not active_cov and not burn and not lit:
        emp_cls = "SILENT_LOW"
    elif has_strong_up_junc and has_sharp_5ltr:
        emp_cls = "MIXED_LTR_HOST"
    elif has_strong_up_junc:
        emp_cls = "CHIMERIC_UPSTREAM"
    elif has_sharp_5ltr and not has_readthrough_cov:
        emp_cls = "5LTR_DRIVEN"
    elif (has_3ltr_tss or (dn3_ratio >= 2.0 and ltr3 >= 2.5 * max(ltr5, 0.2) and body >= 0.5)) and not has_sharp_5ltr:
        emp_cls = "BIDIRECTIONAL_3LTR"
    elif has_readthrough_cov and host:
        emp_cls = "HOST_READTHROUGH"
    elif has_readthrough_cov and has_l5 is False:
        emp_cls = "HOST_READTHROUGH"
    elif (int_n >= 10 or dn_out_n >= 15) and has_l5 is not False and step5_ltr >= 1.5:
        emp_cls = "5LTR_DRIVEN"
    elif as_n >= 15 and (int_n + up_host_n + up_te_n) < 5:
        emp_cls = "BIDIRECTIONAL_3LTR"
    elif host and (body >= 0.4 or has_sense_exon):
        emp_cls = "HOST_READTHROUGH"
    elif body >= 0.4 and has_l5:
        emp_cls = "5LTR_DRIVEN"
    elif active_cov:
        emp_cls = "HOST_READTHROUGH" if has_l5 is False else "MIXED_LTR_HOST"
    else:
        emp_cls = "SILENT_LOW"

    # Reconcile with curated literature & Burn et al. 2022 where directly documented
    final_cls = emp_cls
    if lit:
        final_cls = lit["cls"]
    elif burn:
        bm = burn["mode"].lower()
        if "ltr" in bm:
            final_cls = "MIXED_LTR_HOST" if has_strong_up_junc else "5LTR_DRIVEN"
        elif "readthrough" in bm:
            final_cls = "CHIMERIC_UPSTREAM" if has_strong_up_junc else "HOST_READTHROUGH"
        elif "uncertain" in bm:
            final_cls = "MIXED_LTR_HOST" if (host or has_strong_up_junc) else emp_cls

    cls_ctr[final_cls] += 1

    # Build concise, plain-English empirical evidence summary
    ev_bits = []
    if has_l5 is True and has_l3 is True: ev_bits.append("2-LTR provirus")
    elif has_l5 is True: ev_bits.append("5' LTR intact (3' truncated)")
    elif has_l3 is True: ev_bits.append("lacks 5' LTR (3' LTR only)")
    elif has_l5 is False: ev_bits.append("internal only (no intact LTRs)")

    if host:
        ev_bits.append(f"{host['orient']} inside {host['gene']} ({host['bt'].replace('_', ' ')})")
    else:
        ev_bits.append("intergenic")

    if best_g and max(body, ltr5) >= 0.25:
        bg_lbl = best_g.replace("GTEX::", "GTEx ").replace("TCGA_TUM::", "TCGA ")
        ev_bits.append(f"peak RNA in {bg_lbl} (body/up1kb = {step5:.1f}x)")
    if up_host_n + up_te_n >= 3:
        ev_bits.append(f"{up_host_n + up_te_n:,} upstream-to-provirus splice samples")
    if int_n >= 3:
        ev_bits.append(f"{int_n:,} internal viral splice samples")
    if dn_out_n >= 3:
        ev_bits.append(f"{dn_out_n:,} downstream splice-out samples")
    if has_5ltr_tss:
        ev_bits.append("GENCODE v50 5' LTR TSS")
    if has_pls:
        ev_bits.append(f"ENCODE {ccre.split(';')[0].strip()}")

    # Keep top 5 junctions compactly
    top_j = []
    for j in sorted(juncs_clean, key=lambda x: -x["tot"])[:5]:
        top_j.append({
            "rt": j["route"], "coord": f"{c}:{j['s']:,}-{j['e']:,}({j['st']})",
            "pg": j["pg"], "pte": j["pte"], "tot": j["tot"],
            "tum": j["tum"], "top_c": j["top_c"], "som": j["som"],
            "top_s": j["top_s"], "tes": j["tes"], "tx": j["tx"],
        })

    rec_out = {
        "cls": final_cls,
        "emp": emp_cls,
        "l5": has_l5, "l3": has_l3,
        "host": host,
        "bg": best_g if max(body, ltr5) >= 0.15 else None,
        "w6": [round(v, 2) for v in best_w] if max(best_w) >= 0.1 else None,
        "step5": step5 if max(body, ltr5) >= 0.15 else None,
        "ev": "; ".join(ev_bits),
    }
    if top_j:
        rec_out["juncs"] = top_j
    if gc_roles:
        rec_out["gc50"] = gc_roles[:4]
    if burn:
        rec_out["burn"] = {
            "mode": burn["mode"], "n_tis": burn["n_tis"],
            "top_tis": burn["top_tis"], "full5": burn["full5"], "host": burn["host"],
        }
    if lit:
        rec_out["lit"] = {
            "partner": lit["partner"], "tfs": lit["tfs"],
            "summary": lit["summary"], "cites": lit["cites"],
        }

    out_loci[pid] = rec_out

print("Mechanism classification across all 2,818 GRCh38 HERV proviruses:", dict(cls_ctr))
print(f"Matched Burn et al. 2022 Table S1: {burn_matched} | Peer-reviewed curated literature: {lit_matched}")
hml2_cls = Counter(out_loci[pid]["cls"] for pid in out_loci if pid in hml2_raw)
print(f"HML-2 provirus (n={sum(hml2_cls.values())}) breakdown:", dict(hml2_cls))

payload = {
    "_meta": {
        "build_date": "2026-12-27",
        "n_proviruses": len(out_loci),
        "n_hml2": sum(1 for pid in out_loci if pid in hml2_raw),
        "n_non_hml2": sum(1 for pid in out_loci if pid not in hml2_raw),
        "n_lit_curated": lit_matched,
        "n_burn2022": burn_matched,
        "counts_by_class": dict(cls_ctr),
        "cohorts_bw6": len(bw),
        "n_samples_junctions": 28858,
    },
    "loci": out_loci,
}

out_p = PAN_DATA / "provirus_expr_mech.json.gz"
with gzip.open(out_p, "wt", compresslevel=9) as f:
    json.dump(payload, f, separators=(",", ":"))
print(f"Wrote {out_p} ({out_p.stat().st_size / 1024:.1f} KB gzipped)")
