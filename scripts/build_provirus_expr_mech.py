#!/usr/bin/env python3
"""
Build docs/data/provirus_expr_mech.json.gz: comprehensive empirical + literature
expression mechanism, host-gene exonization (strictly separating genuine host
exonization from self-annotated TE/provirus transcripts), and healthy-vs-cancer
context-switching profiles across ALL 9,941 GRCh38 catalog TEs:
  - HML-2 proviruses, fragments, and solo-LTRs (hml2_322.json)
  - Non-HML-2 HERV proviruses, fragments, solo-LTRs, and LINE-1s (te_loci.json.gz)
  - Reference polymorphic Alu, SVA, and LINE-1 MEIs (mei_alu_sva.json.gz)
  - Polymorphic solo-LTRs (sololtr_217.json)
  - GRCh38 tandem HERV arrays (tandem_754hap_locus_summary.json.gz)

Combines 6 independent evidence layers:
  1. GENCODE v50 full transcript-level exonization audit (strictly separating
     host protein-coding exonization, host lncRNA/pseudogene exonization, and
     self-annotated TE/provirus transcripts)
  2. 28,858-sample recount3 GTEx v8 + TCGA splice junctions & paired cassette
     exons (comparing healthy somatic vs testis/pituitary vs specific cancers)
  3. 24-cohort recount3 directional 6-window BigWig RNA-seq profiles across all
     2,767 GRCh38 HERV proviruses (comparing healthy somatic vs testis/pituitary
     vs 12 TCGA cancers)
  4. 111-group recount3 GTEx v8 + TCGA TPM atlas
  5. RepeatMasker 4.2.4 5'/3' LTR architecture
  6. Burn et al. 2022 (PLOS Biology) Table S1 + curated peer-reviewed literature
     mechanisms with verified DOIs
"""
import csv, gzip, json, re, zipfile
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

PAN_DATA = Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data")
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
# 2. Verified peer-reviewed literature mechanism table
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
        "partner": "Upstream solo LTR5Hs (551 bp upstream of proviral 5' LTR5B); sense overlap with self-annotated prostate lncRNA PCAT14",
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
        "summary": "Its human-specific 5' LTR5Hs functions both as an autonomous sense promoter in germ-cell tumors (Tera-1, NCCIT, TGCT) and as a SOX2-dependent, methylation-regulated bidirectional enhancer for the divergently oriented PRODH gene in human brain.",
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
        "partner": "Lacks functional 5' LTR; overlaps pericentromeric self-annotated lncRNA ERVK-28",
        "tfs": "Cancer/teratocarcinoma lines via external upstream initiation",
        "summary": "Pericentromeric provirus lacking an intact 5' LTR; transcripts observed in germ-cell and cancer cell lines depend on external upstream transcriptional initiation.",
        "cites": [
            ["Tönjes et al. 1999 (J Virol)", "10.1128/JVI.73.11.9187-9195.1999"],
            ["Bhardwaj et al. 2015 (Viruses)", "10.3390/v7030939"],
        ],
    },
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
    "COORD::ERVK3-1": {
        "coord": ("chr19", 58304000, 58317000),
        "cls": "MIXED_LTR_HOST",
        "partner": "Upstream ZNF8 forming readthrough ZNF8-ERVK3-1 + proviral HML-6 LTR",
        "tfs": "19q13.43 KRAB-ZNF cluster; broadly expressed across normal tissues and tumors",
        "summary": "HML-6 provirus immediately downstream of ZNF8 on 19q13.43 (ERVK3-1); expressed both through annotated ZNF8-ERVK3-1 host readthrough splicing and proviral transcripts retaining an HML-6 Rec domain.",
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
        "partner": "Native 5' LTR7 (provides TSS and exon 1 of self-annotated pluripotency lncRNA ESRG)",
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
# 3. Load all empirical datasets (9,941 GRCh38 TEs + 2,767 provirus bw6)
# ---------------------------------------------------------------------
targets = []
with open(MECH_DIR / "all_grch38_te_targets.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        r["s"], r["e"] = int(r["s"]), int(r["e"])
        targets.append(r)

loc_raw = json.loads(gzip.decompress((MECH_DIR / "local_gc50_and_tpm_9676.json.gz").read_bytes()))
gc50_all = loc_raw["gc50"]
tpm_all = loc_raw["tpm"]
ov_rep_all = loc_raw.get("ov_rep") or {}

pax_raw = json.loads(gzip.decompress((MECH_DIR / "all_9676_te_juncs_cass_rm.json.gz").read_bytes()))
juncs_all = pax_raw["juncs"]
cass_all = pax_raw["cass"]
rm_all = pax_raw["rm"]

prov_jg = json.loads(gzip.decompress((MECH_DIR / "provirus_junc_cage_gencode.json.gz").read_bytes()))
prov_rm = json.loads(gzip.decompress((MECH_DIR / "rm_ltr_flags.json.gz").read_bytes()))
bw = {}
for p in sorted((MECH_DIR / "bw6win").glob("*.json.gz")):
    d = json.loads(gzip.decompress(p.read_bytes()))
    bw[d["group"]] = d["means"]

SOM_GROUPS = [g for g in bw if g.startswith("GTEX::") and not any(k in g for k in ("Testis", "Pituitary"))]
GERM_GROUPS = [g for g in bw if g.startswith("GTEX::") and any(k in g for k in ("Testis", "Pituitary"))]
CANCER_GROUPS = [g for g in bw if g.startswith("TCGA_TUM::")]

hml2_raw = {r["id"]: r for r in json.loads((PAN_DATA / "hml2_322.json").read_text())}
te_raw = {r["id"]: r for r in json.loads(gzip.decompress((PAN_DATA / "te_loci.json.gz").read_bytes()))}

# Also index provirus bw6 by coordinate for tandem_herv arrays that overlap a profiled provirus
prov_by_chr = defaultdict(list)
for pid, pd in prov_jg.items():
    prov_by_chr[pd["c"]].append((pd["s"], pd["e"], pid, pd["idx"]))

def classify_w6(w, has_l5):
    up2, up1, l5, body, l3, dn1 = w
    sig = max(body, l5 * 0.85)
    if sig < 0.35:
        return "SILENT", round(sig, 2), 0.0
    step5 = min(99.9, max(body, l5) / max(up1, 0.05))
    if step5 >= 2.5 and sig >= 0.6 and (has_l5 is not False):
        return "5LTR", round(sig, 2), round(step5, 1)
    if body >= 0.4 and up1 >= 0.45 * body and step5 < 2.2:
        return "READTHROUGH", round(sig, 2), round(step5, 1)
    if dn1 >= 2.0 * max(body, 0.1) and l3 >= 2.2 * max(l5, 0.2):
        return "3LTR", round(sig, 2), round(step5, 1)
    return "ACTIVE_MIX", round(sig, 2), round(step5, 1)

def clean_junc_route(j, fam, sub, s, e):
    rt = j["rt"]
    if rt == "UPSTREAM_TE_LTR_SPLICE_IN":
        pte = (j.get("pte") or "").upper()
        jlen = abs(j["e"] - j["s"])
        if ("HERVK-INT" in pte and ("HML-2" in sub or "HERV-K" in fam)) or (sub and len(sub) >= 4 and sub.upper() in pte and jlen < 7500):
            if abs(j["s"] - s) < 7000 and abs(j["e"] - e) < 7000:
                return "INTERNAL_SPLICE"
    return rt

def short_cohort_lbl(g):
    if not g: return ""
    if g.startswith("TCGA_TUM::"): return g[10:]
    return g.replace("GTEX::", "").replace(" (Lower leg)", "").replace(" (Suprapubic)", "")

def fmt_j_route(rt):
    return {
        "UPSTREAM_HOST_SPLICE_IN": "upstream host splice",
        "UPSTREAM_TE_LTR_SPLICE_IN": "upstream TE/LTR splice",
        "INTERNAL_SPLICE": "internal splice",
        "DOWNSTREAM_SPLICE_OUT": "downstream splice-out",
        "ANTISENSE_SPLICE": "antisense splice",
    }.get(rt, rt.lower().replace("_", " "))

# ---------------------------------------------------------------------
# 4. Classify EVERY GRCh38 TE (9,941 loci!)
# ---------------------------------------------------------------------
out_loci = {}
cls_ctr = Counter()
ex_ctr = Counter()
sw_ctr = Counter()
lit_matched = 0
burn_matched = 0

for t in targets:
    tid = t["id"]
    kind = t["kind"]
    c, s, e, st = t["c"], t["s"], t["e"], t["st"]
    fam, sub, loc_nm = t["fam"], t["sub"], t["loc"]

    # GENCODE v50 host vs self-annotated breakdown
    gc = gc50_all.get(tid, {"pc": [], "nc": [], "self": [], "host": None})
    host_pc = gc.get("pc") or []
    host_nc = gc.get("nc") or []
    self_tx = gc.get("self") or []
    host = gc.get("host")

    # 111-group recount3 TPM (identity-bound parent feature + separate overlapping nested repeats)
    tpm = tpm_all.get(tid)  # {fid, fname, fc, fs, fe, ffam, unit, tum, tc, som, ts, tes, pit, tier}
    ov_rep = ov_rep_all.get(tid) or []

    # RM LTR architecture (ONLY for actual proviruses / >=2.2 kb HERV spans; NEVER falsely call a <2.2 kb solo-LTR a 2-LTR provirus!)
    rflag = prov_rm.get(tid) or rm_all.get(tid) or {}
    is_solo_ltr = (
        kind == "sololtr"
        or tid.startswith("POLYLTR_")
        or (hml2_raw.get(tid, {}).get("et") in ("solo_ltr", "HML2_SOLO_LTR"))
        or ((e - s) < 2200)
    )
    has_l5 = None if is_solo_ltr else rflag.get("l5")
    has_l3 = None if is_solo_ltr else rflag.get("l3")

    # Provirus 24-cohort BigWig index (direct or overlapping provirus for tandem arrays)
    pinfo = prov_jg.get(tid)
    pidx = pinfo["idx"] if pinfo else None
    if pidx is None and kind == "tandem_herv":
        best_ov = 0
        for ps, pe, ppid, pi in prov_by_chr.get(c, ()):
            ov = min(e, pe) - max(s, ps)
            if ov > best_ov:
                best_ov = ov; pidx = pi; pinfo = prov_jg[ppid]

    # Empirical recount3 splice junctions + paired cassette exons
    raw_j = juncs_all.get(tid) or []
    juncs_clean = []
    up_host_n, up_te_n, int_n, dn_out_n, as_n = 0, 0, 0, 0, 0
    tot_j_samples = 0
    for j in raw_j:
        rt = clean_junc_route(j, fam, sub, s, e)
        jj = dict(j, rt=rt)
        juncs_clean.append(jj)
        tot_j_samples += j["tot"]
        if rt == "UPSTREAM_HOST_SPLICE_IN": up_host_n += j["tot"]
        elif rt == "UPSTREAM_TE_LTR_SPLICE_IN": up_te_n += j["tot"]
        elif rt == "INTERNAL_SPLICE": int_n += j["tot"]
        elif rt == "DOWNSTREAM_SPLICE_OUT": dn_out_n += j["tot"]
        elif rt == "ANTISENSE_SPLICE": as_n += j["tot"]
    raw_cass_in = cass_all.get(tid) or []
    cass_dedup = {}
    for ce in raw_cass_in:
        ck = (ce["s"], ce["e"], ce["st"])
        prev = cass_dedup.get(ck)
        if prev is None or (ce["tum"] + ce["som"]) > (prev["tum"] + prev["som"]):
            bp = max(0, ce["e"] - ce["s"])
            cass_dedup[ck] = {
                "s": ce["s"], "e": ce["e"], "st": ce["st"], "bp": bp,
                "inf": (bp > 0 and bp % 3 == 0), "g": ce.get("g") or "",
                "tum": ce["tum"], "som": ce["som"], "tc": ce.get("tc") or "",
                "tier": ce.get("tier") or "",
            }
    raw_cass = sorted(cass_dedup.values(), key=lambda x: -(x["tum"] + x["som"]))

    # -----------------------------------------------------------------
    # A. Strict Host-Gene Exonization Status (NEVER counts self_tx!)
    # -----------------------------------------------------------------
    has_emp_splice = (tot_j_samples >= 3) or (len(raw_cass) > 0)
    if host_pc and host_nc:
        ex_st = "HOST_BOTH"
    elif host_pc:
        ex_st = "HOST_PC"
    elif host_nc:
        ex_st = "HOST_LNCRNA"
    elif self_tx:
        ex_st = "SELF_ONLY"
    elif has_emp_splice:
        ex_st = "NOVEL_SPLICE"
    else:
        ex_st = "NEVER_EXON"
    ex_ctr[ex_st] += 1

    # -----------------------------------------------------------------
    # B. Match Burn et al. 2022 & Peer-reviewed Curated Literature
    # -----------------------------------------------------------------
    is_hml2 = (tid in hml2_raw) or (kind == "hml2")
    hml2_loc_str = (hml2_raw[tid].get("loc") if tid in hml2_raw else None) or loc_nm
    short_hml2 = re.sub(r"^HML-2[_\s]+", "", str(hml2_loc_str)).replace("_new", "").strip()
    is_hml2_prov = is_hml2 and (pinfo is not None or (hml2_raw.get(tid, {}).get("et") in ("provirus", "HML2_PROVIRUS", "tandem_array")))

    burn = None
    if is_hml2_prov:
        burn = burn_by_name.get(short_hml2) or burn_by_name.get(short_hml2 + "a") or burn_by_name.get(short_hml2.rstrip("ab"))
        if not burn:
            for bv in burn_by_name.values():
                if bv["chr"] == c and bv["s"] > 0 and e >= bv["s"] - 1500 and s <= bv["e"] + 1500:
                    burn = bv
                    break
    if burn:
        burn_matched += 1

    lit = None
    if is_hml2_prov:
        lit = LIT_CURATED.get(short_hml2) or (LIT_CURATED.get(burn["name"].rstrip("a") if burn["name"] == "7p22.1a" else burn["name"]) if burn else None)
    if not lit:
        lit = LIT_CURATED.get(tid)
    if not lit and (pinfo is not None or kind == "tandem_herv"):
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

    # -----------------------------------------------------------------
    # C. 24-Cohort BigWig Directional Context Analysis (for Proviruses)
    # -----------------------------------------------------------------
    best_g, best_w = None, [0.0] * 6
    som_g, som_w, som_m, som_sig, som_st = None, [0.0] * 6, "SILENT", 0.0, 0.0
    germ_g, germ_w, germ_m, germ_sig, germ_st = None, [0.0] * 6, "SILENT", 0.0, 0.0
    tum_g, tum_w, tum_m, tum_sig, tum_st = None, [0.0] * 6, "SILENT", 0.0, 0.0
    alt_cancer_bw = None  # detect distinct mechanism across 2 active TCGA cancers

    if pidx is not None:
        def best_in(grps):
            bg, bw6, bsig = None, [0.0] * 6, -1.0
            for g in grps:
                w = bw[g][pidx]
                sig = max(w[3], w[2] * 0.85)
                if sig > bsig:
                    bg, bw6, bsig = g, w, sig
            m, s_val, st_val = classify_w6(bw6, has_l5)
            return bg, bw6, m, s_val, st_val

        som_g, som_w, som_m, som_sig, som_st = best_in(SOM_GROUPS)
        germ_g, germ_w, germ_m, germ_sig, germ_st = best_in(GERM_GROUPS)
        tum_g, tum_w, tum_m, tum_sig, tum_st = best_in(CANCER_GROUPS)

        # Overall peak cohort
        cands = [(som_sig, som_g, som_w), (germ_sig, germ_g, germ_w), (tum_sig, tum_g, tum_w)]
        cands.sort(key=lambda x: -x[0])
        _, best_g, best_w = cands[0]

        # Inter-cancer mechanism divergence (e.g. 5LTR in one cancer vs READTHROUGH in another)
        if tum_sig >= 1.5 and tum_m in ("5LTR", "READTHROUGH"):
            opp_want = "READTHROUGH" if tum_m == "5LTR" else "5LTR"
            best_opp = None
            for cg in CANCER_GROUPS:
                if cg == tum_g: continue
                cw = bw[cg][pidx]
                cm, csig, cst = classify_w6(cw, has_l5)
                if cm == opp_want and csig >= 1.5:
                    if (opp_want == "5LTR" and cst >= 2.8) or (opp_want == "READTHROUGH" and cst < 1.8):
                        if best_opp is None or csig > best_opp[2]:
                            best_opp = (cg, cm, csig, cst)
            if best_opp:
                alt_cancer_bw = best_opp

    up2, up1, ltr5, body, ltr3, dn1 = best_w
    step5 = round(min(99.9, body / max(up1, 0.05)), 1) if max(body, ltr5) >= 0.15 else 0.0
    step5_ltr = round(min(99.9, max(body, ltr5) / max(up1, 0.05)), 1) if max(body, ltr5) >= 0.15 else 0.0
    dn3_ratio = round(min(99.9, dn1 / max(body, 0.05)), 1) if body >= 0.15 else 0.0
    fmt_st = lambda v: ">=100x" if v >= 99.9 else f"{v:.1f}x"

    # -----------------------------------------------------------------
    # D. Cross-Context Switching Detection (Healthy GTEx vs TCGA Cancers)
    # -----------------------------------------------------------------
    sw_code = None
    sw_txt = None
    alt_j_note = None

    # 1. Proviral 6-window BigWig mechanism switches (highest precision!)
    if pidx is not None:
        if som_m == "READTHROUGH" and tum_m == "5LTR" and tum_sig >= 1.0 and tum_st >= 2.8 and som_st < 1.8:
            sw_code = "RT_TO_5LTR"
            sw_txt = f"Readthrough in healthy somatic ({short_cohort_lbl(som_g)}, body/up {fmt_st(som_st)}) switches to 5' LTR-driven activation in {short_cohort_lbl(tum_g)} (body/up {fmt_st(tum_st)})"
        elif som_m == "SILENT" and tum_m == "5LTR" and tum_sig >= 1.0 and tum_sig >= 3.0 * max(som_sig, 0.1):
            sw_code = "SILENT_TO_5LTR"
            sw_txt = f"Silent across healthy somatic GTEx (<= {som_sig:.2f}) -> autonomous 5' LTR promoter activation in {short_cohort_lbl(tum_g)} (cov {tum_sig:.1f}, {fmt_st(tum_st)} step)"
        elif som_m == "5LTR" and tum_m == "READTHROUGH" and tum_sig >= 1.0 and som_sig >= 1.0 and som_st >= 2.8 and tum_st < 1.8:
            sw_code = "5LTR_TO_RT"
            sw_txt = f"5' LTR-driven in healthy {short_cohort_lbl(som_g)} ({fmt_st(som_st)}) -> host/flanking readthrough in {short_cohort_lbl(tum_g)} ({fmt_st(tum_st)})"
        elif som_m == "5LTR" and tum_m == "SILENT" and som_sig >= 1.2 and som_sig >= 3.0 * max(tum_sig, 0.1):
            sw_code = "5LTR_TO_SILENT"
            sw_txt = f"5' LTR-driven in healthy {short_cohort_lbl(som_g)} (cov {som_sig:.1f}) -> silenced across profiled TCGA tumors (<= {tum_sig:.2f})"

    # 2. Splice-form / isoform switching & cancer-specific/enriched splicing (ALL 9,941 TEs!)
    j_cancer_strict = [
        j for j in juncs_clean
        if (j["tum"] >= 10 and j["som"] <= 2 and j["tum"] >= 5 * max(j["som"], 1))
        or (j["tum"] >= 50 and j["tcp"] >= 10.0 and j["tum"] >= 10 * max(j["som"], 1))
    ]
    j_healthy_dom = [j for j in juncs_clean if (j["som"] + j["tes"]) >= 15 and j["tum"] <= 0.4 * (j["som"] + j["tes"])]
    j_som_top = max(juncs_clean, key=lambda j: j["som"]) if juncs_clean else None
    j_tum_top = max(juncs_clean, key=lambda j: j["tum"]) if juncs_clean else None

    # Check if two different splice forms diverge sharply between healthy & cancer OR between two cancers!
    has_splice_switch = False
    if j_cancer_strict and j_healthy_dom:
        jc = max(j_cancer_strict, key=lambda j: j["tum"])
        jh = max(j_healthy_dom, key=lambda j: j["som"] + j["tes"])
        if (jc["s"], jc["e"], jc["st"]) != (jh["s"], jh["e"], jh["st"]):
            has_splice_switch = True
            h_where = (f"testis ({jh['tes']})" if jh["tes"] > jh["som"] else f"{jh['ts'] or 'GTEx somatic'} ({jh['som']})")
            c_where = f"{jc['tc']} ({jc['tcn']} tumors, {jc['tcp']:.1f}%)" if jc["tc"] else f"{jc['tum']} tumors"
            alt_j_note = f"Isoform switch: healthy {h_where} uses {fmt_j_route(jh['rt'])} vs cancer-enriched {fmt_j_route(jc['rt'])} in {c_where} ({jc['som']} healthy som)"
    elif j_som_top and j_tum_top and j_som_top["som"] >= 20 and j_tum_top["tum"] >= 20:
        if (j_som_top["s"], j_som_top["e"]) != (j_tum_top["s"], j_tum_top["e"]) and j_som_top["rt"] != j_tum_top["rt"]:
            # Distinct dominant splice route in healthy somatic vs TCGA tumor!
            r_som_on_tum = j_tum_top["tum"] / max(j_tum_top["som"], 1)
            r_som_on_som = j_som_top["tum"] / max(j_som_top["som"], 1)
            if r_som_on_tum >= 2.5 * max(r_som_on_som, 0.1):
                has_splice_switch = True
                alt_j_note = f"Dominant splice route shifts from {fmt_j_route(j_som_top['rt'])} in healthy {j_som_top['ts'] or 'somatic'} ({j_som_top['som']}) to {fmt_j_route(j_tum_top['rt'])} in {j_tum_top['tc']} ({j_tum_top['tcn']} tumors, {j_tum_top['tcp']:.1f}%)"

    # Also check cancer-vs-cancer distinct splice isoforms (e.g. BRCA vs OV or THYM vs TGCT)
    j_cancer_div = None
    if len(juncs_clean) >= 2:
        by_tc = {}
        for j in juncs_clean:
            if j["tcn"] >= 15 and j["tcp"] >= 5.0 and j["tc"]:
                prev = by_tc.get(j["tc"])
                if prev is None or j["tcp"] > prev["tcp"]:
                    by_tc[j["tc"]] = j
        if len(by_tc) >= 2:
            # Find two cancers whose top junctions differ in splice route!
            tc_list = sorted(by_tc.values(), key=lambda x: -x["tcp"])
            for j2 in tc_list[1:]:
                if j2["rt"] != tc_list[0]["rt"]:
                    j_cancer_div = (tc_list[0], j2)
                    break

    # Cass-exon cancer-specific check
    cass_cancer_strict = [ce for ce in raw_cass if ce["tum"] >= 10 and ce["som"] <= 2]

    if not sw_code:
        if has_splice_switch:
            sw_code = "SPLICE_SWITCH"
            sw_txt = alt_j_note
        elif j_cancer_strict:
            jc = max(j_cancer_strict, key=lambda j: j["tum"])
            sw_code = "CANCER_SPLICE"
            sw_txt = f"Cancer-restricted {fmt_j_route(jc['rt'])} in {jc['tum']:,} TCGA tumors (peak {jc['tc']} {jc['tcp']:.1f}%, {jc['tcn']} cases) vs {jc['som']} healthy somatic GTEx"
        elif cass_cancer_strict:
            ce = max(cass_cancer_strict, key=lambda x: x["tum"])
            sw_code = "CANCER_SPLICE"
            sw_txt = f"Cancer-restricted TE cassette exon ({ce['bp']} bp{', in-frame' if ce['inf'] else ''}) in {ce['tum']:,} tumors (peak {ce['tc']}) vs {ce['som']} healthy somatic"
        elif alt_cancer_bw:
            cg, cm, csig, cst = alt_cancer_bw
            sw_code = "CANCER_DIV"
            sw_txt = f"Cancer-type mechanism divergence: {tum_m} in {short_cohort_lbl(tum_g)} ({tum_st:.1f}x) vs {cm} in {short_cohort_lbl(cg)} ({cst:.1f}x)"
        elif j_cancer_div:
            j1, j2 = j_cancer_div
            sw_code = "CANCER_DIV"
            sw_txt = f"Cancer-specific splice routes: {j1['tc']} ({j1['tcp']:.1f}%) uses {fmt_j_route(j1['rt'])} while {j2['tc']} ({j2['tcp']:.1f}%) uses {fmt_j_route(j2['rt'])}"
        elif tpm and tpm["tum"] >= 0.5 and tpm["som"] < 0.1 and tpm["tum"] >= 5.0 * max(tpm["som"], 0.02):
            sw_code = "CANCER_ACTIVATED"
            sw_txt = f"Cancer-activated expression: {tpm['tc']} median {tpm['tum']:.2f} TPM vs healthy somatic <= {tpm['som']:.2f} TPM"
        elif j_healthy_dom and max(j["som"] for j in j_healthy_dom) >= 40 and max(j["tum"] for j in juncs_clean) <= 2:
            jh = max(j_healthy_dom, key=lambda j: j["som"])
            sw_code = "HEALTHY_ONLY_SPLICE"
            sw_txt = f"Healthy-tissue splicing ({jh['som']:,} GTEx somatic, peak {jh['ts']}) lost/absent in TCGA tumors ({jh['tum']})"

    if sw_code:
        sw_ctr[sw_code] += 1

    # -----------------------------------------------------------------
    # E. Primary Mechanism Class (Unified across all 9,941 GRCh38 TEs)
    # -----------------------------------------------------------------
    gc_roles = pinfo.get("gc50_roles", []) if pinfo else []
    has_5ltr_tss = any(g["tss"] and g["orient"] == "sense" and g["reg"] == "ltr5" for g in gc_roles)
    has_3ltr_tss = any(g["tss"] and g["reg"] == "ltr3" for g in gc_roles)
    ccre = (pinfo.get("ccre") or "") if pinfo else ""
    has_pls = "PLS" in ccre or "pELS" in ccre

    tpm_max = max(tpm["tum"], tpm["som"], tpm["tes"], tpm["pit"]) if tpm else 0.0
    active_cov = (body >= 0.4 or ltr5 >= 0.6 or tpm_max >= 0.15 or tot_j_samples >= 3 or len(raw_cass) > 0)

    has_strong_up_junc = (up_host_n + up_te_n) >= 15
    has_sharp_5ltr = (step5_ltr >= 2.5 and max(body, ltr5) >= 0.8 and (has_l5 is not False)) or (has_5ltr_tss and max(body, ltr5) >= 0.4)
    has_readthrough_cov = (body >= 0.5 and up1 >= 0.45 * body and step5_ltr < 2.2)

    if pidx is not None:
        # Provirus classifier (with directional 6-window BigWigs!)
        if not active_cov and not burn and not lit and ex_st in ("NEVER_EXON", "SELF_ONLY"):
            emp_cls = "SELF_TE_TX" if ex_st == "SELF_ONLY" else "SILENT_NEVER_EXON"
        elif has_strong_up_junc and has_sharp_5ltr:
            emp_cls = "MIXED_LTR_HOST"
        elif has_strong_up_junc:
            emp_cls = "CHIMERIC_UPSTREAM"
        elif has_sharp_5ltr and not has_readthrough_cov:
            emp_cls = "5LTR_DRIVEN"
        elif (has_3ltr_tss or (dn3_ratio >= 2.0 and ltr3 >= 2.5 * max(ltr5, 0.2) and body >= 0.5)) and not has_sharp_5ltr:
            emp_cls = "BIDIRECTIONAL_3LTR"
        elif has_readthrough_cov and (host or has_l5 is False):
            emp_cls = "HOST_READTHROUGH"
        elif ex_st in ("HOST_PC", "HOST_BOTH"):
            emp_cls = "HOST_PC_EXON"
        elif ex_st == "HOST_LNCRNA":
            emp_cls = "HOST_NC_EXON"
        elif (int_n >= 10 or dn_out_n >= 15) and has_l5 is not False and step5_ltr >= 1.5:
            emp_cls = "5LTR_DRIVEN"
        elif as_n >= 15 and (int_n + up_host_n + up_te_n) < 5:
            emp_cls = "BIDIRECTIONAL_3LTR"
        elif host and body >= 0.4:
            emp_cls = "HOST_READTHROUGH"
        elif body >= 0.4 and has_l5:
            emp_cls = "5LTR_DRIVEN"
        elif active_cov:
            emp_cls = "HOST_READTHROUGH" if has_l5 is False else ("SELF_TE_TX" if ex_st == "SELF_ONLY" else "MIXED_LTR_HOST")
        elif ex_st == "SELF_ONLY":
            emp_cls = "SELF_TE_TX"
        else:
            emp_cls = "SILENT_NEVER_EXON"
    else:
        # Fragments, solo-LTRs, LINE-1s, Alus, SVAs, non-provirus tandem HERVs
        if ex_st in ("HOST_PC", "HOST_BOTH"):
            emp_cls = "HOST_PC_EXON"
        elif ex_st == "HOST_LNCRNA":
            emp_cls = "HOST_NC_EXON"
        elif has_strong_up_junc:
            emp_cls = "CHIMERIC_UPSTREAM"
        elif ex_st == "NOVEL_SPLICE" or tot_j_samples >= 3 or len(raw_cass) > 0:
            emp_cls = "NOVEL_SPLICE"
        elif ex_st == "SELF_ONLY":
            emp_cls = "SELF_TE_TX"
        elif tpm_max >= 0.15:
            emp_cls = "HOST_READTHROUGH" if host else "EXPRESSED_OTHER"
        else:
            emp_cls = "SILENT_NEVER_EXON"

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

    # -----------------------------------------------------------------
    # F. Assemble Compact Payload (tiny ~70B for silent/never-exonized TEs!)
    # -----------------------------------------------------------------
    is_quiet = (
        final_cls == "SILENT_NEVER_EXON" and ex_st == "NEVER_EXON"
        and not sw_code and not juncs_clean and not raw_cass
        and not burn and not lit and not self_tx and not ov_rep and tpm_max < 0.15
        and max(best_w) < 0.15
    )

    if is_quiet:
        rec = {"cls": "SILENT_NEVER_EXON", "ex": "NEVER_EXON"}
        if host: rec["host"] = host
        if has_l5 is not None: rec["l5"] = has_l5
        if has_l3 is not None: rec["l3"] = has_l3
        out_loci[tid] = rec
        continue

    # Build concise empirical evidence string
    ev_bits = []
    if is_solo_ltr and ("LTR" in fam.upper() or "LTR" in sub.upper() or "HERV" in fam.upper() or "HML" in fam.upper() or tid.startswith("POLYLTR_")):
        ev_bits.append("solo-LTR")
    elif has_l5 is True and has_l3 is True: ev_bits.append("2-LTR provirus")
    elif has_l5 is True: ev_bits.append("5' LTR intact (3' absent)")
    elif has_l3 is True: ev_bits.append("lacks 5' LTR (3' LTR only)")
    elif has_l5 is False and pidx is not None: ev_bits.append("internal only (no intact LTRs)")

    if host:
        ev_bits.append(f"{host['o']} inside {host['g']} ({host['bt'].replace('_', ' ')})")
    else:
        ev_bits.append("intergenic")

    if best_g and max(body, ltr5) >= 0.25:
        ev_bits.append(f"peak BigWig RNA in {short_cohort_lbl(best_g)} (body/up1kb = {fmt_st(step5)})")
    elif tpm and tpm_max >= 0.15:
        t_bits = []
        if tpm["tum"] >= 0.1: t_bits.append(f"TCGA {tpm['tc']} {tpm['tum']:.2f} TPM")
        if tpm["som"] >= 0.1: t_bits.append(f"GTEx som {tpm['som']:.2f} TPM")
        if tpm["tes"] >= 0.1: t_bits.append(f"Testis {tpm['tes']:.2f} TPM")
        if t_bits: ev_bits.append("recount3 TPM: " + ", ".join(t_bits))

    if up_host_n + up_te_n >= 3:
        ev_bits.append(f"{up_host_n + up_te_n:,} upstream-to-TE splice samples")
    if int_n >= 3:
        ev_bits.append(f"{int_n:,} internal splice samples")
    if dn_out_n >= 3:
        ev_bits.append(f"{dn_out_n:,} downstream splice-out samples")
    if as_n >= 3:
        ev_bits.append(f"{as_n:,} antisense splice samples")
    if raw_cass:
        ev_bits.append(f"{len(raw_cass)} paired cassette exon(s)")
    if has_5ltr_tss:
        ev_bits.append("GENCODE v50 5' LTR TSS")
    if has_pls:
        ev_bits.append(f"ENCODE {ccre.split(';')[0].strip()}")

    # Context breakdown object (Healthy somatic vs Testis/Pituitary vs TCGA cancers)
    ctx = {}
    if pidx is not None or tpm or juncs_clean:
        # Healthy somatic summary
        j_som_tot = sum(j["som"] for j in juncs_clean)
        ctx_som = {}
        if pidx is not None and som_sig >= 0.05:
            ctx_som.update({"m": som_m, "g": short_cohort_lbl(som_g), "sig": som_sig, "st": som_st})
        if tpm and (tpm["som"] > 0 or tpm["ts"]):
            ctx_som["tpm"] = tpm["som"]
            if tpm["ts"]: ctx_som["ts"] = tpm["ts"]
        if j_som_tot > 0 and j_som_top:
            ctx_som["jn"] = j_som_tot
            ctx_som["jrt"] = j_som_top["rt"]
            if j_som_top["ts"]: ctx_som["jts"] = j_som_top["ts"]
        if ctx_som: ctx["som"] = ctx_som

        # Testis / Pituitary summary
        j_tes_tot = sum(j["tes"] for j in juncs_clean)
        j_pit_tot = sum(j["pit"] for j in juncs_clean)
        ctx_germ = {}
        if pidx is not None and germ_sig >= 0.05:
            ctx_germ.update({"m": germ_m, "g": short_cohort_lbl(germ_g), "sig": germ_sig, "st": germ_st})
        if tpm and (tpm["tes"] > 0 or tpm["pit"] > 0):
            ctx_germ["tes"] = tpm["tes"]
            ctx_germ["pit"] = tpm["pit"]
        if j_tes_tot > 0 or j_pit_tot > 0:
            ctx_germ["jn"] = j_tes_tot + j_pit_tot
            ctx_germ["tes_j"] = j_tes_tot
            ctx_germ["pit_j"] = j_pit_tot
        if ctx_germ: ctx["germ"] = ctx_germ

        # TCGA tumor summary
        j_tum_tot = sum(j["tum"] for j in juncs_clean)
        ctx_tum = {}
        if pidx is not None and tum_sig >= 0.05:
            ctx_tum.update({"m": tum_m, "g": short_cohort_lbl(tum_g), "sig": tum_sig, "st": tum_st})
        if tpm and tpm["tum"] > 0:
            ctx_tum["tpm"] = tpm["tum"]
            if tpm["tc"]: ctx_tum["tc"] = tpm["tc"]
        if j_tum_tot > 0 and j_tum_top:
            ctx_tum["jn"] = j_tum_tot
            ctx_tum["jrt"] = j_tum_top["rt"]
            if j_tum_top["tc"]:
                ctx_tum["jtc"] = j_tum_top["tc"]
                ctx_tum["jtcp"] = j_tum_top["tcp"]
        if ctx_tum: ctx["tum"] = ctx_tum

        # Secondary distinct cancer if inter-cancer divergence detected
        if alt_cancer_bw:
            cg, cm, csig, cst = alt_cancer_bw
            ctx["alt_c"] = {"m": cm, "g": short_cohort_lbl(cg), "sig": csig, "st": cst}
        elif j_cancer_div:
            j1, j2 = j_cancer_div
            ctx["alt_c"] = {"g": j2["tc"], "jrt": j2["rt"], "jn": j2["tcn"], "jtcp": j2["tcp"], "vs_g": j1["tc"], "vs_rt": j1["rt"], "vs_tcp": j1["tcp"]}

    # Keep top 5 junctions compactly (making sure any cancer-strict or healthy-dominant switch junction is preserved!)
    top_j_raw = sorted(juncs_clean, key=lambda x: -x["tot"])[:5]
    seen_jc = {(j["s"], j["e"], j["st"]) for j in top_j_raw}
    for extra in (j_cancer_strict[:1] + j_healthy_dom[:1]):
        if (extra["s"], extra["e"], extra["st"]) not in seen_jc:
            top_j_raw.append(extra)
            seen_jc.add((extra["s"], extra["e"], extra["st"]))
    top_j = []
    for j in top_j_raw[:6]:
        top_j.append({
            "rt": j["rt"], "coord": f"{c}:{j['s']:,}-{j['e']:,}({j['st']})",
            "ann": j["ann"], "tier": j["tier"],
            "pg": j["pg"], "pte": j["pte"], "tot": j["tot"],
            "tum": j["tum"], "tc": j["tc"], "tcn": j["tcn"], "tcp": j["tcp"],
            "som": j["som"], "ts": j["ts"], "tes": j["tes"], "pit": j["pit"], "tx": j["tx"],
        })

    rec_out = {
        "cls": final_cls,
        "ex": ex_st,
        "ev": "; ".join(ev_bits),
    }
    if emp_cls != final_cls: rec_out["emp"] = emp_cls
    if has_l5 is not None: rec_out["l5"] = has_l5
    if has_l3 is not None: rec_out["l3"] = has_l3
    if host: rec_out["host"] = host
    if host_pc: rec_out["pc"] = host_pc
    if host_nc: rec_out["nc"] = host_nc
    if self_tx: rec_out["self"] = self_tx
    if tpm: rec_out["tpm"] = tpm
    if ov_rep: rec_out["ov_rep"] = ov_rep
    if ctx: rec_out["ctx"] = ctx
    if sw_code:
        rec_out["sw"] = sw_code
        rec_out["sw_txt"] = sw_txt
    if alt_j_note and sw_txt != alt_j_note:
        rec_out["sw_j"] = alt_j_note
    if pidx is not None and max(best_w) >= 0.1:
        rec_out["bg"] = best_g
        rec_out["w6"] = [round(v, 2) for v in best_w]
        if max(body, ltr5) >= 0.15:
            rec_out["step5"] = step5
        # When healthy somatic vs cancer switches in BigWig, include BOTH directional strips!
        if sw_code in ("RT_TO_5LTR", "SILENT_TO_5LTR", "5LTR_TO_RT", "5LTR_TO_SILENT"):
            rec_out["w6_som"] = {"g": som_g, "m": som_m, "st": som_st, "w": [round(v, 2) for v in som_w]}
            rec_out["w6_tum"] = {"g": tum_g, "m": tum_m, "st": tum_st, "w": [round(v, 2) for v in tum_w]}
    if top_j:
        rec_out["juncs"] = top_j
    if raw_cass:
        rec_out["cass"] = raw_cass[:3]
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

    out_loci[tid] = rec_out

print(f"Total GRCh38 TEs profiled: {len(out_loci)}")
print("Exonization status (strict host vs self):", dict(ex_ctr))
print("Primary mechanism classes:", dict(cls_ctr))
print("Healthy-vs-cancer context switches:", dict(sw_ctr), f"(total={sum(sw_ctr.values())})")
print(f"Matched Burn et al. 2022: {burn_matched} | Curated literature: {lit_matched}")

payload = {
    "_meta": {
        "build_date": "2027-01-01",
        "tpm_decoder": "piecewise_linear_u16_v1",
        "tpm_binding": "class_family_interval_identity_bound",
        "n_loci": len(out_loci),
        "n_with_ov_rep": sum(1 for v in out_loci.values() if v.get("ov_rep")),
        "n_proviruses_bw6": len(prov_jg),
        "n_lit_curated": lit_matched,
        "n_burn2022": burn_matched,
        "counts_by_class": dict(cls_ctr),
        "counts_by_exonization": dict(ex_ctr),
        "counts_by_switch": dict(sw_ctr),
        "n_context_switching": sum(sw_ctr.values()),
        "cohorts_bw6": len(bw),
        "n_samples_junctions": 28858,
    },
    "loci": out_loci,
}

out_p = PAN_DATA / "provirus_expr_mech.json.gz"
with gzip.open(out_p, "wt", compresslevel=9) as f:
    json.dump(payload, f, separators=(",", ":"))
print(f"Wrote {out_p} ({out_p.stat().st_size / 1024:.1f} KB gzipped)")
