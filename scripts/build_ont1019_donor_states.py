#!/usr/bin/env python3
"""Build DarkGenomeDB's compact per-donor 1000 Genomes ONT structural-state index:
  docs/data/ont1019_donor_states.json.gz

Reads the 1,019-donor x 4,791-locus polymorphic diploid genotype matrix from
`/Users/Daniel/Documents/Gemini/PanHERV_Work/tier3_1019/tier3_polymorphic_state_matrix.tsv.gz`,
joins IGSR / 1KGP / HPRC population + superpopulation labels, and delta-encodes
non-modal donor genotypes per locus for instant interactive ancestry filtering
and donor sample picking in DarkGenomeDB's "What varies here" panel.
"""

from __future__ import annotations

import csv
import gzip
import json
import pathlib
from collections import Counter

MATRIX_PATH = pathlib.Path("/Users/Daniel/Documents/Gemini/PanHERV_Work/tier3_1019/tier3_polymorphic_state_matrix.tsv.gz")
IGSR_PATH = pathlib.Path("/Users/Daniel/Documents/HML-2 manuscript work/outputs/Published releases/September 13 source package/HML2_ProjectResources/data/ref/igsr_samples.tsv")
PED_PATH = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/scripts/.cache_cnv/20130606_g1k_3202_samples_ped_population.txt")
DONORS_377_PATH = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data/donors_377.json")
HAP_MEMBERS_PATH = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data/hap_members.json.gz")
HAP_MEMBERS_MEI_PATH = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data/hap_members_mei.json.gz")
OUT_PATH = pathlib.Path("/Users/Daniel/Documents/Gemini/HML2_Work/DarkGenomeDB/docs/data/ont1019_donor_states.json.gz")

VALID_SPS = {"AFR", "AMR", "EAS", "EUR", "SAS"}


def load_hprc_overlap_sets() -> tuple[set[str], set[str], set[str]]:
    """Return (hprc377_donors, hml2_292_donors, hgsvc3_donors)."""
    hprc377: set[str] = set()
    if DONORS_377_PATH.is_file():
        for d in json.loads(DONORS_377_PATH.read_text(encoding="utf-8")):
            sid = (d.get("id") or d.get("sample") or "").strip()
            if sid:
                hprc377.add(sid)
    hml2_292: set[str] = set()
    if HAP_MEMBERS_PATH.is_file():
        with gzip.open(HAP_MEMBERS_PATH, "rt", encoding="utf-8") as fh:
            hm = json.load(fh)
        haps = hm.get("haps") or []
        ent = (hm.get("hml2") or {}).get("HML-2_1q22")
        if ent and isinstance(ent.get("r"), list):
            for _st, _mask, _dc, idxs in ent["r"]:
                for idx in idxs:
                    if 0 <= idx < len(haps):
                        hml2_292.add(haps[idx].split("|")[0].split("#")[0])
    hgsvc3: set[str] = set()
    if HAP_MEMBERS_MEI_PATH.is_file():
        with gzip.open(HAP_MEMBERS_MEI_PATH, "rt", encoding="utf-8") as fh:
            mm = json.load(fh)
        for tok in mm.get("haps") or []:
            hgsvc3.add(tok.split("|")[0].split("#")[0])
    return hprc377, hml2_292, hgsvc3


def load_sample_meta() -> dict[str, tuple[str, str]]:
    meta: dict[str, tuple[str, str]] = {}
    if IGSR_PATH.is_file():
        with IGSR_PATH.open(encoding="utf-8") as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                sid = (r.get("Sample name") or r.get("Sample") or "").strip()
                pop = (r.get("Population code") or "").split(",")[0].strip()
                sp = (r.get("Superpopulation code") or "").split(",")[0].strip()
                if sid and sp in VALID_SPS:
                    meta[sid] = (pop or "UNK", sp)
    if PED_PATH.is_file():
        with PED_PATH.open(encoding="utf-8") as fh:
            fh.readline()
            for line in fh:
                parts = line.strip().split()
                if len(parts) >= 7 and parts[1] not in meta and parts[6] in VALID_SPS:
                    meta[parts[1]] = (parts[5] or "UNK", parts[6])
    if DONORS_377_PATH.is_file():
        for d in json.loads(DONORS_377_PATH.read_text(encoding="utf-8")):
            sid = (d.get("id") or d.get("sample") or "").strip()
            sp = (d.get("sp") or "").strip()
            if sid and sid not in meta and sp in VALID_SPS:
                meta[sid] = ((d.get("pop") or "UNK").strip(), sp)
    return meta


def main():
    meta = load_sample_meta()
    hprc377, hml2_292, hgsvc3 = load_hprc_overlap_sets()
    gt_vocab: dict[str, int] = {}

    def gtid(gt: str) -> int:
        if gt not in gt_vocab:
            gt_vocab[gt] = len(gt_vocab)
        return gt_vocab[gt]

    loci: dict[str, list] = {}
    with gzip.open(MATRIX_PATH, "rt", encoding="utf-8") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        donors = hdr[1:]
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            tid = parts[0]
            gts = parts[1:]
            cnts = Counter(gts)
            modal_gt, _ = cnts.most_common(1)[0]
            others: dict[str, list[int]] = {}
            for idx, gt in enumerate(gts):
                if gt == modal_gt:
                    continue
                gid = str(gtid(gt))
                others.setdefault(gid, []).append(idx)
            loci[tid] = [gtid(modal_gt), others]

    gt_list = [""] * len(gt_vocab)
    for k, v in gt_vocab.items():
        gt_list[v] = k

    donor_strs = []
    sp_counts = Counter()
    ov_hprc377 = 0
    ov_hml2_292 = 0
    ov_hgsvc3 = 0
    ov_any = 0
    for d in donors:
        pop, sp = meta.get(d, ("UNK", "UNK"))
        sp_counts[sp] += 1
        mask = (1 if d in hprc377 else 0) | (2 if d in hml2_292 else 0) | (4 if d in hgsvc3 else 0)
        if mask & 1:
            ov_hprc377 += 1
        if mask & 2:
            ov_hml2_292 += 1
        if mask & 4:
            ov_hgsvc3 += 1
        if mask:
            ov_any += 1
        donor_strs.append(f"{d}|{pop}|{sp}|{mask}")

    out_obj = {
        "_meta": {
            "cohort": "1000 Genomes ONT long-read cohort (1,019 donors)",
            "donors": len(donors),
            "superpopulation_assigned": sum(v for k, v in sp_counts.items() if k != "UNK"),
            "superpopulation_unassigned": sp_counts["UNK"],
            "superpopulation_counts": dict(sorted(sp_counts.items())),
            "overlap_bitmask": {"1": "HPRC_377", "2": "HML2_292", "4": "HGSVC3_65"},
            "overlap_hprc377": ov_hprc377,
            "overlap_hml2_292": ov_hml2_292,
            "overlap_hgsvc3": ov_hgsvc3,
            "overlap_any_hprc_hgsvc3": ov_any,
            "unique_non_hprc377": len(donors) - ov_hprc377,
            "unique_non_hml2_292": len(donors) - ov_hml2_292,
            "unique_non_any": len(donors) - ov_any,
            "loci": len(loci),
        },
        "donors": donor_strs,
        "gts": gt_list,
        "loci": loci,
    }
    raw = json.dumps(out_obj, separators=(",", ":")).encode("utf-8")
    with gzip.open(OUT_PATH, "wb", compresslevel=9) as out_fh:
        out_fh.write(raw)
    print(
        f"Wrote {OUT_PATH}: {len(loci)} polymorphic loci x {len(donors)} donors "
        f"({out_obj['_meta']['superpopulation_assigned']} pop-assigned, {sp_counts['UNK']} UNK; "
        f"overlap HPRC-377={ov_hprc377}, HML2-292={ov_hml2_292}, HGSVC3={ov_hgsvc3}, any={ov_any}) | "
        f"{len(raw)/1e6:.2f} MB raw -> {OUT_PATH.stat().st_size/1024:.1f} KB gz"
    )


if __name__ == "__main__":
    main()
