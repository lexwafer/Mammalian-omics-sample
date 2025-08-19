#!/usr/bin/env python
"""
mammalian_qc_and_delivery.py

Utilities for **mammalian genomics contexts** (e.g., macaque/human):
1) RNA QC gate decisions using RIN and DV200 thresholds.
2) Vector biodistribution calculations from qPCR/ddPCR (vg per diploid genome).
3) Off-target NGS assay summarization for genome editor safety readouts.

This module is intentionally dependency-light (pandas optional) and exposes a CLI.
"""

from __future__ import annotations
import argparse, csv, math, sys
from typing import List, Dict, Any, Tuple, Optional

try:
    import pandas as pd  # optional; falls back to csv if missing
except Exception:
    pd = None


# ---------------------------
# RNA QC (RIN/DV200) GATING
# ---------------------------
def rna_qc_gate(
    rin: float,
    dv200: float,
    rin_min: float = 7.0,
    dv200_min: float = 30.0,
    long_read_mode: bool = False
) -> Dict[str, Any]:
    """
    Decide pass/fail using standard mammalian RNA QC thresholds.
    - If long_read_mode is True, require higher integrity (defaults stricter RIN).

    Returns dict with 'status' and explanation.
    """
    req_rin = rin_min if not long_read_mode else max(rin_min, 8.0)
    req_dv200 = dv200_min if not long_read_mode else max(dv200_min, 50.0)

    status = "PASS"
    reasons = []
    if rin < req_rin:
        status = "FAIL"
        reasons.append(f"RIN {rin:.1f} < {req_rin:.1f}")
    if dv200 < req_dv200:
        status = "FAIL"
        reasons.append(f"DV200 {dv200:.1f}% < {req_dv200:.1f}%")
    if not reasons:
        reasons.append(f"Meets thresholds (RIN≥{req_rin}, DV200≥{req_dv200}%)")
    return {"status": status, "reasons": reasons, "rin_min": req_rin, "dv200_min": req_dv200}


def rna_qc_from_tsv(path: str, rin_col="RIN", dv200_col="DV200", **kwargs) -> List[Dict[str, Any]]:
    """
    Load a TSV/CSV containing RIN and DV200 and evaluate gates row by row.
    Returns list of dicts with sample id and status.
    """
    results = []
    if pd is not None:
        df = pd.read_csv(path, sep=None, engine="python")
        for _, row in df.iterrows():
            sid = str(row.get("Sample", row.get("ID", _)))
            rin = float(row[rin_col])
            dv = float(row[dv200_col])
            res = rna_qc_gate(rin, dv, **kwargs)
            res.update({"sample": sid, "rin": rin, "dv200": dv})
            results.append(res)
    else:
        with open(path) as f:
            sniffer = csv.Sniffer()
            sample = f.read(1024)
            f.seek(0)
            dialect = sniffer.sniff(sample)
            reader = csv.DictReader(f, dialect=dialect)
            for i, row in enumerate(reader):
                sid = str(row.get("Sample", row.get("ID", i)))
                rin = float(row[rin_col])
                dv = float(row[dv200_col])
                res = rna_qc_gate(rin, dv, **kwargs)
                res.update({"sample": sid, "rin": rin, "dv200": dv})
                results.append(res)
    return results


# ----------------------------------
# BIODISTRIBUTION (qPCR/ddPCR) MATH
# ----------------------------------
def vg_per_diploid_genome_from_delta_ct(delta_ct: float, pcr_efficiency: float = 2.0, cal_vg_per_dg: float = 1.0) -> float:
    """
    Convert ΔCt (vector target - reference genome target) to vector genomes per diploid genome.
    - pcr_efficiency: ~2.0 for ideal PCR; adjust if known.
    - cal_vg_per_dg: value for the calibrator/control sample (often 1.0).

    vg/dg = cal_vg_per_dg * (pcr_efficiency ** (-delta_ct))
    """
    return cal_vg_per_dg * (pcr_efficiency ** (-delta_ct))


def vg_per_diploid_genome_from_abs_copies(vg_copies: float, ref_copies: float, ploidy: int = 2) -> float:
    """
    Compute vg/dg from absolute copy numbers (e.g., ddPCR):
    vg/dg = vg_copies / (ref_copies / ploidy)
    """
    if ref_copies <= 0:
        return float("nan")
    return vg_copies / (ref_copies / float(ploidy))


def biodist_from_tsv(path: str, mode: str = "delta_ct") -> List[Dict[str, Any]]:
    """
    Read a TSV/CSV with columns and compute vg/dg for each row.
    Modes:
      - 'delta_ct' expects: Sample, DeltaCt, (optional) Efficiency, CalVgPerDg
      - 'abs' expects: Sample, VgCopies, RefCopies, (optional) Ploidy
    """
    out = []
    if pd is not None:
        df = pd.read_csv(path, sep=None, engine="python")
        for _, row in df.iterrows():
            sid = str(row.get("Sample", _))
            if mode == "delta_ct":
                dct = float(row.get("DeltaCt"))
                eff = float(row.get("Efficiency", 2.0))
                cal = float(row.get("CalVgPerDg", 1.0))
                val = vg_per_diploid_genome_from_delta_ct(dct, eff, cal)
            else:
                vg = float(row.get("VgCopies"))
                rc = float(row.get("RefCopies"))
                pl = int(row.get("Ploidy", 2))
                val = vg_per_diploid_genome_from_abs_copies(vg, rc, pl)
            out.append({"sample": sid, "vg_per_dg": val})
    else:
        with open(path) as f:
            sniffer = csv.Sniffer()
            sample = f.read(1024)
            f.seek(0)
            dialect = sniffer.sniff(sample)
            reader = csv.DictReader(f, dialect=dialect)
            for i, row in enumerate(reader):
                sid = str(row.get("Sample", i))
                if mode == "delta_ct":
                    dct = float(row.get("DeltaCt"))
                    eff = float(row.get("Efficiency", 2.0))
                    cal = float(row.get("CalVgPerDg", 1.0))
                    val = vg_per_diploid_genome_from_delta_ct(dct, eff, cal)
                else:
                    vg = float(row.get("VgCopies"))
                    rc = float(row.get("RefCopies"))
                    pl = int(row.get("Ploidy", 2))
                    val = vg_per_diploid_genome_from_abs_copies(vg, rc, pl)
                out.append({"sample": sid, "vg_per_dg": val})
    return out


# ------------------------------------
# OFF-TARGET NGS SUMMARY (TOY PARSER)
# ------------------------------------
def summarize_offtargets_tsv(path: str) -> Dict[str, Any]:
    """
    Summarize a simple TSV of off-target results with columns:
    Sample, Locus, Reads, OnTarget(bool), Predicted(bool)
    Returns per-sample tallies.
    """
    per_sample = {}
    def add(s, key, inc=1):
        per_sample.setdefault(s, {"total_sites": 0, "on_target": 0, "off_target": 0, "predicted_off_target": 0, "reads": 0})
        per_sample[s][key] += inc

    if pd is not None:
        df = pd.read_csv(path, sep=None, engine="python")
        for _, row in df.iterrows():
            s = str(row.get("Sample"))
            reads = int(row.get("Reads", 0))
            on = bool(row.get("OnTarget", False))
            pred = bool(row.get("Predicted", False))
            add(s, "total_sites", 1)
            add(s, "reads", reads)
            if on:
                add(s, "on_target", 1)
            else:
                add(s, "off_target", 1)
                if pred:
                    add(s, "predicted_off_target", 1)
    else:
        with open(path) as f:
            sniffer = csv.Sniffer()
            sample = f.read(1024)
            f.seek(0)
            dialect = sniffer.sniff(sample)
            reader = csv.DictReader(f, dialect=dialect)
            for row in reader:
                s = str(row.get("Sample"))
                reads = int(row.get("Reads", 0))
                on = row.get("OnTarget", "False").strip().lower() in {"true","1","yes","y"}
                pred = row.get("Predicted", "False").strip().lower() in {"true","1","yes","y"}
                add(s, "total_sites", 1)
                add(s, "reads", reads)
                if on:
                    add(s, "on_target", 1)
                else:
                    add(s, "off_target", 1)
                    if pred:
                        add(s, "predicted_off_target", 1)

    # add simple rates
    for s, d in per_sample.items():
        ts = max(1, d["total_sites"])
        d["off_target_rate"] = d["off_target"] / ts
        d["predicted_fraction"] = (d["predicted_off_target"] / d["off_target"]) if d["off_target"] else 0.0
    return per_sample


# -------------
# CLI WRAPPER
# -------------
def cli(argv=None) -> int:
    p = argparse.ArgumentParser(description="Mammalian genomics utilities: RNA QC, biodistribution, off-target summaries.")
    sub = p.add_subparsers(dest="cmd", required=True)

    p_rna = sub.add_parser("rna-qc", help="Evaluate RNA QC gates from a TSV/CSV (RIN/DV200).")
    p_rna.add_argument("--input", required=True, help="TSV/CSV with columns: Sample, RIN, DV200")
    p_rna.add_argument("--rin-min", type=float, default=7.0)
    p_rna.add_argument("--dv200-min", type=float, default=30.0)
    p_rna.add_argument("--long-read-mode", action="store_true")
    p_rna.add_argument("--out", required=True, help="Output JSON with per-sample status")

    p_bd = sub.add_parser("biodist", help="Compute vg/dg from qPCR/ddPCR tables.")
    p_bd.add_argument("--input", required=True, help="TSV/CSV with either DeltaCt/Efficiency/CalVgPerDg or VgCopies/RefCopies/Ploidy")
    p_bd.add_argument("--mode", choices=["delta_ct","abs"], default="delta_ct")
    p_bd.add_argument("--out", required=True, help="Output JSON list with vg_per_dg per sample")

    p_ot = sub.add_parser("offtargets", help="Summarize off-target NGS TSV")
    p_ot.add_argument("--input", required=True, help="TSV/CSV with Sample, Locus, Reads, OnTarget, Predicted")
    p_ot.add_argument("--out", required=True, help="Output JSON per-sample summary")

    args = p.parse_args(argv)

    if args.cmd == "rna-qc":
        res = rna_qc_from_tsv(args.input, rin_col="RIN", dv200_col="DV200", rin_min=args.rin_min, dv200_min=args.dv200_min, long_read_mode=args.long_read_mode)
    elif args.cmd == "biodist":
        res = biodist_from_tsv(args.input, mode=args.mode)
    elif args.cmd == "offtargets":
        res = summarize_offtargets_tsv(args.input)
    else:
        p.error("unknown command")

    # write JSON
    try:
        import json
        with open(args.out, "w") as f:
            json.dump(res, f, indent=2)
    except Exception as e:
        sys.stderr.write(f"Failed to write output: {e}\n")
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(cli())
