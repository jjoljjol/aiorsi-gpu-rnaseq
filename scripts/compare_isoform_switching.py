#!/usr/bin/env python3
"""Compare isoform usage between two conditions/samples (self pipeline, no external tools).

Input : two transcript count TSVs from transcript_count_bam_gpu_c4.py
        (columns transcript_id, transcript_name, gene_id, gene_name, count, count_float, fraction_in_gene)
        or isoform_usage TSVs.
Output: TSV per transcript with gene totals, fractions, delta fraction, log2 ratio
        and a JSON summary. Intended for Trapnell 2013-style isoform switching questions.
"""
from __future__ import annotations
import argparse, csv, json, math
from collections import defaultdict
from pathlib import Path


def load(path):
    rows = {}
    with open(path, newline="", encoding="utf-8") as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            tid = row["transcript_id"]
            cflt = float(row.get("count_float") or row["count"])
            rows[tid] = {
                "transcript_id": tid,
                "gene_id": row.get("gene_id", ""),
                "gene_name": row.get("gene_name", ""),
                "transcript_name": row.get("transcript_name", ""),
                "count": float(row["count"]),
                "count_float": cflt,
            }
    return rows


def gene_totals(rows):
    tot = defaultdict(float)
    for v in rows.values():
        tot[v["gene_id"]] += v["count_float"]
    return tot


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--a", required=True, help="condition/sample A transcript TSV")
    ap.add_argument("--b", required=True, help="condition/sample B transcript TSV")
    ap.add_argument("--out-tsv", required=True)
    ap.add_argument("--out-json", required=True)
    ap.add_argument("--min-gene-count", type=float, default=20.0)
    ap.add_argument("--min-delta", type=float, default=0.10)
    ap.add_argument("--pseudocount", type=float, default=1e-6)
    args = ap.parse_args()
    a = load(args.a); b = load(args.b)
    ga = gene_totals(a); gb = gene_totals(b)
    tids = sorted(set(a) | set(b))
    out_rows = []
    switched = []
    for tid in tids:
        va = a.get(tid, {}); vb = b.get(tid, {})
        gid = vb.get("gene_id") or va.get("gene_id", "")
        gname = vb.get("gene_name") or va.get("gene_name", "")
        ta = ga.get(gid, 0.0); tb = gb.get(gid, 0.0)
        fa = (va.get("count_float", 0.0) / ta) if ta > 0 else 0.0
        fb = (vb.get("count_float", 0.0) / tb) if tb > 0 else 0.0
        delta = fb - fa
        l2 = math.log2((fb + args.pseudocount) / (fa + args.pseudocount))
        passed = (ta >= args.min_gene_count and tb >= args.min_gene_count)
        switched_flag = bool(passed and abs(delta) >= args.min_delta)
        out_rows.append({
            "gene_id": gid, "gene_name": gname, "transcript_id": tid,
            "transcript_name": vb.get("transcript_name") or va.get("transcript_name", ""),
            "count_a": round(va.get("count_float", 0.0), 6), "count_b": round(vb.get("count_float", 0.0), 6),
            "gene_total_a": round(ta, 6), "gene_total_b": round(tb, 6),
            "fraction_a": round(fa, 8), "fraction_b": round(fb, 8),
            "delta_fraction_b_minus_a": round(delta, 8),
            "log2_ratio_b_over_a_pseudocount": round(l2, 6),
            "gene_count_pass": passed, "switching_call": switched_flag,
        })
        if switched_flag:
            switched.append(out_rows[-1])
    out_rows.sort(key=lambda x: (x["gene_id"], -abs(x["delta_fraction_b_minus_a"]), x["transcript_id"]))
    Path(args.out_tsv).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_tsv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(out_rows)
    genes_pass = sorted({r["gene_id"] for r in out_rows if r["gene_count_pass"]})
    switched.sort(key=lambda x: -abs(x["delta_fraction_b_minus_a"]))
    summary = {
        "stage": "compare_isoform_switching", "a": args.a, "b": args.b,
        "thresholds": {"min_gene_count_each": args.min_gene_count, "min_abs_delta_fraction": args.min_delta, "pseudocount": args.pseudocount},
        "transcripts_compared": len(out_rows), "genes_passing_min_count": len(genes_pass),
        "switching_transcripts": len(switched), "genes_with_switching_call": len({x["gene_id"] for x in switched}),
        "top_switching": switched[:30],
        "note": "delta_fraction = fraction_B - fraction_A; fraction = transcript count / gene total within sample; unstranded read-level counts; no replicate statistics in this single-pair version.",
    }
    Path(args.out_json).write_text(json.dumps(summary, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    print(json.dumps({"ok": True, "transcripts_compared": len(out_rows), "switching_transcripts": len(switched), "out_tsv": args.out_tsv}))


if __name__ == "__main__":
    main()
