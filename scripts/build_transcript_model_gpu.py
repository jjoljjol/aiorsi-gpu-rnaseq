#!/usr/bin/env python3
"""GPU transcript/exon/intron/bin index builder (D1).

CPU: GTF text parsing/I/O only (read lines, extract raw transcript/exon metadata).
GPU: transcript ordering, exon dedup/sort, transcript stats, unique exon/index/CSR,
     intron construction/sort/CSR, 16kb bin->exon CSR, all index arithmetic.
Writes the same HYBTX1 binary layout as build_transcript_model.py.
"""
from __future__ import annotations
import argparse, json, struct, time
from pathlib import Path
import numpy as np
import torch

KEY_BASE = 300_000_000
BIN_BITS = 14
N_BINS_PER_CHROM = 16384


def read_str(f):
    l = struct.unpack("<H", f.read(2))[0]
    return f.read(l).decode("utf-8", errors="replace") if l else ""


def read_gene_model(path):
    with open(path, "rb") as f:
        if f.read(8) != b"HYBGENE1":
            raise SystemExit("bad gene model magic")
        ng, nc = struct.unpack("<ii", f.read(8))
        chroms = [read_str(f) for _ in range(nc)]
        gene_ids, gene_names, gene_chrom, gene_strand = [], [], [], []
        for _ in range(ng):
            gene_ids.append(read_str(f)); gene_names.append(read_str(f))
            gene_chrom.append(struct.unpack("<i", f.read(4))[0])
            gene_strand.append(struct.unpack("<b", f.read(1))[0])
    return {"n_genes": ng, "chroms": chroms, "gene_ids": gene_ids, "gene_names": gene_names}


def attr(s, key):
    pat = key + ' "'
    p = s.find(pat)
    if p < 0:
        return ""
    p += len(pat)
    q = s.find('"', p)
    return s[p:q] if q >= 0 else ""


def expand_bins(b0, b1, dev):
    """Expand variable bin counts -> (exon_row_repeat, bin_within_offset)."""
    n = b0.numel()
    if n == 0:
        e = torch.empty(0, dtype=torch.int64, device=dev)
        return e, e
    cnt = (b1 - b0 + 1).to(torch.int64)
    total = int(cnt.sum().item())
    rep = torch.repeat_interleave(torch.arange(n, device=dev, dtype=torch.int64), cnt)
    cum = torch.cumsum(cnt, 0); base = cum - cnt
    within = torch.arange(total, device=dev, dtype=torch.int64) - base[rep]
    return rep, within


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--gtf", required=True)
    ap.add_argument("--gene-model", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--stats", default="")
    ap.add_argument("--device", default="rocm")
    ap.add_argument("--cpu-cores", type=int, default=2)
    args = ap.parse_args()
    try:
        import sys
        sys.path.insert(0, str(Path(__file__).resolve().parent))
        from gpu_common import init_gpu, peak_vram_gb, GpuTimer
        dev, _ = init_gpu(args.device)
        timer = GpuTimer(dev)
    except Exception:
        dev = torch.device("cuda" if torch.cuda.is_available() else "cpu")
        timer = None
    t0 = time.perf_counter()

    # ---------------- CPU: GTF parse / raw record extraction only ----------------
    gm = read_gene_model(args.gene_model)
    ng, nchrom = gm["n_genes"], len(gm["chroms"])
    chrom_map = {c: i for i, c in enumerate(gm["chroms"])}
    gid2idx = {g: i for i, g in enumerate(gm["gene_ids"])}
    txs = {}  # tid -> [gi, chrom, strand, name, type, exon_start_list, exon_end_list]
    exon_tx_raw = []; exon_s_raw = []; exon_e_raw = []
    exon_rows = 0; kept = 0; skipped = 0
    parse_t0 = time.perf_counter()
    with open(args.gtf, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            a = line.rstrip("\n").split("\t")
            if len(a) < 9 or a[2] != "exon":
                continue
            exon_rows += 1
            chrom = chrom_map.get(a[0])
            if chrom is None:
                skipped += 1; continue
            at = a[8]
            gi = gid2idx.get(attr(at, "gene_id"))
            if gi is None:
                skipped += 1; continue
            tid = attr(at, "transcript_id")
            if not tid:
                continue
            rec = txs.get(tid)
            if rec is None:
                rec = [gi, chrom, 1 if a[6] == "+" else (-1 if a[6] == "-" else 0),
                       attr(at, "transcript_name"), attr(at, "transcript_type")]
                txs[tid] = rec
            s = int(a[3]); e = int(a[4])
            exon_tx_raw.append(tid); exon_s_raw.append(s); exon_e_raw.append(e)
            kept += 1
    parse_s = time.perf_counter() - parse_t0
    tid_list = list(txs.keys())
    tid2raw = {t: i for i, t in enumerate(tid_list)}
    ntx_raw = len(tid_list)
    gene_raw = np.array([txs[t][0] for t in tid_list], np.int64)
    chrom_raw = np.array([txs[t][1] for t in tid_list], np.int64)
    strand_raw = np.array([txs[t][2] for t in tid_list], np.int8)
    name_raw = [txs[t][3] for t in tid_list]
    type_raw = [txs[t][4] for t in tid_list]
    ex_tx_raw_idx = np.array([tid2raw[t] for t in exon_tx_raw], np.int64)
    ex_s_np = np.asarray(exon_s_raw, np.int64); ex_e_np = np.asarray(exon_e_raw, np.int64)

    # ---------------- GPU: ordering / indexing / CSR construction ----------------
    with timer.section() if timer else open("/dev/null") as _:
        gene_csv = torch.from_numpy(gene_raw).to(dev)
        chrom_csv = torch.from_numpy(chrom_raw).to(dev)
        # transcript order = (gene_idx, tx_start, transcript_id), matching CPU builder.
        # tx_start = min exon start; compute from raw exons on GPU.
        tx_s_all = torch.from_numpy(ex_s_np).to(dev); tx_e_all = torch.from_numpy(ex_e_np).to(dev)
        tx_raw_all = torch.from_numpy(ex_tx_raw_idx).to(dev)
        # CPU builder sorts by the start of the first GTF exon row seen for each transcript
        # (not necessarily the genomic minimum on minus-strand transcripts). Compute that
        # first-seen start on GPU from raw exon order.
        first_exon_idx = torch.full((ntx_raw,), torch.iinfo(torch.int64).max, dtype=torch.int64, device=dev)
        first_exon_idx.scatter_reduce_(0, tx_raw_all, torch.arange(tx_raw_all.numel(), dtype=torch.int64, device=dev), reduce="amin", include_self=True)
        sort_start = tx_s_all[first_exon_idx]
        # lexicographic transcript_id sort on GPU via padded byte matrix
        maxlen = max(len(t) for t in tid_list)
        tb = torch.zeros((ntx_raw, maxlen), dtype=torch.uint8, device=dev)
        for i, t in enumerate(tid_list):
            if t:
                b = np.frombuffer(t.encode("utf-8", errors="replace"), dtype=np.uint8)
                tb[i, :len(b)] = torch.from_numpy(b.copy()).to(dev)
        order = torch.arange(ntx_raw, dtype=torch.int64, device=dev)
        for pos in range(maxlen - 1, -1, -1):
            order = order[torch.argsort(tb[order, pos], stable=True)]
        # stable sort by first-seen exon start, then gene_idx (tx_id already sorted)
        order = order[torch.argsort(sort_start[order], stable=True)]
        order = order[torch.argsort(gene_csv[order], stable=True)]
        inv = torch.empty_like(order); inv[order] = torch.arange(ntx_raw, dtype=torch.int64, device=dev)
        tx_gene = gene_csv[order]; tx_chrom = chrom_csv[order]
        tx_strand = torch.from_numpy(strand_raw).to(dev)[order]
        # reorder exon rows to transcript order, then sort by (tx_new, start, end)
        e_tx = inv[tx_raw_all]
        e_s = tx_s_all; e_e = tx_e_all
        e_ord = torch.arange(e_tx.numel(), dtype=torch.int64, device=dev)
        e_ord = e_ord[torch.argsort(e_e[e_ord], stable=True)]
        e_ord = e_ord[torch.argsort(e_s[e_ord], stable=True)]
        e_ord = e_ord[torch.argsort(e_tx[e_ord], stable=True)]
        e_tx = e_tx[e_ord]; e_s = e_s[e_ord]; e_e = e_e[e_ord]
        # dedupe exact adjacent exon intervals per transcript
        if e_tx.numel():
            keep_e = torch.ones(e_tx.numel(), dtype=torch.bool, device=dev)
            keep_e[1:] = (e_tx[1:] != e_tx[:-1]) | (e_s[1:] != e_s[:-1]) | (e_e[1:] != e_e[:-1])
            e_tx = e_tx[keep_e]; e_s = e_s[keep_e]; e_e = e_e[keep_e]
        ntx = ntx_raw
        # transcript stats
        tx_start = torch.full((ntx,), 1 << 30, dtype=torch.int64, device=dev)
        tx_end = torch.full((ntx,), -1, dtype=torch.int64, device=dev)
        tx_start.scatter_reduce_(0, e_tx, e_s, reduce="amin", include_self=True)
        tx_end.scatter_reduce_(0, e_tx, e_e, reduce="amax", include_self=True)
        tx_len = torch.zeros(ntx, dtype=torch.int64, device=dev)
        tx_len.index_add_(0, e_tx, e_e - e_s + 1)
        tx_n_exons = torch.bincount(e_tx, minlength=ntx)
        # gene -> tx CSR (transcripts already grouped by gene_idx in ascending order)
        gene_off = torch.zeros(ng + 1, dtype=torch.int64, device=dev)
        gene_off[1:] = torch.cumsum(torch.bincount(tx_gene, minlength=ng), 0)
        gene_tx = torch.arange(ntx, dtype=torch.int64, device=dev)
        # unique exon key sorted by coordinate, then remap to first-seen order (matches CPU builder)
        e_ch = tx_chrom[e_tx]
        ekey = (e_ch * KEY_BASE + e_s) * KEY_BASE + e_e
        uk, e_inv = torch.unique(ekey, return_inverse=True, sorted=True)
        if e_inv.shape[0] != ekey.shape[0]:
            e_inv = e_inv.reshape(-1)
        nuex = int(uk.numel())
        first_idx = torch.full((nuex,), ekey.numel() + 1, dtype=torch.int64, device=dev)
        first_idx.scatter_reduce_(0, e_inv, torch.arange(ekey.numel(), dtype=torch.int64, device=dev), reduce="amin", include_self=True)
        ex_order = torch.argsort(first_idx, stable=True)
        uk = uk[ex_order]
        remap = torch.empty_like(ex_order); remap[ex_order] = torch.arange(nuex, dtype=torch.int64, device=dev)
        eid = remap[e_inv]
        ex_ch = uk // (KEY_BASE * KEY_BASE)
        rem = uk - ex_ch * (KEY_BASE * KEY_BASE)
        ex_s = rem // KEY_BASE; ex_e = rem - ex_s * KEY_BASE
        # exon membership sorted by (exon_id, tx) preserving tx order within exon
        ex_sort = torch.argsort(eid * ntx + e_tx, stable=True)
        ex_tx = e_tx[ex_sort]
        ex_off = torch.zeros(nuex + 1, dtype=torch.int64, device=dev)
        ex_off[1:] = torch.cumsum(torch.bincount(eid, minlength=nuex), 0)
        # introns from consecutive exons of each transcript
        same = e_tx[:-1] == e_tx[1:]
        i_tx = e_tx[:-1][same]
        i_ch = tx_chrom[i_tx]
        i_s = e_e[:-1][same] + 1
        i_e = e_s[1:][same] - 1
        mem_left = e_s[:-1][same]
        mem_right = e_e[1:][same]
        ok_i = i_e >= i_s
        i_tx = i_tx[ok_i]; i_ch = i_ch[ok_i]; i_s = i_s[ok_i]; i_e = i_e[ok_i]
        mem_left = mem_left[ok_i]; mem_right = mem_right[ok_i]
        ikey = (i_ch * KEY_BASE + i_s) * KEY_BASE + i_e
        uki, i_inv = torch.unique(ikey, return_inverse=True, sorted=True)
        if i_inv.shape[0] != ikey.shape[0]:
            i_inv = i_inv.reshape(-1)
        nint = int(uki.numel())
        in_ch = uki // (KEY_BASE * KEY_BASE)
        rem = uki - in_ch * (KEY_BASE * KEY_BASE)
        in_s = rem // KEY_BASE; in_e = rem - in_s * KEY_BASE
        i_sort = torch.argsort(i_inv * ntx + i_tx, stable=True)
        mem_tx = i_tx[i_sort]; mem_left = mem_left[i_sort]; mem_right = mem_right[i_sort]
        in_off = torch.zeros(nint + 1, dtype=torch.int64, device=dev)
        in_off[1:] = torch.cumsum(torch.bincount(i_inv, minlength=nint), 0)
        # 16kb bin -> exon CSR, bins major then exon_id ascending (matches CPU builder)
        b0 = ex_s >> BIN_BITS; b1 = ex_e >> BIN_BITS
        rep_x, within_b = expand_bins(b0, b1, dev)
        bin_ids = ex_ch[rep_x] * N_BINS_PER_CHROM + b0[rep_x] + within_b
        eids_rep = rep_x  # exons are indexed 0..nuex-1 directly
        bin_sort = torch.argsort(bin_ids * nuex + eids_rep, stable=True)
        bin_ex = eids_rep[bin_sort]
        n_bins = nchrom * N_BINS_PER_CHROM
        bin_off = torch.zeros(n_bins + 1, dtype=torch.int64, device=dev)
        bin_off[1:] = torch.cumsum(torch.bincount(bin_ids, minlength=n_bins), 0)
        max_bin_exons = int(torch.bincount(bin_ids, minlength=n_bins).max().item()) if bin_ids.numel() else 0

    # ---------------- CPU: serialize binary / TSV output ----------------
    wt0 = time.perf_counter()
    ord_cpu = order.cpu().numpy()
    tx_ids = [tid_list[int(i)] for i in ord_cpu]
    tx_names = [name_raw[int(i)] for i in ord_cpu]
    tx_types = [type_raw[int(i)] for i in ord_cpu]
    tx_gene_np = tx_gene.cpu().numpy().astype(np.int32)
    tx_chrom_np = tx_chrom.cpu().numpy().astype(np.int32)
    tx_strand_np = tx_strand.cpu().numpy().astype(np.int8)
    tx_start_np = tx_start.cpu().numpy().astype(np.int32)
    tx_end_np = tx_end.cpu().numpy().astype(np.int32)
    tx_len_np = tx_len.cpu().numpy().astype(np.int32)
    tx_n_exons_np = tx_n_exons.cpu().numpy().astype(np.int32)
    gene_off_np = gene_off.cpu().numpy().astype(np.int64)
    gene_tx_np = gene_tx.cpu().numpy().astype(np.int32)
    ex_ch_np = ex_ch.cpu().numpy().astype(np.int32); ex_s_np = ex_s.cpu().numpy().astype(np.int32); ex_e_np = ex_e.cpu().numpy().astype(np.int32)
    ex_off_np = ex_off.cpu().numpy().astype(np.int64); ex_tx_np = ex_tx.cpu().numpy().astype(np.int32)
    in_ch_np = in_ch.cpu().numpy().astype(np.int32); in_s_np = in_s.cpu().numpy().astype(np.int32); in_e_np = in_e.cpu().numpy().astype(np.int32)
    in_off_np = in_off.cpu().numpy().astype(np.int64)
    mem_tx_np = mem_tx.cpu().numpy().astype(np.int32); mem_left_np = mem_left.cpu().numpy().astype(np.int32); mem_right_np = mem_right.cpu().numpy().astype(np.int32)
    bin_off_np = bin_off.cpu().numpy().astype(np.int64); bin_ex_np = bin_ex.cpu().numpy().astype(np.int32)
    out = Path(args.out); out.parent.mkdir(parents=True, exist_ok=True)
    with open(out, "wb") as fo:
        fo.write(b"HYBTX1")
        fo.write(struct.pack("<iiii", ntx, nchrom, ng, nuex))
        def ws(s):
            b = s.encode("utf-8", errors="replace")
            fo.write(struct.pack("<H", len(b))); fo.write(b)
        for c in gm["chroms"]:
            ws(c)
        for i in range(ntx):
            ws(tx_ids[i]); ws(tx_names[i]); ws(tx_types[i])
            fo.write(struct.pack("<iibiiii", int(tx_gene_np[i]), int(tx_chrom_np[i]), int(tx_strand_np[i]),
                                 int(tx_start_np[i]), int(tx_end_np[i]), int(tx_len_np[i]), int(tx_n_exons_np[i])))
        gene_off_np.astype("<i8").tofile(fo); gene_tx_np.astype("<i4").tofile(fo)
        ex_ch_np.astype("<i4").tofile(fo); ex_s_np.astype("<i4").tofile(fo); ex_e_np.astype("<i4").tofile(fo)
        ex_off_np.astype("<i8").tofile(fo); ex_tx_np.astype("<i4").tofile(fo)
        fo.write(struct.pack("<i", nint))
        in_ch_np.astype("<i4").tofile(fo); in_s_np.astype("<i4").tofile(fo); in_e_np.astype("<i4").tofile(fo)
        in_off_np.astype("<i8").tofile(fo)
        mem_tx_np.astype("<i4").tofile(fo); mem_left_np.astype("<i4").tofile(fo); mem_right_np.astype("<i4").tofile(fo)
        fo.write(struct.pack("<iii", N_BINS_PER_CHROM, BIN_BITS, int(bin_ex_np.size)))
        bin_off_np.astype("<i8").tofile(fo); bin_ex_np.astype("<i4").tofile(fo)
    write_s = time.perf_counter() - wt0
    stats = {
        "stage": "build_transcript_model_gpu",
        "gtf": args.gtf, "gene_model": args.gene_model, "out": str(out),
        "device": str(dev),
        "n_genes_gene_model": ng, "n_chroms": nchrom, "n_transcripts": ntx,
        "n_transcripts_multi_exon": int((tx_n_exons_np > 1).sum()),
        "gtf_exon_rows": exon_rows, "exon_rows_kept": kept, "exon_rows_skipped_gene_or_chrom": skipped,
        "n_unique_exons": nuex, "n_exon_transcript_memberships": int(ex_tx_np.size),
        "n_unique_introns": nint, "n_intron_transcript_memberships": int(mem_tx_np.size),
        "n_introns_total_in_transcripts": int(mem_tx_np.size),
        "n_bin_exon_memberships": int(bin_ex_np.size), "bin_bits": BIN_BITS,
        "n_bins_per_chrom": N_BINS_PER_CHROM, "max_bin_exons": max_bin_exons,
        "timing": {"gtf_parse_cpu_s": round(parse_s, 3),
                   "gpu_index_build_ms": round(timer.ms, 3) if timer else None,
                   "serialize_write_cpu_s": round(write_s, 3),
                   "total_wall_s": round(time.perf_counter() - t0, 3)},
        "peak_vram_gb": peak_vram_gb(dev) if timer else None,
        "role": "CPU = GTF text parse + binary serialization; GPU = ordering, dedup, transcript stats, exon/intron/bin index and CSR construction",
    }
    if args.stats:
        Path(args.stats).write_text(json.dumps(stats, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(stats))


if __name__ == "__main__":
    main()
