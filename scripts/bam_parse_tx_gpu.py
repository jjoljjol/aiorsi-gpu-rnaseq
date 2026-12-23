#!/usr/bin/env python3
"""GPU BAM record parsing for the isoform pipeline (D1).

CPU keeps only the serial BAM record-boundary scan (new helper bam_scan_boundaries)
plus header metadata and file I/O into pinned/device memory. GPU kernels extract
header fields from the plain BAM byte tensor, apply flag QC, map reference IDs,
parse CIGAR words, advance reference coordinates and emit exon blocks / N introns.
Outputs are GPU tensors with the same order/semantics as bam_parse_tx.
"""
from __future__ import annotations
import os, subprocess, time
from pathlib import Path
import numpy as np
import torch


def _read_u8(bam, pos):
    return bam[pos].to(torch.int64)


def _read_u16(bam, pos):
    return bam[pos].to(torch.int64) | (bam[pos + 1].to(torch.int64) << 8)


def _read_u32(bam, pos):
    b0 = bam[pos].to(torch.int64)
    b1 = bam[pos + 1].to(torch.int64)
    b2 = bam[pos + 2].to(torch.int64)
    b3 = bam[pos + 3].to(torch.int64)
    return b0 | (b1 << 8) | (b2 << 16) | (b3 << 24)


def parse_plain_bam_gpu(path: str, chrom_map: dict[str, int], work_dir: Path, helper: str, dev, chunk_records: int = 750_000):
    t_all = time.perf_counter()
    work_dir.mkdir(parents=True, exist_ok=True)
    offsets_file = work_dir / "_d1_offsets.bin"
    meta_file = work_dir / "_d1_meta.txt"
    t_scan = time.perf_counter()
    r = subprocess.run([helper, "--bam", path, "--offsets", str(offsets_file), "--meta", str(meta_file)],
                       check=True, capture_output=True, text=True)
    helper_stdout = r.stdout.strip()
    with open(meta_file, "rb") as mf:
        line = mf.readline().decode("ascii").strip().split()
        n_records = int(line[0]); n_ref = int(line[1]); bam_size = int(line[2]); scan_ms = float(line[3])
        refs = []
        for _ in range(n_ref):
            name, lr = mf.readline().decode("utf-8", errors="replace").rstrip("\n").rsplit("\t", 1)
            refs.append((name, int(lr)))
        header_text = mf.read().decode("utf-8", errors="replace")
    _osz = offsets_file.stat().st_size
    if _osz == 8 * n_records:
        offsets_np = np.fromfile(offsets_file, dtype="<i8")
    else:
        offsets_np = np.fromfile(offsets_file, dtype="<i4")
    try:
        offsets_file.unlink(); meta_file.unlink()
    except OSError:
        pass
    scan_wall_s = time.perf_counter() - t_scan
    # I/O only: load plain BAM bytes to device.
    t_load0 = time.perf_counter()
    bam_np = np.fromfile(path, dtype=np.uint8)
    bam = torch.from_numpy(bam_np).to(dev)
    del bam_np
    offsets = torch.from_numpy(offsets_np).to(dev).to(torch.int64)
    del offsets_np
    load_copy_s = time.perf_counter() - t_load0
    # GPU reference mapping (metadata small; mapping computed on GPU)
    ref_to_model = np.full(n_ref, -1, dtype=np.int64)
    for i, (name, _lr) in enumerate(refs):
        ref_to_model[i] = chrom_map.get(name, -1)
    ref_model = torch.from_numpy(ref_to_model).to(dev)

    t_gpu0 = time.perf_counter()
    flag_chunks, pm_flag_chunks, pm_chrom_chunks = [], [], []
    b_uid_chunks, b_ch_chunks, b_s_chunks, b_e_chunks = [], [], [], []
    i_uid_chunks, i_ch_chunks, i_s_chunks, i_e_chunks = [], [], [], []
    uid_offset = 0
    unknown_total = 0
    for sb in range(0, n_records, chunk_records):
        eb = min(sb + chunk_records, n_records)
        rec = offsets[sb:eb]
        # field extraction on GPU kernels
        ref_id_u = _read_u32(bam, rec)
        ref_id = torch.where(ref_id_u >= (1 << 31), ref_id_u - (1 << 32), ref_id_u)
        pos0 = _read_u32(bam, rec + 4)
        lrn = _read_u8(bam, rec + 8)
        nops = _read_u16(bam, rec + 12)
        flag = _read_u16(bam, rec + 14)
        flag_chunks.append(flag)
        eligible = (flag & (0x4 | 0x100 | 0x800 | 0x400 | 0x200)) == 0
        # uid for eligible records (global eligible index)
        elig_uids = torch.cumsum(eligible.to(torch.int64), 0) - 1 + uid_offset
        uid_offset += int(eligible.sum().item())
        pm_flag_chunks.append(flag[eligible])
        ridx = ref_id.clamp(min=0, max=max(n_ref - 1, 0))
        cm = torch.where((ref_id >= 0) & (ref_id < n_ref), ref_model[ridx], torch.full_like(ref_id, -1))
        pm_chrom_chunks.append(cm[eligible])
        valid = eligible & (cm >= 0)
        unknown_total += int((eligible & (cm < 0)).sum().item())
        n_valid = int(valid.sum().item())
        if n_valid:
            uid_v = elig_uids[valid]
            rec_v = rec[valid]
            pos_v = pos0[valid]
            lrn_v = lrn[valid]
            nops_v = nops[valid]
            cm_v = cm[valid]
            total_ops = int(nops_v.sum().item())
            if total_ops:
                rep = torch.repeat_interleave(torch.arange(n_valid, dtype=torch.int64, device=dev), nops_v)
                op_off = torch.cumsum(nops_v, 0) - nops_v
                cidx = torch.arange(total_ops, dtype=torch.int64, device=dev) - op_off[rep]
                cbase = rec_v[rep] + 32 + lrn_v[rep]
                word = _read_u32(bam, cbase + 4 * cidx)
                op = word & 0xF
                ln = (word >> 4).to(torch.int64)
                ref_op = (op == 0) | (op == 2) | (op == 3) | (op == 7) | (op == 8)
                ref_len = torch.where(ref_op, ln, torch.zeros_like(ln))
                cum = torch.cumsum(ref_len, 0)
                pref = torch.empty(total_ops + 1, dtype=torch.int64, device=dev)
                pref[0] = 0; pref[1:] = cum
                start_idx = op_off[rep]
                within_before = pref[:total_ops] - pref[start_idx]
                p = pos_v[rep] + 1 + within_before
                bm = ((op == 0) | (op == 7) | (op == 8)) & (ln > 0)
                if bm.any():
                    rr = rep[bm]
                    b_uid_chunks.append(uid_v[rr])
                    b_ch_chunks.append(cm_v[rr].to(torch.int32))
                    b_s_chunks.append(p[bm].to(torch.int32))
                    b_e_chunks.append((p[bm] + ln[bm] - 1).to(torch.int32))
                im = (op == 3) & (ln > 0)
                if im.any():
                    rr = rep[im]
                    i_uid_chunks.append(uid_v[rr])
                    i_ch_chunks.append(cm_v[rr].to(torch.int32))
                    i_s_chunks.append(p[im].to(torch.int32))
                    i_e_chunks.append((p[im] + ln[im] - 1).to(torch.int32))
    torch.cuda.synchronize(dev)
    gpu_parse_s = time.perf_counter() - t_gpu0
    cat = lambda xs, dtype: torch.cat(xs) if xs else torch.empty(0, dtype=dtype, device=dev)
    res = {
        "refs": refs, "header_text": header_text, "n_records": n_records,
        "flags": cat(flag_chunks, torch.int64).to(torch.int32),
        "pm_flags": cat(pm_flag_chunks, torch.int64).to(torch.int32),
        "pm_chrom": cat(pm_chrom_chunks, torch.int64).to(torch.int32),
        "b_uid": cat(b_uid_chunks, torch.int64).to(torch.int32),
        "b_ch": cat(b_ch_chunks, torch.int32),
        "b_s": cat(b_s_chunks, torch.int32),
        "b_e": cat(b_e_chunks, torch.int32),
        "i_uid": cat(i_uid_chunks, torch.int64).to(torch.int32),
        "i_ch": cat(i_ch_chunks, torch.int32),
        "i_s": cat(i_s_chunks, torch.int32),
        "i_e": cat(i_e_chunks, torch.int32),
        "n_blocks": int(sum(x.numel() for x in b_uid_chunks)),
        "n_introns": int(sum(x.numel() for x in i_uid_chunks)),
        "unknown_chrom_primary_mapped": unknown_total,
        "plain_bam_size_bytes": bam_size,
        "helper_stdout": helper_stdout,
        "helper_parse_ms": scan_ms,
        "parse_wall_s": round(time.perf_counter() - t_all, 3),
        "boundary_scan_wall_s": round(scan_wall_s, 3),
        "file_load_copy_s": round(load_copy_s, 3),
        "gpu_parse_ms": round(gpu_parse_s * 1000, 3),
        "cpu_boundary_only": True,
    }
    return res
