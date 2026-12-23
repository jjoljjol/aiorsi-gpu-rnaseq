#!/usr/bin/env python3
"""GPU-first bulk RNA-seq DEG module (Option 0 validation implementation).

Implements the 8 stages in
70-docs/RNA-SEQ-GPU-MULTISAMPLE-DEG-REPRO-DESIGN-20261223.md:
  0 input/canonicalization (CPU I/O + string metadata only)
  1 median-of-ratios size factors (GPU)
  2 NB GLM via vectorized IRLS (GPU)
  3 Cox-Reid APL dispersion grid + mean trend + empirical-Bayes shrinkage (GPU)
  4 quasi-likelihood dispersion with squeezeVar-style moderation (GPU)
  5 QL F test + regularized incomplete beta p-values (GPU)
  6 BH FDR (GPU)
  7 deviance residuals + Cook's distance diagnostics (GPU)
  8 reproducibility harness: repeat, sample/gene permutation, chunk split, resume

CPU is used only for file read/write, gene_id/sample_id string mapping,
JSON/TSV serialization, and orchestration. No pandas/statsmodels/DESeq2/edgeR/
limma/PyDESeq2 is executed.
"""
import argparse
import csv
import gzip
import hashlib
import json
import math
import os
import random
import sys
import time
from pathlib import Path

import torch

EPS = 1e-300


# ---------------------------------------------------------------------------
# GPU primitives
# ---------------------------------------------------------------------------
def betacf(a, b, x):
    MAXIT = 300
    EPS_CF = 3e-14
    FPMIN = 1e-300
    qab = a + b
    qap = a + 1.0
    qam = a - 1.0
    c = torch.ones_like(x)
    d = 1.0 - qab * x / qap
    d = torch.where(d.abs() < FPMIN, torch.full_like(d, FPMIN), d)
    d = 1.0 / d
    h = d.clone()
    # Element-wise convergence with freezing.  The previous batch-wide
    # `max(|delta-1|) < EPS` break made the iteration count depend on the gene
    # chunk population, so the same gene got different ULP-level p-values for
    # chunk 256/1024/all.  Now each element stops on its own delta and keeps
    # its frozen state; batch size cannot change any element's arithmetic.
    active = torch.ones_like(x, dtype=torch.bool)
    for m in range(1, MAXIT + 1):
        m2 = float(2 * m)
        d_prev = d
        c_prev = c
        h_prev = h
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        d = torch.where(d.abs() < FPMIN, torch.full_like(d, FPMIN), d)
        c = 1.0 + aa / c
        c = torch.where(c.abs() < FPMIN, torch.full_like(c, FPMIN), c)
        d = 1.0 / d
        h = h * d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        d = torch.where(d.abs() < FPMIN, torch.full_like(d, FPMIN), d)
        c = 1.0 + aa / c
        c = torch.where(c.abs() < FPMIN, torch.full_like(c, FPMIN), c)
        d = 1.0 / d
        delta = d * c
        h = h * delta
        converged_now = torch.abs(delta - 1.0) < EPS_CF
        keep_old = ~active
        d = torch.where(keep_old, d_prev, d)
        c = torch.where(keep_old, c_prev, c)
        h = torch.where(keep_old, h_prev, h)
        active = active & ~converged_now
        if not bool(active.any()):
            break
    return h


def betai(a, b, x):
    x = x.clamp(1e-300, 1.0 - 1e-16)
    bt = torch.exp(torch.lgamma(a + b) - torch.lgamma(a) - torch.lgamma(b)
                   + a * torch.log(x) + b * torch.log1p(-x))
    direct = x < (a + 1.0) / (a + b + 2.0)
    front = bt * betacf(a, b, x) / a
    back = 1.0 - bt * betacf(b, a, 1.0 - x) / b
    return torch.where(direct, front, back)


def bh_q_gpu(p):
    m = p.numel()
    ps = torch.where(torch.isfinite(p), p.clamp(0.0, 1.0), torch.ones_like(p))
    order = torch.argsort(ps, stable=True)
    ranked = ps[order] * m / torch.arange(1, m + 1, dtype=ps.dtype, device=p.device)
    ranked = torch.cummin(ranked.flip(0), dim=0).values.flip(0)
    q = torch.empty_like(ps)
    q[order] = ranked.clamp(max=1.0)
    return q


def pearson_gpu(x, y):
    if x.numel() < 2:
        return None
    xm = x - x.mean()
    ym = y - y.mean()
    den = torch.sqrt((xm * xm).sum() * (ym * ym).sum())
    if not torch.isfinite(den) or float(den) == 0.0:
        return None
    return float(((xm * ym).sum() / den).item())


def average_rank_gpu(x):
    n = x.numel()
    order = torch.argsort(x, stable=True)
    xs = x[order]
    is_start = torch.ones(n, dtype=torch.bool, device=x.device)
    is_start[1:] = xs[1:] != xs[:-1]
    starts = torch.nonzero(is_start, as_tuple=False).flatten()
    ends = torch.cat([starts[1:], torch.tensor([n], dtype=torch.long, device=x.device)])
    group_id = torch.cumsum(is_start.to(torch.long), dim=0) - 1
    avg = (starts.to(torch.float64) + ends.to(torch.float64) + 1.0) / 2.0
    ranks_sorted = avg[group_id]
    ranks = torch.empty_like(x)
    ranks[order] = ranks_sorted
    return ranks


def spearman_gpu(x, y):
    return pearson_gpu(average_rank_gpu(x), average_rank_gpu(y))


def quantiles_gpu(x, probs=(0.0, 0.05, 0.25, 0.5, 0.75, 0.95, 1.0)):
    x = x[torch.isfinite(x)]
    if x.numel() == 0:
        return None
    qs = torch.tensor(probs, dtype=torch.float64, device=x.device)
    vals = torch.quantile(x, qs)
    return {str(p): float(v) for p, v in zip(probs, vals)}


# ---------------------------------------------------------------------------
# Stage 0: I/O and canonical ordering (CPU strings only)
# ---------------------------------------------------------------------------
def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def sha256_bytes(b):
    return hashlib.sha256(b).hexdigest()


def read_coldata(path):
    delim = "\t" if path.endswith(".tsv") else ","
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter=delim)
        if not {"id", "condition"}.issubset(set(r.fieldnames or [])):
            raise SystemExit(f"coldata needs id,condition columns: {path}")
        rows = [(row["id"], row["condition"]) for row in r]
    return rows


def read_counts(path, sample_ids):
    """Read only sample columns for sample_ids; returns (gene_ids, G x S nested int list)."""
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", newline="") as fh:
        first = fh.readline().rstrip("\r\n")
        if not first:
            raise SystemExit("empty counts file")
        delim = "\t" if "\t" in first else ","
        header = first.split(delim)
        if header[0] in ("", "gene", "id"):
            header[0] = "gene_id"
        col_index = {name: i for i, name in enumerate(header)}
        missing = [s for s in sample_ids if s not in col_index]
        if missing:
            raise SystemExit(f"missing sample columns in counts: {missing[:5]}")
        idx = [col_index[s] for s in sample_ids]
        gene_ids = []
        data = []
        reader = csv.reader(fh, delimiter=delim)
        for row in reader:
            if not row:
                continue
            gene_ids.append(row[0])
            try:
                data.append([int(float(row[i])) for i in idx])
            except ValueError as exc:
                raise SystemExit(f"non-numeric count: {exc}")
    if not gene_ids:
        raise SystemExit("no count rows")
    if len(set(gene_ids)) != len(gene_ids):
        raise SystemExit("duplicate gene ids in counts")
    return gene_ids, data


def load_dataset(counts_path, coldata_path):
    samples = read_coldata(coldata_path)
    sample_ids = [s[0] for s in samples]
    gene_ids, counts = read_counts(counts_path, sample_ids)
    return gene_ids, counts, samples


# ---------------------------------------------------------------------------
# Core GPU stages
# ---------------------------------------------------------------------------
def normalize_size_factors_gpu(y):
    """Median-of-ratios on all-positive genes; poscounts fallback."""
    G, S = y.shape
    pos_mask = (y > 0).all(dim=1)
    n_pos = int(pos_mask.sum().item())
    used = "median-of-ratios"
    if n_pos >= 100:
        yp = y[pos_mask]
        logy = torch.log(yp)
        log_geo = logy.mean(dim=1, keepdim=True)
        ratios = torch.exp(logy - log_geo)
        sf = torch.median(ratios, dim=0).values
    else:
        used = "poscounts"
        yp = torch.where(y > 0, y, torch.ones_like(y))
        logy = torch.where(y > 0, torch.log(yp), torch.zeros_like(y))
        n_pos_gene = (y > 0).sum(dim=1, keepdim=True).clamp_min(1)
        log_geo = logy.sum(dim=1, keepdim=True) / n_pos_gene
        ratios = torch.where(y > 0, y / torch.exp(log_geo), torch.zeros_like(y))
        sf = torch.stack([ratios[:, j][ratios[:, j] > 0].median() for j in range(S)])
    sf = sf.clamp_min(1e-12)
    geo_mean = torch.exp(torch.log(sf).mean())
    sf = sf / geo_mean
    return sf, {"method": used, "n_all_positive_genes": n_pos}


def fit_nb_glm_gpu(y, X, offset, alpha, max_iter=60, tol=1e-8, init=None):
    """Vectorized Fisher scoring for NB log-link GLM. X: S x p (p=2)."""
    G, S = y.shape
    p = X.shape[1]
    x1 = X[:, 1] if p > 1 else torch.zeros(S, dtype=y.dtype, device=y.device)
    y_log = torch.log(y + 0.5)
    if init is None:
        b0 = (y_log - offset[None, :]).mean(dim=1)
        b1 = torch.zeros(G, dtype=y.dtype, device=y.device)
        beta = torch.stack([b0, b1], dim=1)
    else:
        beta = init.clone()
    alpha1 = alpha.view(G, 1)
    converged = torch.zeros(G, dtype=torch.bool, device=y.device)
    it = 0
    for it in range(max_iter):
        b0 = beta[:, 0]
        b1 = beta[:, 1]
        eta = offset[None, :] + b0[:, None] + b1[:, None] * x1[None, :]
        mu = torch.exp(eta.clamp(-30.0, 30.0))
        w = mu / (1.0 + alpha1 * mu)
        score = (y - mu) / (1.0 + alpha1 * mu)
        s0 = score.sum(dim=1)
        s1 = (score * x1[None, :]).sum(dim=1)
        i00 = w.sum(dim=1)
        i01 = (w * x1[None, :]).sum(dim=1)
        i11 = (w * (x1 * x1)[None, :]).sum(dim=1)
        det = (i00 * i11 - i01 * i01).clamp_min(1e-30)
        d0 = (i11 * s0 - i01 * s1) / det
        d1 = (-i01 * s0 + i00 * s1) / det
        d0 = torch.where(torch.isfinite(d0), d0.clamp(-5.0, 5.0), torch.zeros_like(d0))
        d1 = torch.where(torch.isfinite(d1), d1.clamp(-5.0, 5.0), torch.zeros_like(d1))
        done_now = (d0.abs() < tol) & (d1.abs() < tol)
        converged = converged | done_now
        active = (~converged) & (it < max_iter - 1)
        b0 = torch.where(active, b0 + d0, b0)
        b1 = torch.where(active, b1 + d1, b1)
        beta = torch.stack([b0, b1], dim=1)
        if bool(converged.all()):
            break
    b0 = beta[:, 0]
    b1 = beta[:, 1]
    eta = offset[None, :] + b0[:, None] + b1[:, None] * x1[None, :]
    mu = torch.exp(eta.clamp(-30.0, 30.0))
    w = mu / (1.0 + alpha1 * mu)
    i00 = w.sum(dim=1)
    i01 = (w * x1[None, :]).sum(dim=1)
    i11 = (w * (x1 * x1)[None, :]).sum(dim=1)
    det = (i00 * i11 - i01 * i01).clamp_min(1e-30)
    var_b1 = i00 / det
    finite = torch.isfinite(beta).all(dim=1) & torch.isfinite(mu).all(dim=1) & torch.isfinite(det)
    converged = converged & finite
    return {"beta": beta, "mu": mu, "converged": converged, "var_b1": var_b1,
            "i00": i00, "i01": i01, "i11": i11, "det": det, "iterations": it + 1}


def fit_null_gpu(y, offset, alpha, max_iter=60, tol=1e-8):
    """Intercept-only NB GLM with offset; Fisher scoring on GPU."""
    G, S = y.shape
    alpha1 = alpha.view(G, 1)
    b0 = (torch.log(y + 0.5) - offset[None, :]).mean(dim=1)
    conv = torch.zeros(G, dtype=torch.bool, device=y.device)
    for it in range(max_iter):
        eta = offset[None, :] + b0[:, None]
        mu = torch.exp(eta.clamp(-30.0, 30.0))
        w = mu / (1.0 + alpha1 * mu)
        score = ((y - mu) / (1.0 + alpha1 * mu)).sum(dim=1)
        info = w.sum(dim=1).clamp_min(1e-30)
        d = score / info
        d = torch.where(torch.isfinite(d), d.clamp(-5.0, 5.0), torch.zeros_like(d))
        done = d.abs() < tol
        conv = conv | done
        active = (~conv) & (it < max_iter - 1)
        b0 = torch.where(active, b0 + d, b0)
        if bool(conv.all()):
            break
    eta = offset[None, :] + b0[:, None]
    mu0 = torch.exp(eta.clamp(-30.0, 30.0))
    finite = torch.isfinite(mu0).all(dim=1)
    return {"mu": mu0, "converged": conv & finite}


def nb_deviance_obs(y, mu, alpha):
    """Per-observation NB deviance (G x S); alpha G x 1."""
    alpha1 = alpha.view(y.shape[0], 1)
    r = 1.0 / alpha1
    mu_c = mu.clamp(min=1e-12, max=1e12)
    ratio_y = torch.where(y > 0, y * (mu_c + r) / (mu_c * (y + r)), torch.ones_like(y))
    term1 = torch.xlogy(y, ratio_y.clamp_min(EPS))
    term2 = r * torch.log(((mu_c + r) / (y + r)).clamp_min(EPS))
    dev_nb = 2.0 * (term1 + term2)
    dev_pois = 2.0 * (torch.xlogy(y, torch.where(y > 0, y / mu_c, torch.ones_like(y)).clamp_min(EPS)) - (y - mu_c))
    dev = torch.where(alpha1 < 1e-7, dev_pois, dev_nb)
    return dev.clamp_min(0.0)


def dispersion_grid_chunk(y, mu, X, alpha_floor=1e-8, alpha_ceil=10.0, grid_n=64):
    """Cox-Reid APL grid per gene (beta/mu fixed at pass-1 fit)."""
    G, S = y.shape
    device = y.device
    log_grid = torch.linspace(math.log(alpha_floor), math.log(alpha_ceil), grid_n, dtype=torch.float64, device=device)
    grid = torch.exp(log_grid)
    x1 = X[:, 1] if X.shape[1] > 1 else torch.zeros(S, dtype=torch.float64, device=device)
    ylg = torch.lgamma(y + 1.0)
    best = torch.full((G,), -float("inf"), dtype=torch.float64, device=device)
    best_a = torch.ones((G,), dtype=torch.float64, device=device) * 0.1
    mu_c = mu.clamp(min=1e-12, max=1e12)
    for a in grid:
        a_ = a
        r = 1.0 / a_
        ll = (torch.lgamma(y + r) - torch.lgamma(r) - ylg
              + r * torch.log((r / (r + mu_c)).clamp_min(EPS))
              + torch.xlogy(y, (mu_c / (r + mu_c)).clamp_min(EPS))).sum(dim=1)
        w = mu_c / (1.0 + a_ * mu_c)
        i00 = w.sum(dim=1)
        i01 = (w * x1[None, :]).sum(dim=1)
        i11 = (w * (x1 * x1)[None, :]).sum(dim=1)
        det = (i00 * i11 - i01 * i01).clamp_min(EPS)
        apl = ll - 0.5 * torch.log(det)
        better = apl > best
        best = torch.where(better, apl, best)
        best_a = torch.where(better, torch.full_like(best_a, a_), best_a)
    return best_a, grid


def fit_trend_gpu(mean_norm, alpha_raw, n_bins=20):
    """Binned median trend on log mean vs log alpha, linear interpolation."""
    G = alpha_raw.numel()
    logm = torch.log(mean_norm.clamp_min(1e-8))
    loga = torch.log(alpha_raw.clamp_min(1e-8))
    order = torch.argsort(logm, stable=True)
    n_bins = min(n_bins, max(2, G // 200))
    centers = []
    meds = []
    for b in range(n_bins):
        lo = (b * G) // n_bins
        hi = ((b + 1) * G) // n_bins
        if hi <= lo:
            continue
        idx = order[lo:hi]
        centers.append(logm[idx].mean())
        meds.append(loga[idx].median())
    centers = torch.stack(centers)
    meds = torch.stack(meds)
    pos = torch.searchsorted(centers, logm).clamp(1, centers.numel() - 1)
    c0 = centers[pos - 1]
    c1 = centers[pos]
    t = ((logm - c0) / (c1 - c0).clamp_min(1e-12)).clamp(0.0, 1.0)
    log_trend = meds[pos - 1] + t * (meds[pos] - meds[pos - 1])
    return torch.exp(log_trend), {"n_bins": int(centers.numel()),
                                  "bin_centers_log_mean": [float(x) for x in centers.cpu()],
                                  "bin_median_log_alpha": [float(x) for x in meds.cpu()]}


def eb_shrink_dispersion_gpu(alpha_raw, alpha_trend, df_res):
    """Normal-normal empirical Bayes shrinkage on log dispersion toward trend."""
    raw = torch.log(alpha_raw.clamp(1e-8, 10.0))
    tr = torch.log(alpha_trend.clamp(1e-8, 10.0))
    resid = raw - tr
    s2 = 2.0 / max(float(df_res), 1.0)
    var_obs = resid.var(unbiased=False)
    tau2 = (var_obs - s2).clamp(min=1e-3, max=4.0)
    w = tau2 / (tau2 + s2)
    post = tr + w * resid
    alpha_post = torch.exp(post).clamp(1e-8, 10.0)
    return alpha_post, {"prior_var_tau2": float(tau2), "sampling_var_logdisp": s2,
                        "shrink_weight": float(w), "mean_logdisp_resid": float(resid.mean())}


def squeeze_var_gpu(ql_raw, df_res):
    """limma-style squeezeVar moment estimate on GPU (F-distribution prior)."""
    device = ql_raw.device
    df = float(df_res)
    z = torch.log(ql_raw.clamp_min(1e-8))
    dig = torch.special.digamma(torch.tensor(df / 2.0, dtype=torch.float64, device=device))
    e = z - dig + math.log(df / 2.0)
    emean = e.mean()
    evar = e.var(unbiased=True)
    trig_df = torch.special.polygamma(1, torch.tensor(df / 2.0, dtype=torch.float64, device=device))
    target = evar - trig_df
    candidates = torch.logspace(math.log10(0.1), math.log10(1000.0), 200, dtype=torch.float64, device=device)
    tg = torch.special.polygamma(1, candidates / 2.0)
    if float(target) <= float(tg.min()):
        df_prior = torch.tensor(1000.0, dtype=torch.float64, device=device)
    elif float(target) >= float(tg.max()):
        df_prior = candidates[0]
    else:
        idx = torch.argmin(torch.abs(tg - target))
        df_prior = candidates[idx]
    s0_sq = torch.exp(emean + torch.special.digamma(df_prior / 2.0) - torch.log(df_prior / 2.0))
    ql_post = (df_prior * s0_sq + df * ql_raw) / (df_prior + df)
    df_total = float(df) + float(df_prior.item())
    return ql_post.clamp_min(1e-8), df_total, {
        "df_residual": df, "df_prior": float(df_prior.item()), "s0_sq": float(s0_sq.item()),
        "observed_log_var": float(evar.item()), "raw_minus_trigamma": float(target.item()),
        "target_below_min": bool(float(target) <= float(tg.max())),
    }


def run_pipeline_gpu(gene_ids, counts_cpu, samples, contrast, args, chunk_size=4096,
                     checkpoint_dir=None, resume=False, stop_after_chunks=None):
    """Run stages 1-7 on GPU. counts_cpu is list[list[int]] aligned to gene_ids/samples order."""
    t0 = time.time()
    device = torch.device("cuda")
    torch.cuda.reset_peak_memory_stats()
    if args.device == "rocm" and not torch.cuda.is_available():
        raise SystemExit("ROCm GPU not available")
    # canonical gene/sample order (string metadata only)
    order_g = sorted(range(len(gene_ids)), key=lambda i: gene_ids[i])
    gene_ids_s = [gene_ids[i] for i in order_g]
    sample_ids = [s[0] for s in samples]
    order_s = sorted(range(len(sample_ids)), key=lambda i: sample_ids[i])
    sample_ids_s = [sample_ids[i] for i in order_s]
    cond_map = {s[0]: s[1] for s in samples}
    conditions = [cond_map[s] for s in sample_ids_s]
    rows = []
    for i in order_g:
        row = counts_cpu[i]
        rows.append([row[j] for j in order_s])
    y_all = torch.tensor(rows, dtype=torch.float64, device=device)
    G_all, S = y_all.shape

    parts = contrast.split(":")
    if len(parts) != 3 or parts[0] != "condition":
        raise SystemExit("contrast must be condition:treated:reference")
    treated, reference = parts[1], parts[2]
    if set(conditions) != {treated, reference}:
        raise SystemExit(f"only two condition levels allowed; got {sorted(set(conditions))}")
    x1 = torch.tensor([1.0 if c == treated else 0.0 for c in conditions], dtype=torch.float64, device=device)
    X = torch.stack([torch.ones(S, dtype=torch.float64, device=device), x1], dim=1)

    total = y_all.sum(dim=1)
    keep = total >= float(args.min_total_count)
    n_input = int(G_all)
    n_test = int(keep.sum().item())
    gene_ids_f = [g for g, k in zip(gene_ids_s, keep.cpu().tolist()) if k]
    y = y_all[keep].contiguous()
    G = y.shape[0]

    sf, norm_info = normalize_size_factors_gpu(y)
    offset = torch.log(sf)

    # Pass 1: GLM with alpha0=0.1 for dispersion estimation
    alpha0 = torch.full((G,), 0.1, dtype=torch.float64, device=device)
    fit1 = fit_nb_glm_gpu(y, X, offset, alpha0, max_iter=args.max_iter, tol=args.tol)
    alpha_raw = torch.empty(G, dtype=torch.float64, device=device)
    for s0 in range(0, G, chunk_size):
        e0 = min(G, s0 + chunk_size)
        a_chunk, _ = dispersion_grid_chunk(y[s0:e0], fit1["mu"][s0:e0], X)
        alpha_raw[s0:e0] = a_chunk
    mean_norm = (y / sf[None, :]).mean(dim=1)
    alpha_trend, trend_info = fit_trend_gpu(mean_norm, alpha_raw, n_bins=args.trend_bins)
    alpha_eb, eb_info = eb_shrink_dispersion_gpu(alpha_raw, alpha_trend, df_res=S - 2)

    # checkpoint metadata
    ckpt_path = Path(checkpoint_dir) if checkpoint_dir else None
    if ckpt_path is not None:
        ckpt_path.mkdir(parents=True, exist_ok=True)
        ckpt_meta = {"n_genes_tested": G, "chunk_size": chunk_size, "contrast": contrast,
                     "min_total_count": args.min_total_count, "samples": sample_ids_s, "conditions": conditions}
        meta_file = ckpt_path / "checkpoint_meta.json"
        if resume and meta_file.exists():
            old = json.load(open(meta_file))
            if old != ckpt_meta:
                raise SystemExit(f"checkpoint metadata mismatch: {old} vs {ckpt_meta}")
        elif not resume:
            json.dump(ckpt_meta, open(meta_file, "w"), indent=2)

    df_res = float(S - 2)
    # Phase A chunked: pass-2 full fit, null fit, deviance/LRT, raw QL dispersion
    phaseA = {}
    for c_idx, s0 in enumerate(range(0, G, chunk_size)):
        e0 = min(G, s0 + chunk_size)
        ckA = ckpt_path / f"phaseA_{c_idx:05d}_{s0}_{e0}.pt" if ckpt_path is not None else None
        if ckA is not None and resume and ckA.exists():
            phaseA[c_idx] = torch.load(ckA, map_location=device, weights_only=False)
            continue
        yc = y[s0:e0]
        alpha_c = alpha_eb[s0:e0]
        f2 = fit_nb_glm_gpu(yc, X, offset, alpha_c, max_iter=args.max_iter, tol=args.tol)
        nf = fit_null_gpu(yc, offset, alpha_c, max_iter=args.max_iter, tol=args.tol)
        dev_full_obs = nb_deviance_obs(yc, f2["mu"], alpha_c)
        dev_null_obs = nb_deviance_obs(yc, nf["mu"], alpha_c)
        dev_full = dev_full_obs.sum(dim=1)
        dev_null = dev_null_obs.sum(dim=1)
        lrt = (dev_null - dev_full).clamp_min(0.0)
        ql_raw = (dev_full / df_res).clamp_min(1e-8)
        nonfinite = (~torch.isfinite(f2["beta"]).all(dim=1)) | (~torch.isfinite(f2["mu"]).all(dim=1))
        conv = f2["converged"] & nf["converged"]
        phaseA[c_idx] = {
            "mu": f2["mu"], "dev_full_obs": dev_full_obs, "dev_full": dev_full, "dev_null": dev_null,
            "lrt": lrt, "ql_raw": ql_raw, "beta0": f2["beta"][:, 0], "beta1": f2["beta"][:, 1],
            "var_b1": f2["var_b1"], "i00": f2["i00"], "i01": f2["i01"], "i11": f2["i11"],
            "det": f2["det"], "converged": conv, "nonfinite": nonfinite,
        }
        if ckA is not None:
            torch.save(phaseA[c_idx], ckA)

    ql_raw_all = torch.cat([phaseA[i]["ql_raw"] for i in range(len(phaseA))])
    ql_post_all, df_total, sq_info = squeeze_var_gpu(ql_raw_all, df_res)

    # Phase B chunked: test statistic, p, BH-ready p, residuals, Cook's distance
    phaseB = {}
    for c_idx, s0 in enumerate(range(0, G, chunk_size)):
        e0 = min(G, s0 + chunk_size)
        ckB = ckpt_path / f"final_{c_idx:05d}_{s0}_{e0}.pt" if ckpt_path is not None else None
        if ckB is not None and resume and ckB.exists():
            phaseB[c_idx] = torch.load(ckB, map_location=device, weights_only=False)
            continue
        yc = y[s0:e0]
        alpha_c = alpha_eb[s0:e0]
        a1 = alpha_c.view(-1, 1)
        pa = phaseA[c_idx]
        ql_post = ql_post_all[s0:e0]
        stat = pa["lrt"] / ql_post
        df2 = torch.full_like(stat, df_total)
        p = betai(df2 / 2.0, torch.full_like(df2, 0.5), df2 / (df2 + stat.clamp_min(0.0)))
        p = torch.where(torch.isfinite(p), p.clamp(0.0, 1.0), torch.ones_like(p))
        lfc = pa["beta1"] / math.log(2.0)
        se = torch.sqrt((ql_post * pa["var_b1"]).clamp_min(0.0))
        mu = pa["mu"]
        w = mu / (1.0 + a1 * mu)
        pear = (yc - mu) / torch.sqrt((mu * (1.0 + a1 * mu)).clamp_min(1e-30))
        inv00 = pa["i11"] / pa["det"]
        inv01 = -pa["i01"] / pa["det"]
        inv11 = pa["i00"] / pa["det"]
        quad = inv00[:, None] + 2.0 * inv01[:, None] * x1[None, :] + inv11[:, None] * (x1 * x1)[None, :]
        h = (w * quad).clamp(0.0, 0.999999)
        cooks = (pear * pear / 2.0) * h / ((1.0 - h) ** 2)
        max_cooks = torch.where(torch.isfinite(cooks), cooks, torch.zeros_like(cooks)).max(dim=1).values
        nonfinite = pa["nonfinite"] | (~torch.isfinite(lfc)) | (~torch.isfinite(p))
        lfc = torch.where(torch.isfinite(lfc), lfc, torch.zeros_like(lfc))
        se = torch.where(torch.isfinite(se), se, torch.zeros_like(se))
        stat = torch.where(torch.isfinite(stat), stat, torch.zeros_like(stat))
        p = torch.where(torch.isfinite(p), p, torch.ones_like(p))
        sign = torch.sign(yc - mu)
        dres = sign * torch.sqrt(pa["dev_full_obs"].clamp_min(0.0))
        phaseB[c_idx] = {
            "lrt": pa["lrt"], "dev_full": pa["dev_full"], "dev_null": pa["dev_null"],
            "ql_raw": pa["ql_raw"], "ql_post": ql_post, "lfc": lfc, "se": se, "stat": stat,
            "pvalue": p, "max_cooks": max_cooks, "beta0": pa["beta0"], "beta1": pa["beta1"],
            "dres": dres, "converged": pa["converged"], "nonfinite": nonfinite,
        }
        if ckB is not None:
            torch.save(phaseB[c_idx], ckB)
        if stop_after_chunks is not None and c_idx + 1 >= stop_after_chunks:
            return {"status": "checkpoint_stopped", "stopped_after_chunks": c_idx + 1,
                    "checkpoint_dir": str(ckpt_path)}

    full = {}
    for k in ["lrt", "dev_full", "dev_null", "ql_raw", "ql_post", "lfc", "se", "stat", "pvalue",
              "max_cooks", "beta0", "beta1"]:
        full[k] = torch.cat([phaseB[i][k] for i in range(len(phaseB))])
    conv_all = torch.cat([phaseB[i]["converged"] for i in range(len(phaseB))])
    nonfinite_all = torch.cat([phaseB[i]["nonfinite"] for i in range(len(phaseB))])
    all_dres = torch.cat([phaseB[i]["dres"] for i in range(len(phaseB))], dim=0)
    full["padj"] = bh_q_gpu(full["pvalue"])
    flag = torch.zeros(G, dtype=torch.long, device=device)
    flag = torch.where(nonfinite_all, flag | 1, flag)
    flag = torch.where(~conv_all, flag | 2, flag)
    full["flag"] = flag
    full["baseMean"] = mean_norm
    full["converged_mask"] = conv_all

    res = {
        "status": "ok",
        "gene_ids": gene_ids_f,
        "sample_ids": sample_ids_s,
        "conditions": conditions,
        "tensors": full,
        "n_input_genes": n_input,
        "n_tested_genes": n_test,
        "n_converged": int(conv_all.sum().item()),
        "n_convergence_failed": int((~conv_all).sum().item()),
        "n_nonfinite_flagged": int(nonfinite_all.sum().item()),
        "norm_info": norm_info,
        "trend_info": trend_info,
        "eb_info": eb_info,
        "prior_params": sq_info,
        "residual_summary": {
            "ql_dispersion_quantiles": quantiles_gpu(full["ql_post"]),
            "deviance_residual_quantiles": quantiles_gpu(all_dres.reshape(-1)),
            "max_cooks_quantiles": quantiles_gpu(full["max_cooks"]),
            "max_cooks_gt1_genes": int((full["max_cooks"] > 1.0).sum().item()),
            "max_cooks_gt4_genes": int((full["max_cooks"] > 4.0).sum().item()),
            "log2FC_quantiles": quantiles_gpu(full["lfc"]),
            "pvalue_quantiles": quantiles_gpu(full["pvalue"]),
        },
        "thresholds": {},
        "runtime": {"pipeline_wall_s": round(time.time() - t0, 3),
                    "peak_vram_bytes": int(torch.cuda.max_memory_allocated())},
        "config": {"min_total_count": args.min_total_count, "contrast": contrast,
                   "chunk_size": chunk_size, "max_iter": args.max_iter, "tol": args.tol,
                   "trend_bins": args.trend_bins, "alpha_prior_floor": 1e-8,
                   "alpha_prior_ceil": 10.0, "dispersion_grid_n": 64},
    }
    for a in (0.05, 0.01):
        sig = full["padj"] < a
        res["thresholds"][f"FDR_{a}"] = {
            "genes": int(sig.sum().item()),
            "up": int((sig & (full["lfc"] > 0)).sum().item()),
            "down": int((sig & (full["lfc"] < 0)).sum().item()),
        }
    return res


def canonical_tsv(res):
    t = res["tensors"]
    G = res["n_tested_genes"]
    lines = ["gene_id\tbaseMean\tlog2FC\tSE\tstat\tpvalue\tpadj\tql_dispersion\tconverged\tflag\tmax_cooks"]
    for i in range(G):
        def fmt(x):
            v = float(x.item()) if torch.is_tensor(x) else float(x)
            return "%.12g" % v
        conv = "1" if bool(t["converged_mask"][i].item()) else "0"
        lines.append("\t".join([
            res["gene_ids"][i], fmt(t["baseMean"][i]), fmt(t["lfc"][i]), fmt(t["se"][i]),
            fmt(t["stat"][i]), fmt(t["pvalue"][i]), fmt(t["padj"][i]), fmt(t["ql_post"][i]),
            conv, str(int(t["flag"][i].item())), fmt(t["max_cooks"][i]),
        ]))
    return "\n".join(lines) + "\n"


def summary_json(res, counts_path=None, coldata_path=None):
    out = {k: v for k, v in res.items() if k not in ("tensors", "gene_ids")}
    out["n_gene_ids_listed"] = len(res["gene_ids"])
    if counts_path:
        out["input"] = {"counts": str(counts_path), "coldata": str(coldata_path),
                        "counts_sha256": sha256_file(counts_path),
                        "coldata_sha256": sha256_file(coldata_path) if coldata_path else None}
    return out


# ---------------------------------------------------------------------------
# Reproducibility harness (stage 8)
# ---------------------------------------------------------------------------
def topn_mask(scores, n, G):
    n = min(int(n), G)
    order = torch.argsort(scores, stable=True)[:n]
    mask = torch.zeros(G, dtype=torch.bool, device=scores.device)
    mask[order] = True
    return mask


def compare_results_gpu(base, other):
    G = base["n_tested_genes"]
    if other["n_tested_genes"] != G:
        return {"compared": False, "reason": "tested gene count differs"}
    tb, to = base["tensors"], other["tensors"]
    fields = ["baseMean", "lfc", "se", "stat", "pvalue", "padj", "ql_post", "max_cooks"]
    max_abs = {}
    exact = {}
    for f in fields:
        a, b = tb[f], to[f]
        d = (a - b).abs()
        max_abs[f] = float(d.max().item()) if d.numel() else 0.0
        exact[f] = bool(torch.equal(a, b))
    lfc_p = pearson_gpu(tb["lfc"], to["lfc"])
    lfc_s = spearman_gpu(tb["lfc"], to["lfc"])
    logp_b = -torch.log10(tb["pvalue"].clamp_min(1e-300))
    logp_o = -torch.log10(to["pvalue"].clamp_min(1e-300))
    logp_p = pearson_gpu(logp_b, logp_o)
    logp_s = spearman_gpu(logp_b, logp_o)
    q_p = pearson_gpu(tb["padj"], to["padj"])
    q_s = spearman_gpu(tb["padj"], to["padj"])
    tops = {}
    for n in (100, 500, 1000):
        if G >= 1:
            mb = topn_mask(tb["padj"], n, G)
            mo = topn_mask(to["padj"], n, G)
            inter = int((mb & mo).sum().item())
            union = int((mb | mo).sum().item())
            nn = int(mb.sum().item())
            tops[str(n)] = {"overlap_fraction": inter / max(nn, 1), "jaccard": inter / max(union, 1),
                            "intersection": inter, "n": nn}
    sigs = {}
    for a in (0.05, 0.01):
        sb = tb["padj"] < a
        so = to["padj"] < a
        inter = int((sb & so).sum().item())
        union = int((sb | so).sum().item())
        sigs[str(a)] = {"base_n": int(sb.sum().item()), "other_n": int(so.sum().item()),
                        "intersection": inter, "jaccard": inter / max(union, 1) if union else 1.0,
                        "direction_match": int(((sb & so) & (torch.sign(tb["lfc"]) == torch.sign(to["lfc"]))).sum().item())}
    # residual summaries
    rb, ro = base["residual_summary"], other["residual_summary"]
    res_max = {}
    for key in ("ql_dispersion_quantiles", "deviance_residual_quantiles", "max_cooks_quantiles"):
        if rb.get(key) and ro.get(key):
            res_max[key] = max(abs(rb[key][k] - ro[key][k]) for k in rb[key])
        else:
            res_max[key] = None
    res_max["max_cooks_gt1_genes_absdiff"] = abs(rb["max_cooks_gt1_genes"] - ro["max_cooks_gt1_genes"])
    return {
        "compared": True,
        "max_abs_diff": max_abs,
        "exact_tensor_equal": exact,
        "all_tensors_exact": all(exact.values()),
        "all_max_abs_zero": all(v == 0.0 for v in max_abs.values()),
        "pearson_log2FC": lfc_p, "spearman_log2FC": lfc_s,
        "pearson_neglog10p": logp_p, "spearman_neglog10p": logp_s,
        "pearson_padj": q_p, "spearman_padj": q_s,
        "topN_padj": tops,
        "significant_sets": sigs,
        "residual_summary_max_abs_diff": res_max,
    }


def evaluate_pass(sha_equal, cmp):
    fails = []
    if not sha_equal:
        fails.append("tsv_sha256_mismatch")
    if not cmp.get("compared"):
        fails.append("not_compared")
        return {"pass": False, "failed_criteria": fails}
    if not cmp["all_max_abs_zero"]:
        fails.append("max_abs_diff_nonzero")
    if not cmp["all_tensors_exact"]:
        # exact tensor equality can be stricter than design's max diff 0; still report
        fails.append("tensor_not_bitwise_equal")
    for key in ("pearson_log2FC", "spearman_log2FC", "pearson_neglog10p", "spearman_neglog10p"):
        v = cmp.get(key)
        if v is not None and abs(v - 1.0) > 0:
            fails.append(f"{key}_not_1")
    for n, d in cmp["topN_padj"].items():
        if abs(d["overlap_fraction"] - 1.0) > 0 or abs(d["jaccard"] - 1.0) > 0:
            fails.append(f"top{n}_mismatch")
    for a, d in cmp["significant_sets"].items():
        if abs(d["jaccard"] - 1.0) > 0:
            fails.append(f"significant_FDR{a}_jaccard_mismatch")
    for k, v in cmp["residual_summary_max_abs_diff"].items():
        if v is not None and v != 0:
            fails.append(f"residual_{k}_mismatch")
    return {"pass": len(fails) == 0, "failed_criteria": fails}


def write_scenario_outputs(res, out_tsv, out_json, counts_path, coldata_path):
    Path(out_tsv).parent.mkdir(parents=True, exist_ok=True)
    tsv = canonical_tsv(res)
    with open(out_tsv, "w") as fh:
        fh.write(tsv)
    sha = sha256_bytes(tsv.encode())
    js = summary_json(res, counts_path, coldata_path)
    js["output_tsv"] = str(out_tsv)
    js["output_tsv_sha256"] = sha
    with open(out_json, "w") as fh:
        json.dump(js, fh, indent=2)
    return sha


def run_suite(args):
    t0 = time.time()
    repro_dir = Path(args.repro_dir)
    repro_dir.mkdir(parents=True, exist_ok=True)
    out_dir = Path(args.out_dir) if args.out_dir else repro_dir
    out_dir.mkdir(parents=True, exist_ok=True)
    base_gene, base_counts, base_samples = load_dataset(args.counts, args.coldata)
    device = torch.device("cuda")
    print("[suite] baseline", flush=True)
    base = run_pipeline_gpu(base_gene, base_counts, base_samples, args.contrast, args,
                            chunk_size=args.chunk_size)
    base_sha = write_scenario_outputs(base, out_dir / "deg_results.tsv", out_dir / "deg_summary.json",
                                      args.counts, args.coldata)
    # copy baseline to repro dir too
    base_sha2 = write_scenario_outputs(base, repro_dir / "baseline.tsv", repro_dir / "baseline.json",
                                       args.counts, args.coldata)
    assert base_sha == base_sha2
    scenarios = []

    def add_scenario(name, res, description):
        nonlocal base
        path = repro_dir / f"{name}.tsv"
        sha = write_scenario_outputs(res, path, repro_dir / f"{name}.json", args.counts, args.coldata)
        cmp = compare_results_gpu(base, res)
        ev = evaluate_pass(sha == base_sha, cmp)
        rec = {"name": name, "description": description, "output_sha256": sha,
               "sha256_matches_baseline": sha == base_sha, "metrics": cmp,
               "evaluation": ev,
               "thresholds": res.get("thresholds", {}),
               "n_converged": res["n_converged"],
               "n_convergence_failed": res["n_convergence_failed"],
               "residual_summary": res["residual_summary"],
               "runtime": res["runtime"]}
        scenarios.append(rec)
        print(f"[suite] {name}: sha_match={sha == base_sha} pass={ev['pass']} "
              f"maxdiff_lfc={cmp.get('max_abs_diff', {}).get('lfc') if cmp.get('compared') else None}", flush=True)
        del res
        torch.cuda.empty_cache()
        return rec

    # T0 repeat (fresh load and run)
    g2, c2, s2 = load_dataset(args.counts, args.coldata)
    rep = run_pipeline_gpu(g2, c2, s2, args.contrast, args, chunk_size=args.chunk_size)
    add_scenario("repeat", rep, "independent reload + rerun on identical input")
    del g2, c2, s2

    # T1 sample permutations
    for seed in [int(x) for x in args.perm_sample_seeds.split(",") if x]:
        ids = list(range(len(base_counts[0])))
        random.Random(seed).shuffle(ids)
        # permute rows/cols and coldata order
        pg = list(base_gene)
        pc = [[row[j] for j in ids] for row in base_counts]
        ps = [base_samples[j] for j in ids]
        r = run_pipeline_gpu(pg, pc, ps, args.contrast, args, chunk_size=args.chunk_size)
        add_scenario(f"sample_perm_seed{seed}", r, f"sample/column permutation seed={seed} (loader canonicalizes by sample id)")

    # T2 gene row permutations
    for seed in [int(x) for x in args.perm_row_seeds.split(",") if x]:
        idx = list(range(len(base_gene)))
        random.Random(seed).shuffle(idx)
        pg = [base_gene[i] for i in idx]
        pc = [base_counts[i] for i in idx]
        ps = list(base_samples)
        r = run_pipeline_gpu(pg, pc, ps, args.contrast, args, chunk_size=args.chunk_size)
        add_scenario(f"row_perm_seed{seed}", r, f"gene row permutation seed={seed} (loader canonicalizes by gene_id)")

    # T3 gene chunk splits
    for cs in [int(x) for x in args.chunk_sizes.split(",") if x]:
        r = run_pipeline_gpu(base_gene, base_counts, base_samples, args.contrast, args,
                             chunk_size=cs)
        add_scenario(f"chunk_{cs}", r, f"gene chunk size {cs}")

    # T4 checkpoint stop/resume
    ckdir = repro_dir / "checkpoint_resume_ckpt"
    r_stop = run_pipeline_gpu(base_gene, base_counts, base_samples, args.contrast, args,
                              chunk_size=args.chunk_size, checkpoint_dir=str(ckdir), resume=False,
                              stop_after_chunks=args.resume_chunks)
    if r_stop.get("status") != "checkpoint_stopped":
        raise SystemExit(f"checkpoint did not stop: {r_stop}")
    r_res = run_pipeline_gpu(base_gene, base_counts, base_samples, args.contrast, args,
                             chunk_size=args.chunk_size, checkpoint_dir=str(ckdir), resume=True)
    rec = add_scenario("checkpoint_resume", r_res,
                       f"intentional chunk-boundary stop after {args.resume_chunks} chunks (exit-style partial) then --resume; not SIGKILL")
    rec["checkpoint_stop_info"] = r_stop

    summary = {
        "suite": True,
        "baseline": {
            "output_sha256": base_sha,
            "n_input_genes": base["n_input_genes"], "n_tested_genes": base["n_tested_genes"],
            "n_converged": base["n_converged"], "n_convergence_failed": base["n_convergence_failed"],
            "n_nonfinite_flagged": base["n_nonfinite_flagged"],
            "thresholds": base["thresholds"],
            "norm_info": base["norm_info"], "eb_info": base["eb_info"], "prior_params": base["prior_params"],
            "residual_summary": base["residual_summary"], "runtime": base["runtime"],
            "config": base["config"], "sample_ids": base["sample_ids"], "conditions": base["conditions"],
            "input": {"counts": str(args.counts), "coldata": str(args.coldata),
                      "counts_sha256": sha256_file(args.counts),
                      "coldata_sha256": sha256_file(args.coldata)},
        },
        "all_scenarios_pass": all(s["evaluation"]["pass"] for s in scenarios),
        "scenarios_passed": sum(1 for s in scenarios if s["evaluation"]["pass"]),
        "scenarios_total": len(scenarios),
        "scenarios": scenarios,
        "suite_wall_s": round(time.time() - t0, 3),
    }
    with open(repro_dir / "repro_metrics.json", "w") as fh:
        json.dump(summary, fh, indent=2)
    # compact TSV of metrics
    with open(repro_dir / "repro_metrics.tsv", "w") as fh:
        fh.write("scenario\tsha_match\tmaxdiff_log2FC\tmaxdiff_padj\tr_log2FC\tr_logp\ttop100_jaccard\ttop500_jaccard\ttop1000_jaccard\tFDR0.05_jaccard\tFDR0.01_jaccard\tresid_maxdiff\tpass\tfailed\n")
        for s in scenarios:
            m = s["metrics"]
            rmax = max([v for v in m["residual_summary_max_abs_diff"].values() if v is not None] or [0.0])
            fh.write("\t".join([
                s["name"], str(s["sha256_matches_baseline"]),
                f"{m['max_abs_diff']['lfc']:.12g}", f"{m['max_abs_diff']['padj']:.12g}",
                f"{m['pearson_log2FC']:.12g}" if m["pearson_log2FC"] is not None else "NA",
                f"{m['pearson_neglog10p']:.12g}" if m["pearson_neglog10p"] is not None else "NA",
                f"{m['topN_padj']['100']['jaccard']:.12g}", f"{m['topN_padj']['500']['jaccard']:.12g}",
                f"{m['topN_padj']['1000']['jaccard']:.12g}",
                f"{m['significant_sets']['0.05']['jaccard']:.12g}",
                f"{m['significant_sets']['0.01']['jaccard']:.12g}",
                f"{rmax:.12g}", str(s["evaluation"]["pass"]),
                ",".join(s["evaluation"]["failed_criteria"]) or "NONE",
            ]) + "\n")
    print(f"[suite] done pass={summary['scenarios_passed']}/{summary['scenarios_total']} wall={summary['suite_wall_s']}s", flush=True)
    return 0


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser():
    p = argparse.ArgumentParser(description="GPU-first bulk DEG + reproducibility harness")
    p.add_argument("--counts", required=True)
    p.add_argument("--coldata", required=True)
    p.add_argument("--contrast", required=True, help="condition:treated:reference")
    p.add_argument("--min-total-count", type=float, default=10.0)
    p.add_argument("--max-iter", type=int, default=60)
    p.add_argument("--tol", type=float, default=1e-8)
    p.add_argument("--trend-bins", type=int, default=20)
    p.add_argument("--chunk-size", type=int, default=4096)
    p.add_argument("--device", default="rocm", choices=["rocm", "cuda"])
    p.add_argument("--out-dir", default=None)
    p.add_argument("--json-out", default=None)
    p.add_argument("--tsv-out", default=None)
    p.add_argument("--repro-suite", action="store_true")
    p.add_argument("--repro-dir", default=None)
    p.add_argument("--perm-sample-seeds", default="1,2,3,4,5")
    p.add_argument("--perm-row-seeds", default="1,2,3")
    p.add_argument("--chunk-sizes", default="256,1024")
    p.add_argument("--resume-chunks", type=int, default=2)
    p.add_argument("--checkpoint-dir", default=None)
    p.add_argument("--resume", action="store_true")
    p.add_argument("--stop-after-chunks", type=int, default=None)
    return p


def main(argv=None):
    args = build_parser().parse_args(argv)
    if args.repro_suite:
        if not args.repro_dir:
            raise SystemExit("--repro-suite needs --repro-dir")
        return run_suite(args)
    gene_ids, counts, samples = load_dataset(args.counts, args.coldata)
    res = run_pipeline_gpu(gene_ids, counts, samples, args.contrast, args,
                           chunk_size=args.chunk_size, checkpoint_dir=args.checkpoint_dir,
                           resume=args.resume, stop_after_chunks=args.stop_after_chunks)
    if res.get("status") == "checkpoint_stopped":
        print(json.dumps(res))
        return 75
    out_dir = Path(args.out_dir) if args.out_dir else Path(".")
    out_dir.mkdir(parents=True, exist_ok=True)
    tsv_path = args.tsv_out or str(out_dir / "deg_results.tsv")
    json_path = args.json_out or str(out_dir / "deg_summary.json")
    sha = write_scenario_outputs(res, tsv_path, json_path, args.counts, args.coldata)
    print(json.dumps({"status": "ok", "output_tsv": tsv_path, "output_tsv_sha256": sha,
                      "n_tested_genes": res["n_tested_genes"],
                      "n_converged": res["n_converged"],
                      "thresholds": res["thresholds"],
                      "pipeline_wall_s": res["runtime"]["pipeline_wall_s"]}))
    return 0


if __name__ == "__main__":
    sys.exit(main())
