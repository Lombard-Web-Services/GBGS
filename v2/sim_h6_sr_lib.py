#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""sim_h6_sr_lib.py — utilitaires partagés (symétrie, dépliage local, KDE)."""
import numpy as np


def d2_key(pts):
    """clé canonique d'un nuage sous le groupe D2 (symétries du stade)"""
    P = np.asarray(pts, float)
    cands = []
    for sx in (1, -1):
        for sy in (1, -1):
            Q = np.stack([sx * P[:, 0], sy * P[:, 1]], 1)
            cands.append(tuple(sorted(tuple(np.round(p, 4)) for p in Q)))
    return min(cands)


def lev(a, b):
    m, n = len(a), len(b)
    prev = list(range(n + 1))
    for i in range(1, m + 1):
        cur = [i] + [0] * n
        for j in range(1, n + 1):
            cur[j] = min(prev[j] + 1, cur[j - 1] + 1,
                         prev[j - 1] + (a[i - 1] != b[j - 1]))
        prev = cur
    return prev[n]


def cyclic_edit(a, b):
    best = 10 ** 9
    for k in range(len(a)):
        ra = a[k:] + a[:k]
        for t in range(len(b)):
            rb = b[t:] + b[:t]
            best = min(best, lev(ra, rb))
            if best == 0:
                return 0
    return best


def local_unfold(vals, k=41, deg=3):
    """dépliage par régression polynomiale glissante (fenêtre de k points)"""
    v = np.sort(np.asarray(vals, float))
    n = len(v)
    E = np.empty(n)
    idx = np.arange(n)
    for i in range(n):
        lo = max(0, i - k // 2)
        hi = min(n, i + k // 2 + 1)
        if hi - lo < deg + 2:
            lo, hi = 0, min(n, deg + 2)
        c = np.polyfit(v[lo:hi], idx[lo:hi], deg)
        E[i] = np.polyval(c, v[i])
    return E


def kde_sample(rng, samples, n_draw, bw=None, bw_factor=1.0):
    """tirage i.i.d. d'une KDE gaussienne sur l'échantillon donné"""
    s = np.asarray(samples, float)
    if bw is None:
        sd = s.std()
        iqr = np.subtract(*np.percentile(s, [75, 25]))
        sigma = min(sd, iqr / 1.349) if iqr > 0 else sd
        bw = 0.9 * max(sigma, 1e-6) * len(s) ** (-0.2)
        bw = max(bw, 1e-4)
    bw = bw * bw_factor
    pick = rng.integers(0, len(s), n_draw)
    return s[pick] + rng.normal(0, bw, n_draw)
