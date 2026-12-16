"""Swap step: let a placed water be replaced by two.

The published placement walks the points from the highest probability down and keeps a point unless
a kept one lies within the minimum spacing. One high point between two real sites then blocks both.
The network itself is rarely the problem: 96-99% of internal crystal waters have a point within 1 A
that scores p >= 0.5 (results_wctx/why_missed.md).

Starting from the published placement at threshold t, repeat until nothing changes:

  swap 1 for 2   replace a placed water by two points that it alone was blocking, if they are
                 2.4 A apart and p_a + p_b - p_placed > t_swap
  swap 1 for 1   replace it by a better point that it alone was blocking
  fill           place any point left unblocked

With t_swap = t this is a local search for the set of waters, 2.4 A apart, with the largest summed
p - t. That splits too many single waters in two (results_wctx/swap_tune.md), so t_swap is set
higher: 0.98, chosen on X-ray folds f0-f1 only (wctx.py swaptune).

No model is retrained; the scores are the cached ones of any model (followup.py / wctx.py score).
Used by wctx.py (pipelines of kind "swap").
"""
import os
import sys

import numpy as np
from scipy.spatial import cKDTree

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from followup import MIN_SEP  # noqa: E402


def joint_place(xyz, p, t=0.5, r=MIN_SEP, moves=("2for1", "1for1"), stats=None, t_swap=None):
    """indices of the placed points (into xyz); every pair is more than r apart.
    t_swap: threshold used to value a 1-for-2 swap (default t). Higher = only split when both new waters are confident."""
    V = np.flatnonzero(p >= t)
    if len(V) == 0:
        return V
    w = p[V].astype(np.float64) - t
    extra = 0.0 if t_swap is None else t_swap - t  # p_a + p_b - t_swap > p_v  <=>  w_a + w_b > w_v + (t_swap - t)
    X = np.asarray(xyz[V], np.float64)
    tree = cKDTree(X)
    inS = np.zeros(len(V), bool)
    cnt = np.zeros(len(V), np.int32)  # placed waters within r of each point, itself included

    def nb(v):
        return np.array(tree.query_ball_point(X[v], r))

    def add(v):
        inS[v] = True
        cnt[nb(v)] += 1

    for v in np.argsort(-w, kind="stable"):  # the published placement at this threshold
        if cnt[v] == 0:
            add(v)
    n_swap = {"2for1": 0, "1for1": 0}
    queue = list(np.flatnonzero(inS)[np.argsort(w[inS])])
    while queue and moves:
        v = queue.pop()
        if not inS[v]:
            continue
        N = nb(v)
        U = N[(cnt[N] == 1) & ~inS[N]]  # points that v alone blocks
        if len(U) == 0:
            continue
        new = None
        if "2for1" in moves and len(U) >= 2:
            D = np.linalg.norm(X[U][:, None, :] - X[U][None, :, :], axis=2)
            S = np.where(D > r, w[U][:, None] + w[U][None, :], -np.inf)
            k = int(np.argmax(S))
            i, j = divmod(k, len(U))
            if S[i, j] > w[v] + extra + 1e-9:
                new = [U[i], U[j]]
                n_swap["2for1"] += 1
        if new is None and "1for1" in moves and w[U].max() > w[v] + 1e-9:
            new = [U[int(np.argmax(w[U]))]]
            n_swap["1for1"] += 1
        if new is None:
            continue
        inS[v] = False
        cnt[N] -= 1
        for u in new:
            add(u)
        for u in N[np.argsort(-w[N], kind="stable")]:  # anything v was blocking that is now free
            if cnt[u] == 0:
                add(u)
        near = np.array(tree.query_ball_point(X[v], 2 * r + 1e-6))
        queue.extend(near[inS[near]].tolist())
    if stats is not None:
        for k in n_swap:
            stats[k] = stats.get(k, 0) + n_swap[k]
    return V[inS]
