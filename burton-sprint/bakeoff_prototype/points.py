#!/usr/bin/env python3
"""Prototype for the point level of the tracking bake-off.

Holds the degradation that defines the tiers, the scorer, and the reference
linker, and prints the gates and the reference baseline table of
docs/TRACKING_BAKEOFF.md. It is a prototype, not the sprint's scoring
harness: it scores one built-in linker and writes no submission files.

    python points.py <dir>      # <dir> holds <case>_s101.npz from mdtrack

Needs NumPy and SciPy.
"""
import sys

import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

GAP = 3                                   # longest gap, in frames, of a true link
SIGMA = np.array([0.05, 0.05, 0.10])
TIERS = {                                 # stride, sigma, p_miss, p_spur
    "A": (1, 0 * SIGMA, 0.0, 0.0),
    "B": (1, SIGMA, 0.02, 0.02),
    "C": (2, SIGMA, 0.02, 0.02),
    "D": (4, SIGMA, 0.02, 0.02),
}
CASES = ["free_cold", "free_hot", "tube_poiseuille", "yukawa_tube"]
CUTOFFS = (0.5, 0.75, 1.0, 1.5, 2.5)


def degrade(x, stride, sigma, p_miss, p_spur, seed):
    """x: mdtrack positions (n_snap, N, 3). Returns frame, xyz, true_id."""
    rng = np.random.default_rng(seed)
    x = x[::stride]; K, N, _ = x.shape
    fr, pos, tid = [], [], []
    for k in range(K):
        det = rng.random(N) >= p_miss                       # missed detections
        xm = x[k, det] + rng.normal(0, 1, (det.sum(), 3)) * sigma
        ns = rng.poisson(p_spur * N)                        # spurious points,
        src = rng.integers(0, N, ns)                        # each near a real
        xs = x[k, src] + rng.normal(0, 1.0, (ns, 3))        # particle
        P = np.vstack([xm, xs])
        T = np.concatenate([np.flatnonzero(det), -np.ones(ns, int)])
        o = rng.permutation(len(P))                         # shuffle rows
        fr.append(np.full(len(P), k)); pos.append(P[o]); tid.append(T[o])
    return np.concatenate(fr), np.vstack(pos), np.concatenate(tid)


def links(frame, label):
    """Consecutive rows within each label >= 0, as row-index arrays (a, b)."""
    idx = np.flatnonzero(label >= 0)
    o = idx[np.lexsort((frame[idx], label[idx]))]
    same = label[o[1:]] == label[o[:-1]]
    return o[:-1][same], o[1:][same]


def hard_links(frame, pos, true_id):
    """True links between successive frames, and which of them are hard: some
    other detection in the later frame is nearer to the earlier point than
    its true partner."""
    ta, tb = links(frame, true_id)
    keep = frame[tb] - frame[ta] == 1
    ta, tb = ta[keep], tb[keep]
    hard = np.zeros(len(ta), bool)
    for f in np.unique(frame[tb]):
        m = frame[tb] == f
        rows = np.flatnonzero(frame == f)
        _, j = cKDTree(pos[rows]).query(pos[ta[m]])
        hard[m] = rows[j] != tb[m]
    return ta, tb, hard


def score(frame, true_id, track_id, pos=None):
    """Point-level metrics. `pos` is needed only for the hard-link metrics."""
    M = len(frame)
    ta, tb = links(frame, true_id)
    keep = frame[tb] - frame[ta] <= GAP
    true = set((ta[keep] * M + tb[keep]).tolist())

    sa, sb = links(frame, track_id)
    if np.any(frame[sb] <= frame[sa]):
        raise ValueError("a track holds two rows of one frame")
    same = (true_id[sa] == true_id[sb]) & (true_id[sa] >= 0)
    key = sa * M + sb
    correct = np.array([k in true for k in key.tolist()], bool)
    long_gap = frame[sb] - frame[sa] > GAP
    false = ~correct & ~(same & long_gap)        # same particle, long gap: ignored
    swaps = int((~same).sum())

    tp, fp = int(correct.sum()), int(false.sum())
    prec = tp / (tp + fp) if tp + fp else 0.0
    rec = tp / len(true) if true else 0.0
    f1 = 2 * prec * rec / (prec + rec) if tp else 0.0

    cov = []
    for i in np.unique(true_id[true_id >= 0]):
        s = track_id[true_id == i]
        s = s[s >= 0]
        cov.append(np.bincount(s).max() / (true_id == i).sum() if len(s) else 0.0)

    out = dict(precision=prec, recall=rec, f1=f1, swaps=swaps,
               breaks=len(true) - tp, coverage=float(np.mean(cov)),
               n_true_links=len(true))
    if pos is not None:
        ha, hb, hard = hard_links(frame, pos, true_id)
        got = set(key[correct].tolist())
        hk = (ha[hard] * M + hb[hard]).tolist()
        out["hard_fraction"] = float(hard.mean())
        out["hard_recall"] = float(np.mean([k in got for k in hk])) if hk else float("nan")
    return out


def nn_link(frame, pos, cutoff):
    """Reference linker: frame-to-frame assignment on squared distance, no
    link longer than `cutoff`, no memory across missed frames."""
    track = -np.ones(len(frame), int)
    nxt = 0
    K = frame.max() + 1
    order = np.argsort(frame, kind="stable")
    bounds = np.searchsorted(frame[order], np.arange(K + 1))
    prev = None
    for k in range(K):
        rows = order[bounds[k]:bounds[k + 1]]
        if prev is not None and len(prev) and len(rows):
            D = cdist(pos[prev], pos[rows])
            i, j = linear_sum_assignment(np.where(D < cutoff, D**2, 1e6))
            ok = D[i, j] < cutoff
            track[rows[j[ok]]] = track[prev[i[ok]]]
        new = track[rows] < 0
        track[rows[new]] = nxt + np.arange(new.sum())
        nxt += new.sum()
        prev = rows
    return track


def toy_gate():
    """The five hand-checkable cases of the scorer gate."""
    frame = np.array([0, 1, 2, 3, 0, 1, 2, 3])
    tid = np.array([0, 0, 0, 0, 1, 1, 1, 1])
    f5, t5 = np.append(frame, 4), np.append(tid, -1)
    cases = [                                # name, frame, truth, submission, expected
        ("truth", frame, tid, tid.copy(), (1, 1, 1, 0, 0, 1)),
        ("exchanged from frame 2", frame, tid, np.array([0, 0, 1, 1, 1, 1, 0, 0]),
         (2 / 3, 2 / 3, 2 / 3, 2, 2, 0.5)),
        ("every row its own track", frame, tid, np.arange(8), (0, 0, 0, 0, 6, 0.25)),
        ("frame-2 row rejected", frame, tid, np.array([0, 0, -1, 0, 1, 1, 1, 1]),
         (0.8, 2 / 3, 8 / 11, 0, 2, 0.875)),
        ("spurious point added", f5, t5, np.append(tid, 0), (6 / 7, 1, 12 / 13, 1, 0, 1)),
    ]
    ok = True
    for name, f, t, sub, want in cases:
        r = score(f, t, sub)
        got = (r["precision"], r["recall"], r["f1"], r["swaps"], r["breaks"], r["coverage"])
        good = np.allclose(got, want)
        ok &= good
        print(f"[{'PASS' if good else 'FAIL'}] toy: {name}: "
              f"P={got[0]:.3f} R={got[1]:.3f} F1={got[2]:.3f} swaps={got[3]} "
              f"breaks={got[4]} coverage={got[5]:.3f}")
    return ok


def main(run_dir, seed=101):
    ok = toy_gate()
    print("\n| Case | Tier | Rows | Hard-link fraction | Cutoff | Link F1 | Swaps "
          "| Breaks | Coverage | Hard-link recall |")
    print("|---|---|---|---|---|---|---|---|---|---|")
    for case in CASES:
        x = np.load(f"{run_dir}/{case}_s{seed}.npz")["x"]
        for tier, (stride, sigma, p_miss, p_spur) in TIERS.items():
            frame, pos, tid = degrade(x, stride, sigma, p_miss, p_spur, seed)
            best = None
            for c in CUTOFFS:                # best cutoff on this same file
                r = score(frame, tid, nn_link(frame, pos, c), pos)
                if best is None or r["f1"] > best[0]["f1"]:
                    best = (r, c)
            r, c = best
            print(f"| {case} | {tier} | {len(frame)} | {r['hard_fraction']:.3f} | {c} "
                  f"| {r['f1']:.3f} | {r['swaps']} | {r['breaks']} "
                  f"| {r['coverage']:.3f} | {r['hard_recall']:.2f} |", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    raise SystemExit(main(sys.argv[1]))
