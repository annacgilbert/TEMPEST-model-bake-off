#!/usr/bin/env python3
"""Prototype for the image level of the tracking bake-off.

Runs the reference detector and the reference linker on one directory of
rendered sweeps (from burton_sprint.synth_images, with its truth.npz), scores
them by the image-level rules of docs/TRACKING_BAKEOFF.md, prints the metrics,
and saves them as baseline_metrics.json in that directory. It is a prototype,
not the sprint's scoring harness.

    python images.py <sweep_dir> <threshold>     # 40 for bright, 10 for dim

Needs NumPy and SciPy.
"""
import json
import sys
import time

import numpy as np
from scipy import ndimage as ndi
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist

from points import CUTOFFS, GAP, links, nn_link

MATCH = 3.0                               # matching cutoff, pixels


def detect(img, threshold):
    """Reference detector: smooth, 3D local maxima above `threshold` counts,
    intensity centroid in a 7 x 7 x 3 window. `img` is background-subtracted,
    shape (slices, rows, cols). Returns (n, 3) as x_px, y_px, z_sl."""
    sm = ndi.gaussian_filter(img, (0.5, 1.0, 1.0))
    peaks = (sm == ndi.maximum_filter(sm, size=(3, 5, 5))) & (sm > threshold)
    det = []
    for s, r, c in np.argwhere(peaks):
        s0, s1 = max(s - 1, 0), min(s + 2, img.shape[0])
        r0, r1 = max(r - 3, 0), min(r + 4, img.shape[1])
        c0, c1 = max(c - 3, 0), min(c + 4, img.shape[2])
        w = np.clip(img[s0:s1, r0:r1, c0:c1], 0, None)
        m = w.sum()
        if m <= 0:
            continue
        ss, rr, cc = np.mgrid[s0:s1, r0:r1, c0:c1]
        det.append([(cc * w).sum() / m, (rr * w).sum() / m, (ss * w).sum() / m])
    return np.array(det).reshape(-1, 3)


def match(det, true_pix, ids, scale):
    """One-to-one match of detections to in-view particles `ids`; distance in
    pixels with z scaled, none beyond MATCH. Returns a true id per detection,
    -1 for spurious."""
    tid = -np.ones(len(det), int)
    if len(det) and len(ids):
        D = cdist(true_pix[ids] * scale, det * scale)
        i, j = linear_sum_assignment(np.where(D < MATCH, D, 1e6))
        ok = D[i, j] < MATCH
        tid[j[ok]] = ids[i[ok]]
    return tid


def true_and_hard_links(pix, in_view, scale):
    """True links: consecutive in-view appearances of a particle at most GAP
    sweeps apart. Hard links: true links between successive sweeps whose
    earlier position is nearer to another in-view particle of the later sweep."""
    K, N = in_view.shape
    true, hard = set(), set()
    for i in range(N):
        f = np.flatnonzero(in_view[:, i])
        for a, b in zip(f[:-1], f[1:]):
            if b - a <= GAP:
                true.add((i, int(a), int(b)))
    for k in range(K - 1):
        a = np.flatnonzero(in_view[k] & in_view[k + 1])
        b = np.flatnonzero(in_view[k + 1])
        if len(a) == 0:
            continue
        _, j = cKDTree(pix[k + 1, b] * scale).query(pix[k, a] * scale)
        for i in a[b[j] != a]:
            hard.add((int(i), k, k + 1))
    return true, hard


def score_links(frame, tid, track, in_view, true, hard):
    detected = set(zip(tid[tid >= 0].tolist(), frame[tid >= 0].tolist()))
    tp = fp = swaps = 0
    got = set()
    for a, b in zip(*links(frame, track)):
        i, fa, fb = int(tid[a]), int(frame[a]), int(frame[b])
        if i >= 0 and tid[b] == i:
            if (i, fa, fb) in true:
                tp += 1
                got.add((i, fa, fb))
            elif fb - fa > GAP:
                pass                                   # long gap: ignored
            elif any((i, f) in detected for f in range(fa + 1, fb)):
                fp += 1                                # skipped a detection
            # else: bridged only missed detections: ignored
        else:
            fp += 1
            swaps += 1
    prec = tp / (tp + fp) if tp + fp else 0.0
    rec = tp / len(true) if true else 0.0
    cov = []
    for i in range(in_view.shape[1]):
        n = in_view[:, i].sum()
        if n:
            s = track[tid == i]
            cov.append(np.bincount(s).max() / n if len(s) else 0.0)
    return dict(link_f1=2 * prec * rec / (prec + rec) if tp else 0.0,
                link_precision=prec, link_recall=rec, swaps=swaps,
                breaks=len(true) - tp, coverage=float(np.mean(cov)),
                hard_recall=len(got & hard) / max(len(hard), 1))


def main(sweep_dir, threshold):
    meta = json.load(open(f"{sweep_dir}/meta.json"))
    cam, K = meta["camera"], meta["n_frames"]
    truth = np.load(f"{sweep_dir}/truth.npz")
    pix, in_view = truth["pix"], truth["in_view"]
    scale = np.array([1.0, 1.0, cam["dz"] / cam["px"]])

    t0 = time.time()
    fr, pos, tid = [], [], []
    for k in range(K):
        img = np.load(f"{sweep_dir}/frames/frame_{k:04d}.npz")["img"]
        det = detect(img.astype(float) - cam["background"], threshold)
        fr.append(np.full(len(det), k))
        pos.append(det)
        tid.append(match(det, pix[k], np.flatnonzero(in_view[k]), scale))
    frame, pos, tid = np.concatenate(fr), np.vstack(pos), np.concatenate(tid)
    t_detect = time.time() - t0

    m = tid >= 0
    err = pos[m] - pix[frame[m], tid[m]]
    out = dict(
        threshold=threshold, sweeps=K,
        in_view_first=int(in_view[0].sum()), in_view_last=int(in_view[-1].sum()),
        detection_recall=float(m.sum() / in_view.sum()),
        detection_precision=float(m.mean()),
        rms_x_px=float(np.sqrt((err[:, 0] ** 2).mean())),
        rms_y_px=float(np.sqrt((err[:, 1] ** 2).mean())),
        rms_z_slices=float(np.sqrt((err[:, 2] ** 2).mean())),
        # share of estimates within 0.1 of a pixel or slice centre; 0.2 if unbiased
        central_fifth_xyz=[float((np.abs((pos[:, a] + 0.5) % 1 - 0.5) < 0.1).mean())
                           for a in range(3)],
        seconds_detect=t_detect)

    true, hard = true_and_hard_links(pix, in_view, scale)
    reduced = pos * [cam["px"], cam["px"], cam["dz"]]     # camera frame
    best = None
    for c in CUTOFFS:                                     # best cutoff on this file
        t0 = time.time()
        track = nn_link(frame, reduced, c)
        s = score_links(frame, tid, track, in_view, true, hard)
        if best is None or s["link_f1"] > best["link_f1"]:
            best = dict(s, cutoff=c, seconds_link=time.time() - t0)
    out.update(best, n_true_links=len(true),
               hard_fraction=len(hard) / max(len(true), 1))

    with open(f"{sweep_dir}/baseline_metrics.json", "w") as fh:
        json.dump(out, fh, indent=1)
    for key, val in out.items():
        print(f"{key}: {val:.4f}" if isinstance(val, float) else f"{key}: {val}")


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(sys.argv[1], float(sys.argv[2]))
