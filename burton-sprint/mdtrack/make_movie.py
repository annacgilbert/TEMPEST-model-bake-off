#!/usr/bin/env python3
"""
make_movie.py -- render an mdtrack.py output file as an mp4 movie.

Left panel : 3D view with short trails (colour = particle ID, fixed over time,
             so the same colour is the same particle in every frame).
Right panel: x-y projection, roughly what a camera looking down z would see.

Usage
-----
  python make_movie.py traj.npz                       # writes traj.mp4
  python make_movie.py traj.npz --comoving            # follow the blob's centre
  python make_movie.py traj.npz --trail 15 --fps 24 --stride 2 --out movie.mp4

Requires matplotlib and ffmpeg on the PATH.
"""
import argparse
import json

import matplotlib
matplotlib.use("Agg")                     # render off-screen
import matplotlib.pyplot as plt
from matplotlib.animation import FFMpegWriter, FuncAnimation
import numpy as np


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("file", help="npz file written by mdtrack.py")
    ap.add_argument("--out", default=None, help="output mp4 (default: <file>.mp4)")
    ap.add_argument("--trail", type=int, default=8, help="trail length in frames")
    ap.add_argument("--fps", type=int, default=30, help="frames per second")
    ap.add_argument("--stride", type=int, default=1, help="use every k-th snapshot")
    ap.add_argument("--pad", type=float, default=2.0, help="margin around the data")
    ap.add_argument("--comoving", action="store_true",
                    help="subtract the median x position so the view follows the blob")
    a = ap.parse_args()

    # ---- load data ----
    d = np.load(a.file)
    p = json.loads(str(d["params"]))
    t = d["t"][::a.stride]
    x = d["x"][::a.stride].copy()
    Tk = d["T_kin"][::a.stride]
    n, N, _ = x.shape
    out = a.out or a.file.rsplit(".", 1)[0] + ".mp4"
    if a.comoving:
        x[:, :, 0] -= np.median(x[:, :, 0], axis=1)[:, None]

    # ---- fixed axis limits for the whole movie ----
    # 1st-99th percentiles, so a few evaporated particles do not shrink the view.
    lo = np.percentile(x.reshape(-1, 3), 1, axis=0) - a.pad
    hi = np.percentile(x.reshape(-1, 3), 99, axis=0) + a.pad
    if p["tube"]:
        lo[1:] = np.minimum(lo[1:], -p["R_tube"] - a.pad)
        hi[1:] = np.maximum(hi[1:], p["R_tube"] + a.pad)

    colors = plt.cm.turbo(np.linspace(0, 1, N))
    fig = plt.figure(figsize=(13, 5.2), dpi=110)
    ax3 = fig.add_subplot(1, 2, 1, projection="3d")
    ax2 = fig.add_subplot(1, 2, 2)

    def tube_wire(ax):
        """Light rings showing the tube wall in the 3D panel."""
        if not p["tube"]:
            return
        th = np.linspace(0, 2 * np.pi, 60)
        R = p["R_tube"]
        for xc in np.linspace(lo[0], hi[0], 6):
            ax.plot(np.full_like(th, xc), R * np.cos(th), R * np.sin(th),
                    color="0.75", lw=0.5)

    def draw(k):
        """Draw frame k: trails over the last a.trail frames, then the particles."""
        ax3.cla(); ax2.cla()
        seg = x[max(0, k - a.trail):k + 1]
        for i in range(N):
            ax3.plot(seg[:, i, 0], seg[:, i, 1], seg[:, i, 2],
                     color=colors[i], lw=0.6, alpha=0.5)
            ax2.plot(seg[:, i, 0], seg[:, i, 1], color=colors[i], lw=0.6, alpha=0.5)
        ax3.scatter(x[k, :, 0], x[k, :, 1], x[k, :, 2], c=colors, s=8)
        ax2.scatter(x[k, :, 0], x[k, :, 1], c=colors, s=6)
        tube_wire(ax3)
        if p["tube"]:
            for s in (-1, 1):
                ax2.axhline(s * p["R_tube"], color="0.6", lw=0.8, ls="--")
        ax3.set_xlim(lo[0], hi[0]); ax3.set_ylim(lo[1], hi[1]); ax3.set_zlim(lo[2], hi[2])
        ax3.set_box_aspect(hi - lo)
        ax3.set_xlabel("x" + (" − median" if a.comoving else "")); ax3.set_ylabel("y"); ax3.set_zlabel("z")
        ax2.set_xlim(lo[0], hi[0]); ax2.set_ylim(lo[1], hi[1]); ax2.set_aspect("equal")
        ax2.set_xlabel("x" + (" − median" if a.comoving else "")); ax2.set_ylabel("y")
        ax2.set_title("x–y projection")
        fig.suptitle(f"N={N}  {p['potential']}  T={p['T']}  γ={p['gamma']}  "
                     f"flow={p['flow']}  drift={p['drift']}  tube={p['tube']}     "
                     f"t = {t[k]:7.2f}   T_kin = {Tk[k]:.3f}", fontsize=10)

    anim = FuncAnimation(fig, draw, frames=n)
    anim.save(out, writer=FFMpegWriter(fps=a.fps, bitrate=2400,
                                       extra_args=["-preset", "veryfast"]))
    print("wrote", out)


if __name__ == "__main__":
    main()
