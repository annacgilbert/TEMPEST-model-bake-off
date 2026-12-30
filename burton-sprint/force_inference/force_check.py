"""Weak-form force inference (Algorithm 1 of the force-inference note) on simulated 15-particle runs.

Usage:  python3 force_check.py <data_dir> <out.json> [<extra_tracks_dir>]
<data_dir> is the data/ folder of github.com/JunlinYuan/tempest-ai-sprint-share (runs 1001-1008).
<extra_tracks_dir>, if given, holds more track sets as <name>/run_<r>/kinematics.npz in the same format
(for example Zhicheng's corrected lab-pipeline tracks, converted with that repository's tools).

Model for the sideways (x, y) force on particle i of size class s:
    m a_i = c_s - k_s x_i + w_s (z^ cross x_i) - gamma_s m v_i + sum_j pair(i, j)
Three pair bases are compared:
  radial   a reciprocal central force: screened-charge kernels and hat functions of the 3D distance, along the
           line of centres, per unordered class pair (51 columns). No wake and no height dependence;
  tensor   hat functions in sideways separation x hat functions in height difference x {1, mean height},
           per ordered class pair (864 columns);
  charges  screened point charges: a charge at j and a softened wake charge a distance h below j, on generic
           grids of screening length and h, times {1, z_i} x {1, z_j} for height-dependent charge,
           per ordered class pair (144 columns).
Scoring is leave-one-run-out. The fitted law is evaluated at the TRUE positions of the held-out run and compared
with the simulator's instantaneous forces from traj.npz (not case_truth.npz, whose forces are sweep averages).
"eqn" is the held-out misfit of the fitted equations themselves (it needs no true forces, but includes thermal noise).
"""
import sys, json, os, numpy as np

RUNS = list(range(1001, 1009))
H, STRIDE, QP = 8, 4, 4                    # test-function half-width (sweeps), window stride, power
DT = 0.005                                 # sweep interval, s
LAMS = [1e-8, 1e-6, 1e-4, 1e-3, 1e-2, 1e-1, 1.0]   # ridge grid, on unit-norm columns
ZS = 2e-4                                  # height scale, m
TRUE_DRAG = [0.71369, 1.1419]              # 1/s, from case_source.toml (used only to split the recorded drag)
KR = np.array([0, .25, .45, .65, .9, 1.2, 1.6, 2.1, 2.8, 3.7, 5, 7]) * 1e-3
KZ = np.array([-.6, -.35, -.2, -.1, 0, .1, .2, .35, .6]) * 1e-3
SCREEN = np.array([.25, .5, 1, 2, 4]) * 1e-3        # direct-charge screening lengths, m
WAKE_H = np.array([.15, .3]) * 1e-3                 # wake offsets below the particle, m
WAKE_SCREEN = np.array([.5, 2]) * 1e-3
CORE, WAKE_CORE = 5e-5, 2e-4                        # softening lengths, m
NFIELD = 8


def hats(r, K):
    B = np.zeros(r.shape + (len(K),))
    for q, c in enumerate(K):
        if q > 0:
            m = (r >= K[q-1]) & (r < c); B[m, q] = (r[m] - K[q-1]) / (c - K[q-1])
        if q < len(K) - 1:
            m = (r >= c) & (r <= K[q+1]); B[m, q] = (K[q+1] - r[m]) / (K[q+1] - c)
    return B


def pair_tensor(x, cls, zc):
    T, N, _ = x.shape; d = x[:, :, None] - x[:, None]; ok = ~np.eye(N, dtype=bool)[None]
    rho = np.linalg.norm(d[..., :2], axis=-1); e = d[..., :2] / np.where(ok, rho, 1)[..., None]
    BR = hats(np.where(ok, rho, 1e9), KR); BZ = hats(np.clip(d[..., 2], KZ[0], KZ[-1]), KZ)
    zb = ((x[..., 2][:, :, None] + x[..., 2][:, None, :]) / 2 - zc) / ZS; cols = []
    for p in (0, 1):
        for a in (0, 1):
            for b in (0, 1):
                m = ((cls[:, None] == a) & (cls[None, :] == b))[None] * zb**p
                cols.append(np.einsum('tijq,tijz,tij,tijc->ticqz', BR, BZ, m, e, optimize=True).reshape(T, N, 2, -1))
    return np.concatenate(cols, -1)


def pair_charges(x, cls, zc):
    N = x.shape[1]; d = x[:, :, None] - x[:, None]; ok = ~np.eye(N, dtype=bool)[None]
    dh = np.where(ok[..., None], d[..., :2], 0.0); dz = d[..., 2]; r2h = (dh**2).sum(-1)
    def Y(r2, lam, c):
        r = np.sqrt(r2 + c**2); return np.exp(-r / lam) * (1 / r + 1 / lam) / r**2
    ker = [Y(r2h + dz**2, l, CORE) for l in SCREEN] + [Y(r2h + (dz + h)**2, l, WAKE_CORE) for h in WAKE_H for l in WAKE_SCREEN]
    z = (x[..., 2] - zc) / ZS; zi = z[:, :, None] + 0 * dz; zj = z[:, None, :] + 0 * dz; cols = []
    for K in ker:
        for p in (0, 1):
            for q in (0, 1):
                for a in (0, 1):
                    for b in (0, 1):
                        m = ((cls[:, None] == a) & (cls[None, :] == b))[None] * zi**p * zj**q * K
                        cols.append(np.einsum('tij,tijc->tic', m, dh))
    return np.stack(cols, -1)


def pair_radial(x, cls, zc):
    """Reciprocal central force: a function of 3D distance only, along the line of centres, per unordered class pair."""
    N = x.shape[1]; d = x[:, :, None] - x[:, None]; ok = ~np.eye(N, dtype=bool)[None]
    dh = np.where(ok[..., None], d[..., :2], 0.0); r = np.sqrt((d**2).sum(-1) + CORE**2)
    ker = [np.exp(-r / l) * (1 / r + 1 / l) / r**2 for l in SCREEN] + list(np.moveaxis(hats(np.where(ok, r, 1e9), KR) / r[..., None], -1, 0))
    cols = []
    for K in ker:
        for a, b in ((0, 0), (0, 1), (1, 1)):
            m = (((cls[:, None] == a) & (cls[None, :] == b)) | ((cls[:, None] == b) & (cls[None, :] == a)))[None] * K
            cols.append(np.einsum('tij,tijc->tic', m, dh))
    return np.stack(cols, -1)


PAIR = {"radial": pair_radial, "tensor": pair_tensor, "charges": pair_charges}


def features(basis, x, cls, valid, zc):
    """(T,N,2,NFIELD+npair). Missing particles are moved far away, so they contribute no pair force."""
    xs = np.nan_to_num(x).copy(); bad = np.argwhere(~valid)
    xs[~valid] = 0; xs[~valid, 0] = 1e3 * (1 + bad[:, 1])
    T, N = valid.shape; F = np.zeros((T, N, 2, NFIELD))
    for s in (0, 1):
        m = cls == s; F[:, m, 0, 4*s] = 1; F[:, m, 1, 4*s+1] = 1
        F[:, m, 0, 4*s+2] = -xs[:, m, 0]; F[:, m, 1, 4*s+2] = -xs[:, m, 1]
        F[:, m, 0, 4*s+3] = -xs[:, m, 1]; F[:, m, 1, 4*s+3] = xs[:, m, 0]
    out = np.concatenate([F, PAIR[basis](xs, cls, zc)], -1); out[~valid] = 0
    return out


def testfun():
    s = np.arange(-H, H + 1) / H
    return ((1 - s**2)**QP, QP * (1 - s**2)**(QP-1) * (-2*s) / H,
            (QP * (QP-1) * (1 - s**2)**(QP-2) * 4 * s**2 - 2 * QP * (1 - s**2)**(QP-1)) / H**2)


def weak_rows(basis, S, zc):
    """m int(x phi'') = int(Psi phi) theta + gamma_s m int(x phi'), one block per particle and window."""
    x, cls, mass, valid = S["x"], S["cls"], S["mass"], S["valid"]
    Psi = features(basis, x, cls, valid, zc); phi, d1, d2 = testfun(); A, b = [], []; T, N = valid.shape
    for c in range(H, T - H, STRIDE):
        sl = slice(c - H, c + H + 1)
        for i in range(N):
            if not valid[sl, i].all(): continue
            xi = x[sl, i, :2]; g = np.zeros((2, 2)); g[:, cls[i]] = mass[i] * (d1[:, None] * xi).sum(0)
            A.append(np.concatenate([(phi[:, None, None] * Psi[sl, i]).sum(0) * DT, g], 1))
            b.append(mass[i] * (d2[:, None] * xi).sum(0) / DT)
    return np.concatenate(A), np.concatenate(b)


def accel_rows(basis, S, zc):
    """m a = Psi theta - gamma m v with the repo's smoothed velocity and acceleration (0.08 s quadratic fit)."""
    x, cls, mass, valid = S["x"], S["cls"], S["mass"], S["valid"]
    Psi = features(basis, x, cls, valid, zc); A, b = [], []
    for i in range(valid.shape[1]):
        t = valid[:, i]
        if not t.any(): continue
        g = np.zeros((t.sum(), 2, 2)); g[:, :, cls[i]] = -mass[i] * S["v"][t, i, :2]
        A.append(np.concatenate([Psi[t, i], g], 2).reshape(-1, Psi.shape[-1] + 2)); b.append((mass[i] * S["a"][t, i, :2]).reshape(-1))
    return np.concatenate(A), np.concatenate(b)


def quad_smooth(x, half=8):
    s = np.arange(-half, half + 1); w = np.linalg.pinv(np.vander(s, 3, increasing=True))[0]; out = np.full_like(x, np.nan)
    for t in range(half, len(x) - half): out[t] = np.tensordot(w, x[t-half:t+half+1], axes=(0, 0))
    return out


def load_truth(data, r):
    J = np.load(f"{data}/run_{r}/traj.npz"); C = np.load(f"{data}/run_{r}/case_truth.npz"); i = np.searchsorted(J["t"], C["t"] - 1e-9)
    assert np.abs(J["x"][i] - C["xyz"]).max() == 0
    gam = np.array(TRUE_DRAG)[J["size_class"]]
    return dict(x=J["x"][i], cls=J["size_class"], mass=J["mass_kg"], valid=np.ones((len(i), 15), bool),
                f_pair=J["f_pair"][i][..., :2],
                f_field=(J["f_trap"][i] + J["f_drag"][i] + (J["mass_kg"] * gam)[None, :, None] * J["v"][i])[..., :2],
                rms={k: float(np.sqrt(np.nanmean(J[k][1:, :, :2]**2))) for k in ("f_pair", "f_trap", "f_drag", "f_thermal")})


def load_tracks(path, truth):
    """Tracker output. Size class and mass of each track are taken from the true particle it follows most."""
    K = np.load(path); x, val = K["x"], K["valid"].copy()
    cls = np.zeros(x.shape[1], int); mass = np.ones(x.shape[1]); mixed = 0
    for j in range(x.shape[1]):
        vj = val[:, j]
        if vj.sum() < 2 * H + 1: val[:, j] = False; continue
        nn = np.linalg.norm(x[vj, j][:, None] - truth["x"][vj], axis=2).argmin(1); p = np.bincount(nn, minlength=15).argmax()
        mixed += int((nn != p).mean() > 0.02); cls[j] = truth["cls"][p]; mass[j] = truth["mass"][p]
    return dict(x=x, v=K["v"], a=K["a"], valid=val, cls=cls, mass=mass, mixed_identity_tracks=mixed)


def solve(A, b, lam):
    sc = np.linalg.norm(A, axis=0); sc[sc == 0] = 1; As = A / sc; G = As.T @ As
    return np.linalg.solve(G + lam * np.eye(len(G)), As.T @ b) / sc, np.linalg.eigvalsh(G)


def rel(p, y): return float(np.sqrt(((p - y)**2).sum() / (y**2).sum()))


def main(data, out_path, extra_dir=None):
    truth = {r: load_truth(data, r) for r in RUNS}; zc = float(np.mean([truth[r]["x"][..., 2].mean() for r in RUNS]))
    src = {r: dict(truth=truth[r], tool=load_tracks(f"{data}/run_{r}/ours/kinematics.npz", truth[r]),
                   lab=load_tracks(f"{data}/run_{r}/lab/kinematics.npz", truth[r])) for r in RUNS}
    extra = sorted(d for d in os.listdir(extra_dir) if os.path.isdir(f"{extra_dir}/{d}")) if extra_dir else []
    for e in extra:
        for r in RUNS: src[r][e] = load_tracks(f"{extra_dir}/{e}/run_{r}/kinematics.npz", truth[r])
    tracked = ["tool", "lab"] + extra
    for r in RUNS:
        xs = quad_smooth(truth[r]["x"]); src[r]["truth_smoothed"] = dict(truth[r], x=xs, valid=np.isfinite(xs).all(-1))
    rows = {}
    for basis in PAIR:
        EV = {r: features(basis, truth[r]["x"], truth[r]["cls"], truth[r]["valid"], zc) for r in RUNS}
        def evaluate(th, r):
            fp = EV[r][..., NFIELD:] @ th[NFIELD:-2]; ff = EV[r][..., :NFIELD] @ th[:NFIELD]; tp, tf = truth[r]["f_pair"], truth[r]["f_field"]
            return dict(pair=rel(fp, tp), field=rel(ff, tf), total=rel(fp + ff, tp + tf), net=rel(fp.sum(1), tp.sum(1)))
        def cv(name, builder):
            blk = {r: builder(r) for r in RUNS}; per, lam_used, gam, weak = [], [], [], []
            cat = lambda rs: (np.concatenate([blk[r][0] for r in rs]), np.concatenate([blk[r][1] for r in rs]))
            for test in RUNS:
                tr = [r for r in RUNS if r != test]; fit, val = tr[:-1], tr[-1]
                best = min(LAMS, key=lambda l: evaluate(solve(*cat(fit), l)[0], val)["total"])   # ridge chosen on a training run
                th, ev = solve(*cat(tr), best); per.append(dict(evaluate(th, test), eqn=rel(blk[test][0] @ th, blk[test][1]))); lam_used.append(best)
                gam.append(th[-2:].tolist()); weak.append(int((ev < 1e-8 * ev[-1]).sum()))
            agg = {k: [float(np.mean([o[k] for o in per])), float(np.std([o[k] for o in per]) / np.sqrt(len(per)))] for k in per[0]}
            rows[f"{basis} | {name}"] = dict(mean_se=agg, per_run=per, ridge=lam_used, drag_mean=np.mean(gam, 0).tolist(),
                                             n_equations=int(sum(len(blk[r][1]) for r in RUNS)), n_columns=int(blk[RUNS[0]][0].shape[1]),
                                             near_null_directions=weak)
            print(f"{basis:8s} {name:42s} pair {agg['pair'][0]:.3f}+-{agg['pair'][1]:.3f}  net {agg['net'][0]:.3f}+-{agg['net'][1]:.3f}  "
                  f"field {agg['field'][0]:.3f}  eqn {agg['eqn'][0]:.4f}  drag {np.round(np.mean(gam, 0), 3).tolist()}  ridge {lam_used}", flush=True)
        def direct(r):
            A = np.concatenate([EV[r].reshape(-1, EV[r].shape[-1]), np.zeros((EV[r][..., 0].size, 2))], 1)
            return A, (truth[r]["f_pair"] + truth[r]["f_field"]).reshape(-1)
        cv("direct fit to true forces", direct)
        for s in ["truth", "truth_smoothed"] + tracked:
            cv(f"weak form, {s}", lambda r, s=s: weak_rows(basis, src[r][s], zc))
        for s in tracked:
            cv(f"smoothed accelerations, {s}", lambda r, s=s: accel_rows(basis, src[r][s], zc))
    paired = {}
    def diff(a, b, k="pair"):
        d = np.array([x[k] - y[k] for x, y in zip(rows[a]["per_run"], rows[b]["per_run"])])
        paired[f"{a}  minus  {b}" + ("" if k == "pair" else f"  [{k}]")] = dict(mean=float(d.mean()), se=float(d.std() / np.sqrt(len(d))), runs_higher=int((d > 0).sum()))
    for bs in PAIR:
        diff(f"{bs} | weak form, tool", f"{bs} | weak form, truth"); diff(f"{bs} | weak form, lab", f"{bs} | weak form, tool")
        diff(f"{bs} | smoothed accelerations, tool", f"{bs} | weak form, tool")
        for e in extra:
            for o in ("tool", "lab") + tuple(x for x in extra if x < e): diff(f"{bs} | weak form, {e}", f"{bs} | weak form, {o}")
    for s in ("truth", "tool", "lab"): diff(f"charges | weak form, {s}", f"tensor | weak form, {s}")
    for s in ("direct fit to true forces", "weak form, truth", "weak form, tool"):
        diff(f"radial | {s}", f"charges | {s}"); diff(f"radial | {s}", f"charges | {s}", "net")
    for s in tracked + ["truth"]: diff(f"radial | weak form, {s}", f"charges | weak form, {s}", "eqn")
    for k, v in paired.items(): print(f"{k}: {v['mean']:+.3f} +- {v['se']:.3f} (higher in {v['runs_higher']}/8)")
    json.dump(dict(rows=rows, paired_pair_error_differences=paired, force_rms_run_1001=truth[1001]["rms"],
                   mixed_identity_tracks={r: {m: src[r][m]["mixed_identity_tracks"] for m in tracked} for r in RUNS},
                   settings=dict(H=H, STRIDE=STRIDE, QP=QP, LAMS=LAMS, KR=KR.tolist(), KZ=KZ.tolist(), SCREEN=SCREEN.tolist(),
                                 WAKE_H=WAKE_H.tolist(), WAKE_SCREEN=WAKE_SCREEN.tolist(), CORE=CORE, WAKE_CORE=WAKE_CORE)),
              open(out_path, "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:4])
