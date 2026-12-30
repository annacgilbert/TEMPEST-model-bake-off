"""Weak-form fit (force_check.py, unchanged) on the same stretches and split the lab network gets; scored at the same true positions.
usage: weak_same_data.py <out_dir of run_one.sh> <result.json>"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + "/.."); import force_check as F
N = f"{sys.argv[1]}/nominal"; R = list(range(9001, 9009)); out = {}
def stretch(r):
    f = np.load(f"{N}/run_{r}/track/common/tracks.npz")["frame"]; ok = np.append(np.bincount(f, minlength=600) == 15, False); best = (0, 0); s = None
    for k, v in enumerate(ok):
        if v: s = k if s is None else s
        elif s is not None:
            if k - s > best[1] - best[0]: best = (s, k)
            s = None
    return best
T = {r: F.load_truth(N, r) for r in R}; K = {r: F.load_tracks(f"{N}/run_{r}/track/common/kinematics.npz", T[r]) for r in R}; st = {r: stretch(r) for r in R}
def cut(q, r):
    v = q["valid"].copy(); v[:st[r][0]] = False; v[st[r][1]:] = False; return dict(q, valid=v)
zc = float(np.mean([T[r]["x"][..., 2].mean() for r in R]))
for basis in ("charges", "radial"):
    EV = {r: F.features(basis, T[r]["x"], T[r]["cls"], T[r]["valid"], zc)[slice(*st[r])] for r in R}
    def ev(th, r):
        sl = slice(*st[r]); fp = EV[r][..., F.NFIELD:] @ th[F.NFIELD:-2]; ff = EV[r][..., :F.NFIELD] @ th[:F.NFIELD]; tp, tf = T[r]["f_pair"][sl], T[r]["f_field"][sl]
        return dict(pair=F.rel(fp, tp), total=F.rel(fp + ff, tp + tf), net=F.rel(fp.sum(1), tp.sum(1)))
    for name, Q in (("truth", T), ("tool", K)):
        B = {r: F.weak_rows(basis, cut(Q[r], r), zc) for r in R}; cat = lambda q: (np.concatenate([B[r][0] for r in q]), np.concatenate([B[r][1] for r in q])); per = []
        for t in R:
            tr = [r for r in R if r != t]; best = min(F.LAMS, key=lambda l: ev(F.solve(*cat(tr[:-1]), l)[0], tr[-1])["total"]); per.append(ev(F.solve(*cat(tr), best)[0], t))
        out[f"{basis}_{name}"] = per; m = lambda k: (np.mean([p[k] for p in per]), np.std([p[k] for p in per], ddof=1) / 8**.5)
        print(f"{basis:8s} {name:6s} pair {m('pair')[0]:.3f} +- {m('pair')[1]:.3f}  net {m('net')[0]:.3f} +- {m('net')[1]:.3f}")
json.dump(out, open(sys.argv[2], "w"), indent=1); print(st)
