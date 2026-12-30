"""Score the tool's tracks on the new simulated videos: tracking errors from Junlin's scorer, then the weak-form force check
(charges and radial bases, settings unchanged) on tool tracks and on true positions, leave-one-run-out within each condition.
usage: score_new.py <out_dir of run_one.sh> <result.json>"""
import sys, json, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE + "/.."); import force_check as F
NS = sys.argv[1]; SL_UM = 125.3; out = {}
def se(v): return float(np.std(v, ddof=1) / np.sqrt(len(v))) if len(v) > 1 else float('nan')
jobs = [l.split() for l in open(f"{HERE}/jobs.txt")]
groups = {}
for c, s, k in jobs: groups.setdefault(c if k == '600' else 'long', []).append((c, s))
for g, rs in groups.items():
    rows = []; ok = []
    for c, s in rs:
        p = f"{NS}/{c}/run_{s}/track/score_diagnostics.json"
        if not os.path.exists(p): print("NO SCORE", g, s); continue
        r = json.load(open(p))["stage_results"]; d, l, k = r["depth"], r["link"], r["kinematics"]
        rows.append(dict(run=s, height_um=d["metrics"]["pos_rms_z_sl"] * SL_UM, x_px=d["metrics"]["pos_rms_x_px"], recall=d["metrics"]["detect_recall"],
            swaps=l["track_stats"]["swaps"], breaks=l["track_stats"]["breaks"], tracks=l["track_stats"]["n_tracks"], close_passes=l["diagnostics"]["n_close_passes"],
            accel=k["metrics"]["accel_rms_ref_window_m_s2"], accel_spread=k["metrics"]["accel_spread_ref_window_m_s2"])); ok.append((c, s))
    out[g] = dict(tracking=rows)
    print(f"\n== {g}: {len(rows)}/{len(rs)} scored"); 
    for r in rows: print("  ", {a: (round(b, 4) if isinstance(b, float) else b) for a, b in r.items()})
    for m in ("height_um", "swaps", "breaks", "accel"): v = [r[m] for r in rows]; print(f"   mean {m}: {np.mean(v):.4f} +- {se(v):.4f}")
    if len(ok) < 3: continue
    T = {}; K = {}
    for c, s in ok:
        F_r = f"{NS}/{c}"; T[s] = F.load_truth(F_r, s); K[s] = F.load_tracks(f"{F_r}/run_{s}/track/common/kinematics.npz", T[s])
    zc = float(np.mean([T[s]["x"][..., 2].mean() for s in T])); R = list(T)
    for basis in ("charges", "radial"):
        EV = {s: F.features(basis, T[s]["x"], T[s]["cls"], T[s]["valid"], zc) for s in R}
        def ev(th, s):
            fp = EV[s][..., F.NFIELD:] @ th[F.NFIELD:-2]; ff = EV[s][..., :F.NFIELD] @ th[:F.NFIELD]; tp, tf = T[s]["f_pair"], T[s]["f_field"]
            return dict(pair=F.rel(fp, tp), total=F.rel(fp + ff, tp + tf), net=F.rel(fp.sum(1), tp.sum(1)))
        res = {}
        for name, S in (("truth", T), ("tool", K)):
            B = {s: F.weak_rows(basis, S[s], zc) for s in R}; cat = lambda q: (np.concatenate([B[s][0] for s in q]), np.concatenate([B[s][1] for s in q])); per = []
            for t in R:
                tr = [s for s in R if s != t]; best = min(F.LAMS, key=lambda l: ev(F.solve(*cat(tr[:-1]), l)[0], tr[-1])["total"])
                per.append(ev(F.solve(*cat(tr), best)[0], t))
            res[name] = per
            print(f"   force {basis:8s} {name:6s} pair {np.mean([p['pair'] for p in per]):.3f} +- {se([p['pair'] for p in per]):.3f}  net {np.mean([p['net'] for p in per]):.3f}")
        d = [a["pair"] - b["pair"] for a, b in zip(res["tool"], res["truth"])]; print(f"   force {basis:8s} tool minus truth {np.mean(d):+.4f} +- {se(d):.4f}")
        out[g][basis] = res
json.dump(out, open(sys.argv[2], "w"), indent=1)
