"""p4_inloop_tune.py -- solver-in-the-loop tuning of the knobs of entries/p4_inloop.py.

Run from model-bakeoff/code/ :

    OMP_NUM_THREADS=1 python3 entries/p4_inloop_tune.py <log.jsonl> <cases> <knobs> <x0> [maxfev] [out.json]

    cases   comma-separated tags (train_* only; the script refuses anything else)
    knobs   comma-separated knob names, e.g. beta,a,g
    x0      comma-separated starting values

Objective: J(knobs) = weighted mean over cases of
               [mean over t = 10, 25, 50, 100 of the a posteriori T error] / [same for ChainClosure],
with weight 0.5 on train_d (rough truth) and 1 otherwise.  A failed run counts as ratio 10.
Optimizer: scipy Nelder-Mead (deterministic; no random numbers are used anywhere).
Every evaluation is appended to the log.  If out.json is given the optimum is written there
in the format read by p4_inloop.TunedChain.
"""
import sys, os, json, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.getcwd()); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cases, harness as H
from moments3 import Grid
import p4_inloop as E

_C = {}
def run(tag, **kn):
    """Mean a posteriori T error of the knob setting on one case (None if the run fails)."""
    if tag not in _C:
        d = cases.load(tag); P = d["params"]; T0, heat = H.problem(P)
        _C[tag] = (d["truth"], P, T0, heat)
    truth, P, T0, heat = _C[tag]
    g = Grid(P["L"], P["Nx"], P["nu0"], "coulomb", P["field"])
    snaps, st, _ = H.run_fluid(g, E.make(**kn)(), T0(g.x), H.TIMES, heat)
    if st != "ok":
        return None
    return float(np.mean([H.post_score(snaps[t]["T"], truth[t]["T"]) for t in H.TIMES]))


def main():
    log, tags, names, x0 = sys.argv[1], sys.argv[2].split(","), sys.argv[3].split(","), [float(v) for v in sys.argv[4].split(",")]
    maxfev = int(sys.argv[5]) if len(sys.argv) > 5 else 80
    out = sys.argv[6] if len(sys.argv) > 6 else None
    assert all(t.startswith("train_") for t in tags), "tune on train_* cases only"
    w = np.array([0.5 if t == "train_d" else 1.0 for t in tags])
    base = np.array([run(t) for t in tags])
    nev = [0]
    def J(x):
        kn = dict(zip(names, [float(v) for v in x]))
        r = [run(t, **kn) for t in tags]
        ratio = np.array([10.0 if v is None else v/b for v, b in zip(r, base)])
        j = float((w*ratio).sum()/w.sum()); nev[0] += 1
        with open(log, "a") as f:
            f.write(json.dumps(dict(knobs=kn, J=j, scores=r, cases=tags)) + "\n")
        print(nev[0], {k: round(v, 4) for k, v in kn.items()}, round(j, 4), flush=True)
        return j
    t0 = time.time()
    step = np.array([0.25*abs(v) if v != 0 else 0.5 for v in x0])
    simplex = np.array([x0] + [np.array(x0) + step[i]*np.eye(len(x0))[i] for i in range(len(x0))])
    res = minimize(J, x0, method="Nelder-Mead",
                   options=dict(maxfev=maxfev, xatol=0.02, fatol=5e-4, initial_simplex=simplex))
    best = dict(zip(names, [float(v) for v in res.x]))
    print("optimum", best, "J =", res.fun, "nfev =", res.nfev, f"wall {time.time()-t0:.0f}s")
    if out:
        json.dump(dict(knobs=best, J=float(res.fun), cases=tags, weights=w.tolist(), x0=x0, nfev=int(res.nfev),
                       optimizer="scipy Nelder-Mead, xatol=0.02, fatol=5e-4",
                       objective="weighted mean over cases of post_mean / post_mean(ChainClosure)"),
                  open(out, "w"), indent=1)


if __name__ == "__main__":
    main()
