"""cases.py -- extra hot-spot cases for developing closures, and a scorer for any case.

The public sprint problems (hotspot.py: Poisson and field-free) are the TEST set.  Anything
that is fitted, trained or tuned must use the "train" cases, with model selection on the
"val" cases.  All cases share the geometry of hotspot.py (L = 400, 256 x 256, dt = 0.05,
vmax = 6.5, Coulomb-scaled nu, run to t = 100) and vary contrast, width, heating, nu0 and
the field option.  The extra cases have not been convergence-checked individually.

    python cases.py gen train_a val_b ...        # write ../data/case_<tag>.pkl  (about 1 min each)
    python cases.py gen all
    python cases.py score path/to/file.py:Class train val     # groups or tags
    python cases.py list

A case file holds: params, x, truth snapshots at t = 10, 25, 50, 100, and hist = (n, u, T,
q, r) every second truth step (dt = 0.1).
"""
import sys, pickle, time
import numpy as np
import harness as H

BASE = dict(L=400.0, nu0=0.005, Tc=0.1, Th=1.0, pw=8, H0=0.005, vmax=6.5, field="poisson")
CASES = {
    # public sprint problems (TEST; identical to hotspot.py)
    "public_poisson": dict(),
    "public_none":    dict(field="none"),
    # training cases
    "train_a": dict(Tc=0.2, pw=4,  H0=0.0025, nu0=0.01),
    "train_b": dict(Tc=0.15, pw=16, H0=0.008, nu0=0.0025),
    "train_c": dict(Tc=0.3, pw=8,  H0=0.0,    nu0=0.005),
    "train_d": dict(Tc=0.1, pw=4,  H0=0.008,  nu0=0.02, field="none"),
    "train_e": dict(Tc=0.2, pw=16, H0=0.0025, nu0=0.005, field="none"),
    "train_f": dict(Tc=0.12, Th=0.8, pw=6, H0=0.004, nu0=0.0035),
    # validation cases
    "val_a": dict(Tc=0.15, pw=6,  H0=0.006, nu0=0.007),
    "val_b": dict(Tc=0.25, pw=12, H0=0.003, nu0=0.003, field="none"),
    "val_c": dict(Tc=0.1,  pw=10, H0=0.001, nu0=0.012),
    # held-out cases, generated after the closures in entries/ were built (2026-11-28)
    "hidden_a": dict(Tc=0.12, pw=5,  H0=0.007,  nu0=0.004),
    "hidden_b": dict(Tc=0.18, pw=20, H0=0.0015, nu0=0.008, field="none"),
    "hidden_c": dict(Tc=0.1, Th=1.2, pw=8, H0=0.003, nu0=0.006),
}
GROUPS = {"public": ["public_poisson", "public_none"],
          "train": [t for t in CASES if t.startswith("train_")],
          "val": [t for t in CASES if t.startswith("val_")],
          "hidden": [t for t in CASES if t.startswith("hidden_")]}
NX = NV = 256; DT = 0.05; STRIDE = 2


def params(tag):
    return dict(BASE, **CASES[tag])


def path(tag):
    return f"{H.DATA}case_{tag}.pkl"


def generate(tag):
    from vlb import VLB
    P = params(tag); T0, heat = H.problem(P)
    s = VLB(P["L"], NX, NV, P["vmax"], nu0=P["nu0"], nu_model="coulomb", field=P["field"], heating=heat)
    s.set_maxwellian(1.0, 0.0, T0(s.x))
    keys = ("n", "u", "T", "q", "r"); m = s.moments(); hist = {k: [m[k].copy()] for k in keys}; truth = {}
    t0 = time.time(); nsteps = int(round(H.TIMES[-1]/DT))
    for i in range(1, nsteps + 1):
        s.step(DT)
        if i % STRIDE == 0 or any(abs(s.t - tt) < 1e-9 for tt in H.TIMES):
            m = s.moments()
            if i % STRIDE == 0:
                for k in keys: hist[k].append(m[k].copy())
            for tt in H.TIMES:
                if abs(s.t - tt) < 1e-9:
                    m["E"] = s.efield(m["n"]); m["t"] = s.t
                    truth[tt] = {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in m.items()}
    tail = abs(s.f[:, [0, -1]]).max()/s.f.max()
    out = dict(tag=tag, params=dict(P, Nx=NX, Nv=NV, dt=DT), x=s.x, truth=truth,
               hist=dict(dt=DT*STRIDE, **{k: np.array(v) for k, v in hist.items()}),
               diag=dict(min_f=float(s.f.min()), tail=float(tail), finite=bool(np.all(np.isfinite(s.f)))))
    pickle.dump(out, open(path(tag), "wb"))
    print(f"{tag}: {time.time()-t0:.0f}s  max T(end)={truth[100]['T'].max():.3f}  min f={s.f.min():.1e}  tail={tail:.1e}", flush=True)


def load(tag):
    return H.load_pickle(f"case_{tag}.pkl", f"python cases.py gen {tag}")


def score_case(cls, tag):
    """A posteriori T error and a priori q error at t = 10, 25, 50, 100 for one case.
    A priori is driven along the truth history for closures with aux fields."""
    from evaluate_plus import driven_apriori
    from moments3 import Grid
    d = load(tag); P = d["params"]; T0, heat = H.problem(P)
    g = Grid(P["L"], P["Nx"], P["nu0"], "coulomb", P["field"])
    c = cls()
    snaps, status, wall = H.run_fluid(g, c, T0(g.x), H.TIMES, heat)
    run = dict(c=c, g=g, truth=d["truth"], snaps=snaps)
    post = H.post_scores(run)
    if c.n_aux > 0:
        pri, pstat = driven_apriori(cls(), g, d["hist"], d["truth"])
    else:
        pri, pstat = H.apriori_snapshots(run), "ok"
    mean = lambda v: float(np.mean([v[t] for t in H.TIMES])) if len(v) == len(H.TIMES) else None
    return dict(tag=tag, name=c.name, status=status, wall=wall, post=post, post_mean=mean(post),
                apriori=pri, apriori_mean=mean(pri), apriori_status=pstat)


def expand(args):
    tags = []
    for a in args:
        tags += list(CASES) if a == "all" else GROUPS.get(a, [a])
    return tags


def main():
    cmd, args = (sys.argv[1], sys.argv[2:]) if len(sys.argv) > 1 else ("list", [])
    if cmd == "list":
        for t in CASES: print(f"{t:16s} {params(t)}")
    elif cmd == "gen":
        for t in expand(args): generate(t)
    elif cmd == "score":
        cls = H.load_entry(args[0])
        print(f"{'case':16s} {'a priori q':>10s}  {'a posteriori T at t=10, 25, 50, 100':>36s} {'mean':>7s}  gate")
        for t in expand(args[1:]):
            r = score_case(cls, t)
            ap = r["apriori_mean"] if r["apriori_mean"] is not None else r["apriori_status"]
            po = " ".join(H.fmt(r["post"].get(tt, "-"), 8, 3) for tt in H.TIMES)
            pm = H.fmt(r["post_mean"] if r["post_mean"] is not None else "-", 7, 3)
            print(f"{t:16s} {H.fmt(ap, 10)}  {po:>36s} {pm}  {r['status']}", flush=True)
    else:
        raise SystemExit(__doc__)


if __name__ == "__main__":
    main()
