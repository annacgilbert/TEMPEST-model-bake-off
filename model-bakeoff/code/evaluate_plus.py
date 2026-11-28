"""evaluate_plus.py -- score one closure under the extended rules.

usage:  python evaluate_plus.py path/to/entry.py:ClassName

Needs `python hotspot.py <field>` and `python oracle.py <field>` for field = poisson, none.

Everything evaluate.py reports, with these changes:
  1. Solver floor.  The a posteriori error of the harness itself, run with the TRUE q
     (oracle.py), is printed beside every a posteriori score.  A score near the floor is
     numerical, not a property of the closure.
  2. Baselines.  The delivered kernel is listed as "fixed lambda", and a kernel with a
     locally varying mean free path is added.
  3. A posteriori in time.  T is scored at t = 10, 25, 50, 100; the mean and the final
     value are both reported.
  4. Closures with memory.  A priori scores use a driven protocol: the closure's own aux
     fields are integrated along the truth history of (n, u, T, E), stored at every truth
     step, and q is then compared with the true q at the output times.  Stateless
     closures are scored on snapshots as before (the two protocols coincide for them).

Writes ../data/evalplus_<ClassName>.pkl.
"""
import sys, pickle
import numpy as np
import harness as H
from closures import Fourier, FluxLimited, Grad4
from closures_extra import FixedKernel, LocalKernel

BASELINES = [Fourier, FluxLimited, FixedKernel, LocalKernel, Grad4]


def driven_apriori(c, g, hist, truth):
    """Integrate aux along the truth history (SSP-RK3), then evaluate q at the output times."""
    hdt, nt = hist["dt"], len(hist["n"])
    def state(t):
        a = min(max(t/hdt, 0.0), nt - 1.0); i = min(int(a), nt - 2); w = a - i
        n, u, T = [(1 - w)*hist[k][i] + w*hist[k][i+1] for k in ("n", "u", "T")]
        return g.state(n, u, n*T, t)
    out, t = {}, 0.0
    with np.errstate(all="ignore"):
        s = state(0.0); c.setup(g, s); A = c.init_aux(g, s)
        for to in H.TIMES:
            while t < to - 1e-12:
                dt = min(c.dt_limit(g, state(t)), hdt, to - t)
                A1 = A + dt*c.aux_rhs(g, state(t), A)
                A2 = 0.75*A + 0.25*(A1 + dt*c.aux_rhs(g, state(t + dt), A1))
                A = A/3 + 2/3*(A2 + dt*c.aux_rhs(g, state(t + 0.5*dt), A2))
                t += dt
                if not np.all(np.isfinite(A)):
                    return out, f"failed at t={t:.1f}"
            out[to] = H.rel_q(c.heat_flux(g, state(to), A), truth[to]["q"])
    return out, "ok"


def score(cls, field, hist):
    run = H.hotspot_run(cls, field)
    post = H.post_scores(run)
    if run["c"].n_aux > 0:
        pri, pstat = driven_apriori(cls(), run["g"], hist, run["truth"]); protocol = "driven"
    else:
        pri, pstat, protocol = H.apriori_snapshots(run), "ok", "snapshot"
    mean = lambda d: float(np.mean([d[t] for t in H.TIMES])) if len(d) == len(H.TIMES) else None
    return dict(name=run["name"], status=run["status"], wall=run["wall"], post=post, post_mean=mean(post),
                post_final=post.get(100), apriori=pri, apriori_mean=mean(pri), apriori_status=pstat, protocol=protocol)


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    cls = H.load_entry(sys.argv[1])
    out = dict(entry=sys.argv[1], tier2={}, floor={})
    print(f"Entry: {sys.argv[1]}")
    for field, label in [("poisson", "Tier 2 (Poisson)"), ("none", "Tier 2b (field-free)")]:
        o = H.load_pickle(f"oracle_{field}_256_256_0.05.pkl", f"python oracle.py {field}")
        if "hist" not in o:
            raise SystemExit(f"oracle_{field} file has no truth history: rerun `python oracle.py {field}`")
        floor = {t: o["scores"][256]["by_time"][t]["score"] for t in H.TIMES}
        rows = [score(c, field, o["hist"]) for c in [cls] + BASELINES]
        ref = next(r for r in rows[1:] if r["name"] == "Fourier")["wall"]
        for r in rows: r["cost"] = r["wall"]/ref
        out["tier2"][field], out["floor"][field] = rows, floor
        print(f"\n{label}")
        print(f"  {'closure':29s} {'a priori q':>10s}  {'a posteriori T at t=10, 25, 50, 100':>36s} {'mean':>7s} {'final':>7s} {'cost':>5s}  gate")
        for i, r in enumerate(rows):
            ap = r["apriori_mean"] if r["apriori_mean"] is not None else r["apriori_status"]
            ap = H.fmt(ap, 10) + ("*" if r["protocol"] == "driven" else " ")
            po = " ".join(H.fmt(r["post"].get(t, "-"), 8, 3) for t in H.TIMES)
            pm = H.fmt(r["post_mean"] if r["post_mean"] is not None else "-", 7, 3)
            pf = H.fmt(r["post_final"] if r["post_final"] is not None else "-", 7, 3)
            print(f"  {r['name'][:29]:29s} {ap} {po:>36s} {pm} {pf} {H.fmt(r['cost'], 5, 1)}  {r['status']}" + ("   <- entry" if i == 0 else ""))
        fl = " ".join(H.fmt(floor[t], 8, 4) for t in H.TIMES)
        print(f"  {'solver floor (true q)':29s} {'':11s} {fl:>36s} {np.mean(list(floor.values())):7.4f} {floor[100]:7.4f}")
        print("  * driven a priori: aux integrated along the truth history")
    out["tier1"] = H.linear_tier(cls)
    print("\nTier 1 (linear): max_t |T_hat - exact| / eps")
    for kl, e in out["tier1"].items():
        print(f"  k*lambda = {kl:<5g} {H.fmt(e, 8, 4)}")
    pickle.dump(out, open(f"{H.DATA}evalplus_{cls.__name__}.pkl", "wb"))


if __name__ == "__main__":
    main()
