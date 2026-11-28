"""evaluate.py -- score one closure under the sprint rules as delivered.

usage:  python evaluate.py path/to/entry.py:ClassName
        python evaluate.py closures.py:FluxLimited

Needs the truth files from `python hotspot.py poisson` and `python hotspot.py none`.

Scores (reported separately, never combined):
  Tier 0  a priori      relative L2 error in q on truth snapshots, mean over t = 10, 25, 50, 100
                        ("n/a" for closures with their own evolving fields)
  Tier 1  linear        max_t |T_hat - exact| / eps at each k*lambda
  Tier 2  a posteriori  ||T - T_true|| / ||T_true - <T_true>|| at t = 100, Poisson and field-free
  gate                  every problem must run to the end; a failure is reported with its time
  cost                  wall time of the Tier-2 run relative to Fourier's

The class is instantiated with no arguments.  Writes ../data/eval_<ClassName>.pkl.
"""
import sys, pickle
import numpy as np
import harness as H
from closures import Fourier, Grad4

STATEFUL_BASELINES = {Grad4.name}


def main():
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    cls = H.load_entry(sys.argv[1])
    out = dict(entry=sys.argv[1], tier2={}, baselines={})
    print(f"Entry: {sys.argv[1]}")
    for field in ["poisson", "none"]:
        run = H.hotspot_run(cls, field)
        ref = H.hotspot_run(Fourier, field)
        pri = H.apriori_snapshots(run)
        post = H.post_scores(run)
        out["name"] = run["name"]
        out["tier2"][field] = dict(status=run["status"], apriori_by_time=pri, apriori=None if pri is None else float(np.mean(list(pri.values()))),
                                   aposteriori=post.get(100), cost=run["wall"]/ref["wall"], wall=run["wall"])
        # baseline rows, from the saved truth file
        d = H.load_truth(field); tr = d["truth"]; rows = {}
        for nm in d["fluid"]:
            Tf = d["fluid"][nm][4]["T"]
            stateful = nm in STATEFUL_BASELINES          # no snapshot answer; the truth file holds their initial guess
            rows[nm] = dict(apriori="n/a" if stateful else float(np.mean([H.rel_q(d["apriori"][nm][i], tr[i]["q"]) for i in range(1, 5)])),
                            aposteriori=H.post_score(Tf, tr[4]["T"]) if np.all(np.isfinite(Tf)) else "failed")
        out["baselines"][field] = rows
    out["tier1"] = H.linear_tier(cls)

    for field, label in [("poisson", "Tier 2 (Poisson)"), ("none", "Tier 2b (field-free)")]:
        r = out["tier2"][field]
        print(f"\n{label}")
        print(f"  {'closure':24s} {'a priori q':>10s} {'a posteriori T':>15s} {'cost':>6s}  gate")
        ap = "n/a" if r["apriori"] is None else r["apriori"]
        po = "failed" if r["aposteriori"] is None else r["aposteriori"]
        print(f"  {out['name'][:24]:24s} {H.fmt(ap, 10)} {H.fmt(po, 15)} {H.fmt(r['cost'], 6, 1)}  {r['status']}   <- entry")
        for nm, b in out["baselines"][field].items():
            print(f"  {nm[:24]:24s} {H.fmt(b['apriori'], 10)} {H.fmt(b['aposteriori'], 15)}")
    print("\nTier 1 (linear): max_t |T_hat - exact| / eps")
    for kl, e in out["tier1"].items():
        print(f"  k*lambda = {kl:<5g} {H.fmt(e, 8, 4)}")
    pickle.dump(out, open(f"{H.DATA}eval_{cls.__name__}.pkl", "wb"))


if __name__ == "__main__":
    main()
