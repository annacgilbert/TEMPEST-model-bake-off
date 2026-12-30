"""Print the lab-network table and its paired comparison with the weak form, from the saved JSON.  usage: summarize_nn.py <results/new_videos>"""
import sys, json, numpy as np
D = sys.argv[1]; W = json.load(open(f"{D}/weak_same_data.json")); RUNS = range(9001, 9009)
m = lambda v: f"{np.mean(v):.3f} +- {np.std(v, ddof=1) / len(v)**.5:.3f}"
R = {s: [json.load(open(f"{D}/lab_nn/res_{s}_{r}_370.json")) for r in RUNS] for s in ("tool", "truth")}
for s, v in R.items():
    print(f"{s:6s} pair {m([o['pair'] for o in v])}  net {m([o['net'] for o in v])}  acceleration R2 {m([o['r2_accel'] for o in v])}  drag {np.mean([o['gamma'] for o in v], 0).round(3)}")
    for b in ("charges", "radial"):
        d = [o["pair"] - q["pair"] for o, q in zip(v, W[f"{b}_{s}"])]; print(f"       network minus weak form ({b}), pair {m(d)}, higher in {sum(x > 0 for x in d)} of 8")
print("network, tool minus truth, pair", m([a["pair"] - b["pair"] for a, b in zip(R["tool"], R["truth"])]))
