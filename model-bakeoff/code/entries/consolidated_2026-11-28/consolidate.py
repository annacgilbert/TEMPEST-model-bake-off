import sys, json, numpy as np
sys.path.insert(0, "."); sys.dont_write_bytecode = True
import harness as H, cases
spec, out = sys.argv[1], sys.argv[2]
cls = H.load_entry(spec); res = {}
for tag in cases.expand(["hidden", "public"]):
    try:
        r = cases.score_case(cls, tag)
        res[tag] = dict(status=r["status"], wall=r["wall"], post={str(k): v for k, v in r["post"].items()}, post_mean=r["post_mean"],
                        apriori=None if r["apriori"] is None else {str(k): v for k, v in r["apriori"].items()}, apriori_mean=r["apriori_mean"], apriori_status=r["apriori_status"])
    except Exception as e:
        res[tag] = dict(status=f"scorer exception {e!r}")
    json.dump(dict(spec=spec, res=res), open(out, "w"), indent=1)
