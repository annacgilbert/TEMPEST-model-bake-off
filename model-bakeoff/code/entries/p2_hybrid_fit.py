# a posteriori evaluator for parameterised HybridChain variants (train cases; val only for selection)
import sys, json, numpy as np
sys.path.insert(0,'.'); sys.path.insert(0,'entries')
import cases as C, harness as H
from moments3 import Grid
import p2_hybrid as M
from multiprocessing import Pool
def one(a):
    base, params, tag = a
    cls=type("V",(getattr(M,base),),dict(params))
    d=C.load(tag); P=d['params']; T0,heat=H.problem(P); g=Grid(P['L'],P['Nx'],P['nu0'],'coulomb',P['field'])
    snaps,status,wall=H.run_fluid(g,cls(),T0(g.x),H.TIMES,heat)
    if status!="ok": return tag,[np.nan]*4,status
    return tag,[H.post_score(snaps[t]['T'],d['truth'][t]['T']) for t in H.TIMES],status
def evaluate(base, plist, tags, nproc=2):
    out=[]
    with Pool(nproc) as pool:
        for p in plist:
            r=pool.map(one,[(base,p,t) for t in tags],chunksize=1)
            out.append((p,{t:(float(np.mean(s)),s,st) for t,s,st in r})); show(out[-1:],tags)
    return out
def show(out, tags):
    for p,r in out:
        m=[r[t][0] for t in tags]
        print(json.dumps(p), " ".join(f"{x:.3f}" for x in m), f"| mean {np.mean(m):.4f}", "FAIL" if np.any(np.isnan(m)) else "", flush=True)
if __name__=="__main__":
    base=sys.argv[1]; group=sys.argv[2]; plist=json.loads(sys.argv[3])
    tags=C.expand(group.split(','))
    print(base, tags, flush=True); evaluate(base,plist,tags)
