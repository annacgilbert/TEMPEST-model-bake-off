"""p3_stateless_mlp_train.py -- fit the pointwise MLP correction of p3_stateless._MLP.

    python3 entries/p3_stateless_mlp_train.py <name> <base: T or a kernel npz name> <hidden> <l2> <seed> [iters]

Full-batch L-BFGS on the weighted loss sum_i w_i (d_i N_i - r_i)^2, r = (q - q_base)/q_fs,
w = (q_fs/||q||_snapshot)^2 (train_d at half weight): this is the a priori score.  Train on
train_* histories at t = 2.5, ..., 100; prints a priori on train and val; writes
entries/p3_stateless_<name>.npz (weights + seed).
"""
import sys, os
import numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import cases as C
import p3_stateless as E
from p3_stateless_train import snapshot, TIMES, SCORE


def rows(tags, base):
    out = []
    for tag in tags:
        for t in TIMES:
            g, s, q = snapshot(tag, t); ph = np.exp(-1j*np.outer(g.x, g.k))
            F = E.mlp_features(g, s, t, ph)     # features do not depend on the kernel version
            if base == "T":
                b = F["tlk"]
            else:
                c = type("K", (E._Kernel,), dict(weights=base))(); c.setup(g, s); b = c.heat_flux(g, s, None)
            out.append(dict(tag=tag, t=t, q=q, b=b, odd=F["odd"], even=F["even"], qfs=F["qfs"], d=F["d"],
                            w=(F["qfs"]/np.linalg.norm(q))**2*(0.5 if tag == "train_d" else 1.0)))
    return out


def pack(net): return np.concatenate([net[k].ravel() for k in net["keys"]])
def unpack(v, net):
    i = 0
    for k in net["keys"]:
        n = net[k].size; net[k] = v[i:i+n].reshape(net[k].shape); i += n


def loss_grad(v, net, X, Xm, d, r, w, l2):
    """Odd-symmetrized net; manual backprop."""
    unpack(v, net); nl = net["nl"]
    def fwd(x):
        acts = [x]
        for i in range(nl):
            x = x@net[f"W{i}"] + net[f"b{i}"]
            if i < nl - 1: x = np.tanh(x)
            acts.append(x)
        return acts
    A1, A2 = fwd(X), fwd(Xm)
    y = 0.5*(A1[-1][:, 0] - A2[-1][:, 0])
    res = d*y - r
    L = np.sum(w*res**2)
    grads = {k: np.zeros_like(net[k]) for k in net["keys"]}
    for A, sgn in ((A1, 0.5), (A2, -0.5)):
        delta = (2*w*res*d*sgn)[:, None]
        for i in range(nl - 1, -1, -1):
            grads[f"W{i}"] += A[i].T@delta; grads[f"b{i}"] += delta.sum(0)
            if i > 0: delta = (delta@net[f"W{i}"].T)*(1 - A[i]**2)
    for i in range(nl):
        L += l2*np.sum(net[f"W{i}"]**2); grads[f"W{i}"] += 2*l2*net[f"W{i}"]
    return L, np.concatenate([grads[k].ravel() for k in net["keys"]])


def scores(R, net, times=SCORE):
    o = {}
    for r in R:
        if r["t"] in times:
            q = r["b"] + r["qfs"]*r["d"]*E.mlp_forward(net, r["odd"], r["even"])
            o.setdefault(r["tag"], []).append(np.linalg.norm(q - r["q"])/np.linalg.norm(r["q"]))
    return {k: round(float(np.mean(v)), 3) for k, v in o.items()}


if __name__ == "__main__":
    name, base, hidden, l2, seed = sys.argv[1], sys.argv[2], [int(h) for h in sys.argv[3].split(",")], float(sys.argv[4]), int(sys.argv[5])
    iters = int(sys.argv[6]) if len(sys.argv) > 6 else 1500
    tr, va = rows(C.GROUPS["train"], base), rows(C.GROUPS["val"], base)
    cat = lambda k: np.concatenate([r[k] for r in tr])
    odd, even = cat("odd"), cat("even")
    mu = np.concatenate([np.zeros(odd.shape[1]), even.mean(0)]); sd = np.concatenate([np.sqrt((odd**2).mean(0)), even.std(0)])
    X = (np.hstack([odd, even]) - mu)/sd; Xm = (np.hstack([-odd, even]) - mu)/sd
    rng = np.random.default_rng(seed); sizes = [X.shape[1]] + hidden + [1]
    net = dict(nl=len(sizes) - 1, keys=[])
    for i in range(len(sizes) - 1):
        net[f"W{i}"] = rng.normal(0, 1/np.sqrt(sizes[i]), (sizes[i], sizes[i+1])); net[f"b{i}"] = np.zeros(sizes[i+1])
        net["keys"] += [f"W{i}", f"b{i}"]
    net[f"W{len(sizes)-2}"] *= 0.01
    d, w = cat("d"), cat("w"); r = (cat("q") - cat("b"))/cat("qfs")
    res = minimize(loss_grad, pack(net), args=(net, X, Xm, d, r, w, l2), jac=True, method="L-BFGS-B", options=dict(maxiter=iters, maxfun=iters*2))
    unpack(res.x, net)
    out = dict(mu=mu, sd=sd, nl=net["nl"], seed=seed, l2=l2, **{k: net[k] for k in net["keys"]})
    print(name, "loss", res.fun, "iters", res.nit)
    print(" train", scores(tr, out)); print(" val  ", scores(va, out), "all t", scores(va, out, TIMES))
    np.savez(os.path.join(HERE, f"p3_stateless_{name}.npz"), base=base, **out)
