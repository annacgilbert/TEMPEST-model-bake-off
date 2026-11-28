"""p1_pinn_train.py -- physics-informed training of the local neural closure in p1_pinn.py.

The exact q equation along a truth history gives the unclosed term without using r:

    Rt := dq/dt + d(u q)/dx + 3 q du/dx + (3/2) p dT/dx + 3 nu q  =  dF/dx,   F = -(r - r_M)/2.

The network model of the right-hand side is (compact conservative stencil, as in the solver)

    M = d/dx[ chi g dq/dx + p T f ] - nu h q,      chi = T/nu,  g, h >= 0,

with g, h, f functions of local dimensionless features (p1_pinn.features).  The loss is

    sum_cases  |M - Rt|^2 / <Rt^2>   +  w_data |F_model - F_true|^2 / <F_true^2>,

minimised with L-BFGS (scipy), full batch.  Only train_* cases are fitted.

    python3 entries/p1_pinn_train.py <out.npz> [key=value ...]
keys: heads (e.g. g, gh, gf, ghf), hidden (16), w_data (0), seed (0), pin (0/1), feats (list idx), iters
"""
import sys, os, numpy as np
from scipy.optimize import minimize
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.dirname(HERE))
import cases
from p1_pinn import features, mlp_forward, heads_from_raw, NFEAT, PARITY


IMAX = {"train_d": 350}      # train_d: the truth violates the exact q equation after t ~ 40 (rough f)


def load_case(tag, stride=4, i0=10):
    d = cases.load(tag); P = d["params"]; h = d["hist"]; dx = d["x"][1] - d["x"][0]; hdt = h["dt"]
    idx = np.arange(i0, IMAX.get(tag, len(h["n"]) - 1), stride)
    n, u, T, q, r = [h[k][idx] for k in "nuTqr"]
    dqdt = (h["q"][idx + 1] - h["q"][idx - 1])/(2*hdt)
    p = n*T; nu = P["nu0"]*n*T**-1.5
    ddx = lambda f: (np.roll(f, -1, -1) - np.roll(f, 1, -1))/(2*dx)
    Rt = dqdt + ddx(u*q) + 3*q*ddx(u) + 1.5*p*ddx(T) + 3*nu*q
    F = -(r - 3*p*p/n)/2
    Ff = 0.5*(F + np.roll(F, -1, -1))
    feat = features(n, u, T, q, nu, dx)               # (nt, Nx, NFEAT)
    return dict(tag=tag, dx=dx, n=n, T=T, q=q, p=p, nu=nu, chi=T/nu, Rt=Rt, Ff=Ff, feat=feat,
                dqf=(np.roll(q, -1, -1) - q)/dx, wR=1/np.mean(Rt**2), wF=1/np.mean(Ff**2),
                check=np.linalg.norm(Rt - ddx(F))/np.linalg.norm(Rt))


def unpack(theta, sizes):
    Ws, bs, i = [], [], 0
    for a, b in zip(sizes[:-1], sizes[1:]):
        Ws.append(theta[i:i + a*b].reshape(a, b)); i += a*b
        bs.append(theta[i:i + b]); i += b
    return Ws, bs


def forward_back(theta, sizes, X, dLdraw_fn):
    """Parity-symmetrised MLP: raw = (N(X) + N(PX))/2.  Returns loss and gradient."""
    Ws, bs = unpack(theta, sizes)
    grads = np.zeros_like(theta); raw = 0
    caches = []
    for Xi in (X, X*PARITY[sel]):
        acts = [Xi]; a = Xi
        for l, (W, b) in enumerate(zip(Ws, bs)):
            a = a @ W + b
            if l < len(Ws) - 1: a = np.tanh(a)
            acts.append(a)
        caches.append(acts); raw = raw + 0.5*a
    L, draw = dLdraw_fn(raw)
    for acts in caches:
        delta = 0.5*draw; i = len(theta)
        for l in range(len(Ws) - 1, -1, -1):
            if l < len(Ws) - 1: delta = delta*(1 - acts[l + 1]**2)
            a, b = sizes[l], sizes[l + 1]
            gb = delta.sum(0); gW = acts[l].T @ delta
            i -= b; grads[i:i + b] += gb; i -= a*b; grads[i:i + a*b] += gW.ravel()
            delta = delta @ Ws[l].T
    return L, grads


def make_loss(data, heads, w_data, pin):
    X = np.concatenate([d["feat"].reshape(-1, NFEAT)[:, sel] for d in data])
    shapes = [d["q"].shape for d in data]; offs = np.cumsum([0] + [s[0]*s[1] for s in shapes])
    nout = len(heads)
    def dLdraw(raw):
        L = 0.0; draw = np.zeros_like(raw)
        for d, sh, o0, o1 in zip(data, shapes, offs[:-1], offs[1:]):
            r = raw[o0:o1].reshape(sh + (nout,))
            Xc = X[o0:o1].reshape(sh + (len(sel),))
            g, h, f, dg, dh, df = heads_from_raw(r, heads, pin, Xc, deriv=True)
            dx = d["dx"]
            D = d["chi"]*g; Df = 0.5*(D + np.roll(D, -1, -1))
            pTf = d["p"]*d["T"]*f; Fh = Df*d["dqf"] + 0.5*(pTf + np.roll(pTf, -1, -1))
            M = (Fh - np.roll(Fh, 1, -1))/dx - d["nu"]*h*d["q"]
            e = M - d["Rt"]; eF = Fh - d["Ff"]
            N = e.size
            L += d["wR"]*np.mean(e**2) + w_data*d["wF"]*np.mean(eF**2)
            dM = 2*d["wR"]*e/N
            dFh = (dM - np.roll(dM, -1, -1))/dx + 2*w_data*d["wF"]*eF/N
            dDf = dFh*d["dqf"]; dD = 0.5*(dDf + np.roll(dDf, 1, -1))
            dpTf = 0.5*(dFh + np.roll(dFh, 1, -1))
            dr = np.zeros_like(r); j = 0
            if "g" in heads: dr[..., j] = dD*d["chi"]*dg; j += 1
            if "h" in heads: dr[..., j] = -dM*d["nu"]*d["q"]*dh; j += 1
            if "f" in heads: dr[..., j] = dpTf*d["p"]*d["T"]*df; j += 1
            draw[o0:o1] = dr.reshape(-1, nout)
        return L, draw
    return X, dLdraw


def main():
    global sel
    out = sys.argv[1]; kw = dict(a.split("=") for a in sys.argv[2:])
    heads = kw.get("heads", "g"); hidden = int(kw.get("hidden", 16)); w_data = float(kw.get("w_data", 0))
    seed = int(kw.get("seed", 0)); pin = int(kw.get("pin", 0)); iters = int(kw.get("iters", 1500))
    l2 = float(kw.get("l2", 1e-6)); nlayers = int(kw.get("layers", 2))
    sel = np.array([int(c) for c in kw.get("feats", "012345")])
    tags = kw.get("cases", ",".join(cases.GROUPS["train"])).split(",")
    data = [load_case(t) for t in tags]
    for d in data: print(f"  {d['tag']}: PDE residual vs d/dx of stored r: {d['check']:.2e}")
    if "train_d" in tags:                       # rough truth: half weight
        for d in data:
            if d["tag"] == "train_d": d["wR"] *= 0.5; d["wF"] *= 0.5
    sizes = [len(sel)] + [hidden]*nlayers + [len(heads)]
    rng = np.random.default_rng(seed)
    theta = np.concatenate([np.concatenate([(rng.standard_normal((a, b))/np.sqrt(a)).ravel(), np.zeros(b)])
                            for a, b in zip(sizes[:-1], sizes[1:])])
    X, dLdraw = make_loss(data, heads, w_data, pin)
    def fun(th):
        L, g = forward_back(th, sizes, X, dLdraw)
        return L + l2*np.sum(th**2), g + 2*l2*th
    if kw.get("gradcheck"):
        L0, g0 = fun(theta); v = rng.standard_normal(theta.size); eps = 1e-6
        print("gradcheck", (fun(theta + eps*v)[0] - fun(theta - eps*v)[0])/(2*eps), g0 @ v); return
    L0 = fun(theta)[0]
    res = minimize(fun, theta, jac=True, method="L-BFGS-B", options=dict(maxiter=iters, maxfun=iters*2))
    print(f"loss {L0:.4f} -> {res.fun:.4f}  (per case mean {res.fun/len(data):.4f}; 1.0 = no closure)  nit={res.nit}")
    Ws, bs = unpack(res.x, sizes)
    np.savez(out, heads=heads, pin=pin, sel=sel, seed=seed, loss=res.fun, w_data=w_data,
             **{f"W{i}": W for i, W in enumerate(Ws)}, **{f"b{i}": b for i, b in enumerate(bs)})
    # per-case a priori residual report, train and val
    for t in cases.GROUPS["train"] + cases.GROUPS["val"]:
        d = load_case(t); Xc, f1 = make_loss([d], heads, 0.0, pin)
        raw = mlp_forward(Xc, Ws, bs, PARITY[sel]); L, _ = f1(raw)
        print(f"  {t:8s} residual fraction {L:.3f}")


sel = np.arange(6)
if __name__ == "__main__":
    main()
