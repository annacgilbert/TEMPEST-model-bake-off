"""p3_stateless_train.py -- ridge fit of the kernel corrections in p3_stateless.py.

    python3 entries/p3_stateless_train.py <name> <families: A, B or AB> <ridge> [tmin]

Deterministic (linear least squares; no random numbers).  Data: truth histories of the
train_* cases at t = 2.5, 5, ..., 100 (train_d at half weight); each snapshot is weighted
by 1/||q_true|| so the loss is the a priori score.  Prints a priori scores on train and val.
Writes entries/p3_stateless_<name>.npz.
"""
import sys, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, os.path.join(HERE, ".."))
import cases as C
from moments3 import Grid
import p3_stateless as E

TIMES = [2.5*i for i in range(1, 41)]
SCORE = [10, 25, 50, 100]
V2 = os.environ.get("P3_V2", "") != ""                 # P3_V2=1: corrections confined to kap >~ 0.3
CENT = np.arange(-0.5, 2.6, 0.5) if V2 else E.CENT
K0 = 0.3 if V2 else 0.03
NC = len(CENT)
USE_T = os.environ.get("P3_NO_T", "") == ""     # P3_NO_T=1: fit the kernel without the time argument


def snapshot(tag, t):
    d = C.load(tag); P = d["params"]; g = Grid(P["L"], P["Nx"], P["nu0"], "coulomb", P["field"])
    h = d["hist"]; i = int(round(t/h["dt"]))
    n, u, T, q = [h[k][i] for k in "nuTq"]
    return g, g.state(n, u, n*T, t), q


def basis(g, s, t, fam):
    ph = np.exp(-1j*np.outer(g.x, g.k))
    P = E.parts(g, s, t, USE_T, CENT, K0)
    W0 = P["K0"]*P["qF"][:, None]
    q0 = E.ksum(ph, W0)
    out = []
    if "A" in fam:
        for psi in P["psis"]:
            for tf in (1.0, P["e"]):
                for m in P["mods"]:
                    out.append(E.ksum(ph, W0*psi*tf*m[:, None]))
    if "B" in fam:
        W1 = P["K1"]*E.qFdot(g, s, P, q0)[:, None]
        if not V2:
            out.append(E.ksum(ph, W1))
        for psi in P["psis"]:
            for tf in (1.0, P["e"]):
                out.append(E.ksum(ph, W1*psi*tf))
    return q0, np.array(out)


def build(tags, fam, times=TIMES):
    rows = []
    for tag in tags:
        for t in times:
            g, s, q = snapshot(tag, t); b, B = basis(g, s, t, fam)
            rows.append((tag, t, q, b, B, (0.5 if tag == "train_d" else 1.0)/np.linalg.norm(q)))
    return rows


def fit(rows, ridge):
    A = np.concatenate([(r[4]*r[5]).T for r in rows]); y = np.concatenate([(r[2] - r[3])*r[5] for r in rows])
    M = A.T@A
    return np.linalg.solve(M + ridge*np.trace(M)/len(M)*np.eye(len(M)), A.T@y)


def scores(rows, a, times=SCORE):
    o = {}
    for tag, t, q, b, B, w in rows:
        if t in times:
            o.setdefault(tag, []).append(np.linalg.norm(b + a@B - q)/np.linalg.norm(q))
    return {k: round(float(np.mean(v)), 3) for k, v in o.items()}


def unpack(a, fam):
    out = {}; i = 0
    if "A" in fam:
        out["cA"] = a[:4*NC].reshape(NC, 2, 2); i = 4*NC
    if "B" in fam:
        out["cB0"] = 0.0 if V2 else a[i]; out["cB"] = a[i+(0 if V2 else 1):].reshape(NC, 2)
    return out


if __name__ == "__main__":
    name, fam, ridge = sys.argv[1], sys.argv[2], float(sys.argv[3])
    tmin = float(sys.argv[4]) if len(sys.argv) > 4 else 0.0
    tr = build(C.GROUPS["train"], fam, [t for t in TIMES if t >= tmin]); va = build(C.GROUPS["val"], fam)
    a = fit(tr, ridge)
    print("train", scores(tr, a)); print("val  ", scores(va, a), "all times", scores(va, a, TIMES))
    np.savez(os.path.join(HERE, f"p3_stateless_{name}.npz"), fam=fam, ridge=ridge, cent=CENT, k0=K0, **unpack(a, fam))
