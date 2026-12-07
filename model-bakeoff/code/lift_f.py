"""lift_f.py -- lift a closure's fluid run back to a distribution f, with nothing fitted.

The kinetic equation of vlb.py is nonlinear only through n, u, T (in the collision operator
and in nu) and through E.  If those fields are prescribed, it is a linear Fokker--Planck
equation for f:

    df/dt + v df/dx - E_c df/dv = nu_c d/dv[ (v - u_c) f + T_c df/dv ] + H d^2f/dv^2

Here (n_c, u_c, T_c)(x, t) is the history of a 3-moment run with some closure, nu_c =
nu(n_c, T_c), E_c is the field of n_c, and f starts from the same Maxwellian as the truth.
The solution f~ is the distribution that the closure's fluid history implies.  It has its
own moments n~, u~, T~, q~.  If the closure were exact they would equal the closure's.

Measured for each closure, case and time:
    true error      T_c against the kinetic truth (the sprint score), and q_c likewise
    defect          T~ against T_c, and q~ against q_c.  Needs no kinetic truth.
    lifted error    T~ and q~ against the truth
    f distance      total variation, (1/2) int |f - f_true| dv / n_true, averaged over x, for
                    the lifted f~, for Grad's reconstruction from the closure's (n, u, T, q),
                    and for the Maxwellian of the closure's (n, u, T)
Gate: lifting the TRUE history must return the true f.  What it returns instead is the floor
of every number above (splitting, the half-step field, and the discrete collision operator,
whose equilibrium temperature differs from the prescribed T_c at O(dv^2/T)).

    python lift_f.py run [tags or groups ...] [--closures Name ...] [--nproc N]
    python lift_f.py [tags or groups ...]        # table and figures from the saved runs

Defaults: the public and hidden cases of cases.py; closures Fourier ChainClosure Chain5T
(names from entries/consolidated_2026-11-28/list.txt).  `run` reruns the kinetic truth of
each case (the case files do not hold f), prints its difference from the case file, runs
each closure in the 3-moment solver with output at every kinetic step (dt = 0.05), and
lifts each history with LiftVLB, a subclass of vlb.VLB that changes nothing in vlb.py.  It
writes ../data/lift_f_<tag>.pkl.  A closure run that fails is lifted up to its last finite
output and stays in the file with its failure time.  The report writes
../figs/lift_f_<tag>.png and ../figs/lift_f_summary.png.
"""
import sys, os, pickle, time
import numpy as np
from vlb import VLB

CONS = "entries/consolidated_2026-11-28/"
DEFAULT = ["Fourier", "ChainClosure", "Chain5T"]
DEFAULT_TAGS = ["public", "hidden"]
KEYS = ("n", "u", "T", "q")
T_SERIES = 1.0          # spacing of the saved moment series
COL = {"Fourier": "#d95f02", "ChainClosure": "#1b9e77", "Chain5T": "#7570b3"}
OTHER = ["#e7298a", "#66a61e", "#a6761d", "#666666"]


class LiftVLB(VLB):
    """vlb.VLB with the n, u, T of the collision operator and the n behind E taken from a
    prescribed history hist[k][i] = k(x, i*dt_h), linear in time between samples."""
    def __init__(self, hist, dt_h, *a, **kw):
        super().__init__(*a, **kw)
        self.hist, self.dt_h = hist, dt_h
        self._tf, self._frozen = 0.0, False

    def _fields(self):
        s = self._tf/self.dt_h
        i = min(int(np.floor(s + 1e-9)), len(self.hist["n"]) - 2); w = s - i
        return {k: (1 - w)*self.hist[k][i] + w*self.hist[k][i + 1] for k in ("n", "u", "T")}

    def moments(self, f=None):
        return self._fields() if self._frozen else super().moments(f)

    def _collide(self, tau):
        self._frozen = True
        try:
            super()._collide(tau)
        finally:
            self._frozen = False

    def _v_shift(self, tau):
        E = self.efield(self._fields()["n"])
        if not np.any(E):
            return
        fh = np.fft.fft(self.f, axis=1)
        fh *= np.exp(1j*self.kv[None, :]*E[:, None]*tau)
        self.f = np.real(np.fft.ifft(fh, axis=1))

    def step(self, dt):
        self._tf = self.t;        self._collide(dt/2); self._x_shift(dt/2)
        self._tf = self.t + dt/2; self._v_shift(dt);   self._x_shift(dt/2)
        self._tf = self.t + dt;   self._collide(dt/2)
        self.t += dt


def path(tag):
    return f"../data/lift_f_{tag}.pkl"


def advance(sim, nsteps, dt, times):
    """Step sim, returning its moments at every step and f (float32) at the listed times."""
    hist = {k: np.full((nsteps + 1, sim.Nx), np.nan) for k in KEYS}; fs = {}
    def store(i):
        m = sim.moments()
        for k in KEYS: hist[k][i] = m[k]
    store(0)
    for i in range(1, nsteps + 1):
        sim.step(dt); store(i)
        for tt in times:
            if abs(sim.t - tt) < 1e-9: fs[tt] = sim.f.astype(np.float32)
    return hist, fs


def run_case(job):
    tag, names = job
    import harness as H, cases
    from moments3 import Grid, a_priori
    spec = {os.path.basename(s).split(":")[1]: s for s in open(CONS + "list.txt").read().split()}
    P = cases.params(tag); T0, heat = H.problem(P)
    Nx, Nv, dt = cases.NX, cases.NV, cases.DT
    nst = int(round(H.TIMES[-1]/dt)); every = int(round(T_SERIES/dt))
    kin = dict(nu0=P["nu0"], nu_model="coulomb", field=P["field"], heating=heat)
    sub = lambda h: {k: h[k][::every].copy() for k in KEYS}
    log = [f"== {tag}  {P}"]

    t0 = time.time()
    s = VLB(P["L"], Nx, Nv, P["vmax"], **kin); s.set_maxwellian(1.0, 0.0, T0(s.x))
    htrue, ftrue = advance(s, nst, dt, H.TIMES)
    ref = cases.load(tag)["truth"]
    dref = max(abs(htrue["T"][int(round(tt/dt))] - ref[tt]["T"]).max() for tt in H.TIMES)
    log.append(f"  truth: {time.time()-t0:.0f}s  max|T - T(case file)| = {dref:.1e}")

    def lift(hist, n_ok):
        t0 = time.time()
        L = LiftVLB(hist, dt, P["L"], Nx, Nv, P["vmax"], **kin); L.set_maxwellian(1.0, 0.0, T0(L.x))
        h, fs = advance(L, n_ok, dt, H.TIMES)
        full = {k: np.full((nst + 1, Nx), np.nan) for k in KEYS}
        for k in KEYS: full[k][:n_ok + 1] = h[k]
        return dict(series=sub(full), f=fs, wall=time.time() - t0, min_f=float(L.f.min()/L.f.max()))

    gate = lift(htrue, nst)
    log.append(f"  gate (lift of the true history): {gate['wall']:.0f}s")

    g = Grid(P["L"], Nx, P["nu0"], "coulomb", P["field"]); tgrid = dt*np.arange(nst + 1); runs = {}
    for name in names:
        cls = H.load_entry(spec[name])
        snaps, status, wall = H.run_fluid(g, cls(), T0(g.x), list(tgrid[1:]), heat)
        h = {k: np.full((nst + 1, Nx), np.nan) for k in KEYS}
        h["n"][0], h["u"][0], h["T"][0] = 1.0, 0.0, T0(g.x)
        with np.errstate(all="ignore"):
            h["q"][0] = a_priori(cls(), g, dict(n=h["n"][0], u=h["u"][0], T=h["T"][0], t=0.0))
        n_ok = 0
        for i, tt in enumerate(tgrid[1:], 1):
            if tt not in snaps: break
            for k in KEYS: h[k][i] = snaps[tt][k]
            n_ok = i
        post = {tt: H.post_score(h["T"][int(round(tt/dt))], ref[tt]["T"]) for tt in H.TIMES if tt <= n_ok*dt + 1e-9}
        runs[name] = dict(status=status, wall=wall, post=post, fluid=sub(h), lift=lift(h, n_ok) if n_ok > 0 else None)
        log.append(f"  {name:14s} {status}  fluid {wall:.0f}s  a posteriori T: "
                   + " ".join(f"{v:.4f}" for v in post.values()))
    out = dict(tag=tag, params=dict(P, Nx=Nx, Nv=Nv, dt=dt), x=s.x, v=s.v, times=list(H.TIMES),
               t_series=T_SERIES*np.arange(nst//every + 1),
               truth=dict(series=sub(htrue), f=ftrue, dref=float(dref)), gate=gate, runs=runs)
    pickle.dump(out, open(path(tag), "wb"))
    return "\n".join(log)


# ---------------- report ----------------
def maxwellian(v, n, u, T):
    return n[:, None]/np.sqrt(2*np.pi*T[:, None])*np.exp(-0.5*(v[None, :] - u[:, None])**2/T[:, None])


def grad_f(v, n, u, T, q):
    w = (v[None, :] - u[:, None])/np.sqrt(T[:, None])
    return maxwellian(v, n, u, T)*(1 + (q/(3*n*T**1.5))[:, None]*(w**3 - 3*w))


def tv(f, ftrue, dv):
    """Total variation distance between f/n and ftrue/n at each x (0 = same, 1 = disjoint)."""
    return 0.5*abs(f - ftrue).sum(1)*dv/(ftrue.sum(1)*dv)


def metrics(d, name, t):
    """All numbers for one run at one time; name = None gives the gate (lift of the truth)."""
    import harness as H
    i = int(round(t/T_SERIES)); v = d["v"]; dv = v[1] - v[0]
    tr = {k: d["truth"]["series"][k][i] for k in KEYS}; ft = d["truth"]["f"][t].astype(float)
    r = d["gate"] if name is None else d["runs"][name]["lift"]
    c = tr if name is None else {k: d["runs"][name]["fluid"][k][i] for k in KEYS}
    if r is None or t not in r["f"]:
        return None
    lf = {k: r["series"][k][i] for k in KEYS}; fl = r["f"][t].astype(float)
    dT = lambda a, b, ref: float(np.linalg.norm(a - b)/np.linalg.norm(ref - ref.mean()))
    fg = grad_f(v, c["n"], c["u"], c["T"], c["q"])
    return dict(err_T=H.post_score(c["T"], tr["T"]), err_q=H.rel_q(c["q"], tr["q"]),
                def_T=dT(lf["T"], c["T"], c["T"]), def_q=float(np.linalg.norm(lf["q"] - c["q"])/np.linalg.norm(lf["q"])),
                lift_T=H.post_score(lf["T"], tr["T"]), lift_q=H.rel_q(lf["q"], tr["q"]),
                tv_lift=float(tv(fl, ft, dv).mean()), tv_grad=float(tv(fg, ft, dv).mean()),
                tv_maxw=float(tv(maxwellian(v, c["n"], c["u"], c["T"]), ft, dv).mean()),
                min_lift=float(fl.min()/ft.max()), min_grad=float(fg.min()/ft.max()))


def spearman(a, b):
    ra, rb = np.argsort(np.argsort(a)), np.argsort(np.argsort(b))
    return float(np.corrcoef(ra, rb)[0, 1])


def report(tags):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs("../figs", exist_ok=True)
    cols = ["err_T", "def_T", "lift_T", "err_q", "def_q", "lift_q", "tv_maxw", "tv_grad", "tv_lift", "min_grad", "min_lift"]
    head = f"{'case':15s} {'closure':13s} {'when':>5s} " + " ".join(f"{c:>8s}" for c in cols)
    print("err = closure against truth; def = lifted against closure (no truth used); lift = lifted against truth;")
    print("tv = total variation distance of f from the true f, mean over x; min = min f / max f_true.\n")
    print(head)
    pts = []
    for tag in tags:
        try:
            d = pickle.load(open(path(tag), "rb"))
        except FileNotFoundError:
            print(f"{tag}: missing {path(tag)}; run `python lift_f.py run {tag}`"); continue
        fld = "Poisson" if d["params"]["field"] == "poisson" else "field-free"
        for name in [None] + list(d["runs"]):
            label = "(true history)" if name is None else name
            M = {t: metrics(d, name, t) for t in d["times"]}
            if name is not None and d["runs"][name]["status"] != "ok":
                print(f"{tag:15s} {label:13s} {d['runs'][name]['status']}")
            ok = [t for t in d["times"] if M[t] is not None]
            if not ok: continue
            rows = [("mean", {c: float(np.mean([M[t][c] for t in ok])) for c in cols})] if len(ok) == len(d["times"]) else []
            rows += [(f"t={t}", M[t]) for t in ok if t == d["times"][-1]]
            for when, m in rows:
                print(f"{tag:15s} {label:13s} {when:>5s} " + " ".join(f"{m[c]:8.4f}" for c in cols))
            if name is not None:
                pts += [dict(tag=tag, fld=fld, name=name, t=t, **M[t]) for t in ok]
        figure_case(plt, d, tag, fld)
    if not pts:
        return
    names = list(dict.fromkeys(p["name"] for p in pts)); col = dict(COL)
    for j, n in enumerate(n for n in names if n not in col): col[n] = OTHER[j % len(OTHER)]
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.4))
    for a, (ex, dy, ttl) in zip(ax, [("err_T", "def_T", "Temperature"), ("err_q", "def_q", "Heat flux")]):
        for p in pts:
            a.loglog(p[ex], p[dy], "o" if p["fld"] == "Poisson" else "s", color=col[p["name"]], ms=5,
                     mfc=col[p["name"]] if p["t"] == 100 else "none")
        lo = min(min(p[ex], p[dy]) for p in pts)/1.5; hi = max(max(p[ex], p[dy]) for p in pts)*1.5
        a.plot([lo, hi], [lo, hi], "k:", lw=0.8)
        rho = spearman([p[ex] for p in pts], [p[dy] for p in pts])
        a.set_xlabel("true error (closure against kinetic truth)"); a.set_ylabel("defect (lifted against closure)")
        a.set_title(f"{ttl}: rank correlation {rho:.2f} over {len(pts)} points", fontsize=10)
        print(f"\n{ttl}: Spearman rank correlation of defect with true error = {rho:.3f} ({len(pts)} points: closure x case x time)")
        for n in names:
            sel = [p for p in pts if p["name"] == n]
            rat = [p[dy]/p[ex] for p in sel]
            rw = spearman([p[ex] for p in sel], [p[dy] for p in sel]) if len(sel) > 2 else float("nan")
            print(f"  {n:14s} defect/error: median {np.median(rat):.2f}, range {min(rat):.2f} to {max(rat):.2f};"
                  f" rank correlation within this closure {rw:.2f}")
    for n in names: ax[0].plot([], [], "o", color=col[n], label=n)
    ax[0].plot([], [], "ko", label="Poisson"); ax[0].plot([], [], "ks", label="field-free")
    ax[0].plot([], [], "ko", mfc="none", label="open: t < 100"); ax[0].legend(fontsize=7)
    fig.tight_layout(); fig.savefig("../figs/lift_f_summary.png", dpi=150); plt.close(fig)
    print("\nwrote ../figs/lift_f_summary.png and ../figs/lift_f_<tag>.png")


def figure_case(plt, d, tag, fld):
    x, v = d["x"], d["v"]; names = list(d["runs"]); col = dict(COL)
    for j, n in enumerate(n for n in names if n not in col): col[n] = OTHER[j % len(OTHER)]
    times = [d["times"][1], d["times"][-1]]
    fig, ax = plt.subplots(len(times), 4, figsize=(17, 4.2*len(times)))
    for row, t in zip(ax, times):
        i = int(round(t/T_SERIES)); tr = {k: d["truth"]["series"][k][i] for k in KEYS}
        ft = d["truth"]["f"][t].astype(float); ix = int(np.argmax(abs(tr["q"])))
        row[2].plot(x, tr["q"], "k", lw=1.6, label="truth")
        row[3].semilogy(v, np.maximum(ft[ix], 1e-12), "k", lw=1.6, label="truth")
        for n in names:
            r = d["runs"][n]
            if r["lift"] is None or t not in r["lift"]["f"]: continue
            c = {k: r["fluid"][k][i] for k in KEYS}; lf = {k: r["lift"]["series"][k][i] for k in KEYS}
            row[0].semilogy(x, abs(c["T"] - tr["T"]) + 1e-12, color=col[n], label=n)
            row[1].semilogy(x, abs(lf["T"] - c["T"]) + 1e-12, color=col[n], label=n)
            row[2].plot(x, c["q"], "--", color=col[n], lw=1); row[2].plot(x, lf["q"], color=col[n], lw=1, label=f"{n}, lifted")
            fg = grad_f(v, c["n"], c["u"], c["T"], c["q"])[ix]
            row[3].semilogy(v, np.maximum(r["lift"]["f"][t][ix], 1e-12), color=col[n], lw=1, label=f"{n}, lifted")
            row[3].semilogy(v, np.where(fg > 0, fg, np.nan), "--", color=col[n], lw=1)
        gT = abs(d["gate"]["series"]["T"][i] - tr["T"]) + 1e-12
        row[1].semilogy(x, gT, "k:", lw=1, label="floor (lift of true history)")
        row[0].set_title(f"t = {t}: true error |T_c - T_true|", fontsize=10)
        row[1].set_title("defect |T_lifted - T_c| (no truth used)", fontsize=10)
        row[2].set_title("q: truth, closure (dashed), lifted (solid)", fontsize=10)
        row[3].set_title(f"f(v) at x = {x[ix]:.0f}: Grad (dashed, where > 0), lifted (solid)", fontsize=10)
        row[0].set_ylim(1e-6, 1); row[1].set_ylim(1e-6, 1); row[3].set_ylim(1e-8, 2)
        for a in row[:3]: a.set_xlabel("x")
        row[3].set_xlabel("v")
        for a in row: a.legend(fontsize=6)
    fig.suptitle(f"{tag} ({fld}): lifting each closure's fluid history to f", fontsize=11)
    fig.tight_layout(); fig.savefig(f"../figs/lift_f_{tag}.png", dpi=130); plt.close(fig)


def main():
    import cases
    a = sys.argv[1:]; do_run = bool(a) and a[0] == "run"
    if do_run: a = a[1:]
    names, nproc, tags, mode = [], 4, [], "tags"
    for w in a:
        if w in ("--closures", "--nproc"): mode = w
        elif mode == "--closures": names.append(w)
        elif mode == "--nproc": nproc = int(w); mode = "tags"
        else: tags.append(w)
    tags = cases.expand(tags or DEFAULT_TAGS); names = names or DEFAULT
    if not do_run:
        return report(tags)
    os.makedirs("../data", exist_ok=True)
    from multiprocessing import Pool
    t0 = time.time()
    with Pool(min(nproc, len(tags))) as pool:
        for log in pool.imap(run_case, [(t, names) for t in tags]):
            print(log, flush=True)
    print(f"total {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
