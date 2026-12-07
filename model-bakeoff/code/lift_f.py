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

    python lift_f.py run [tags or groups ...] [--closures Name ... | all] [--nproc N] [--fresh]
    python lift_f.py [tags or groups ...]        # table and figures from the saved runs

Defaults: the public and hidden cases of cases.py; closures Fourier ChainClosure Chain5T.
Names are those of entries/consolidated_2026-11-28/list.txt, the sprint baselines
FluxLimited, FixedKernel, Grad4, and the classes in entries/colleagues.txt; `all` is all of
them.  For a case with no saved file (or with --fresh) `run` first reruns the kinetic truth
(the case files do not hold f), prints its difference from the case file, and lifts the true
history.  It then runs each named closure in the 3-moment solver with output at every
kinetic step (dt = 0.05), lifts its history with LiftVLB, a subclass of vlb.VLB that changes
nothing in vlb.py, and adds it to ../data/lift_f_<tag>.pkl, replacing an earlier run of the
same closure.  A closure run that fails is lifted up to its last finite output and stays in
the file with its failure time.  The report prints the table and writes to
../figs/: lift_f_<tag>.png (profiles, the three default closures), lift_f_summary.png/.pdf
(defect against true error, every closure that runs every case to the end), and for the
slides lift_f_profiles.pdf, lift_f_table.tex and lift_f_numbers.tex.  Labels and row order
come from make_closure_slides.py.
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


# closures with no line in the consolidated list: sprint baselines (as in make_closure_slides.py)
EXTRA = {"FluxLimited": "closures.py:FluxLimited", "FixedKernel": "closures.py:LinearKernel", "Grad4": "closures.py:Grad4"}


def specs():
    """{name: 'file.py:Class'} for the consolidated list, the sprint baselines and entries/colleagues.txt."""
    sp = {os.path.basename(s).split(":")[1]: s for s in open(CONS + "list.txt").read().split()}
    sp.update(EXTRA)
    if os.path.exists("entries/colleagues.txt"):
        for ln in open("entries/colleagues.txt"):
            ln = ln.split("#")[0].split("|")[0].strip()
            if ln: sp[ln.split(":")[-1]] = ln
    return sp


def _setup(tag):
    import harness as H, cases
    P = cases.params(tag); T0, heat = H.problem(P)
    Nx, Nv, dt = cases.NX, cases.NV, cases.DT
    nst = int(round(H.TIMES[-1]/dt)); every = int(round(T_SERIES/dt))
    kin = dict(nu0=P["nu0"], nu_model="coulomb", field=P["field"], heating=heat)
    sub = lambda h: {k: h[k][::every].copy() for k in KEYS}
    def lift(hist, n_ok):
        t0 = time.time()
        L = LiftVLB(hist, dt, P["L"], Nx, Nv, P["vmax"], **kin); L.set_maxwellian(1.0, 0.0, T0(L.x))
        h, fs = advance(L, n_ok, dt, H.TIMES)
        full = {k: np.full((nst + 1, Nx), np.nan) for k in KEYS}
        for k in KEYS: full[k][:n_ok + 1] = h[k]
        return dict(series=sub(full), f=fs, wall=time.time() - t0, min_f=float(L.f.min()/L.f.max()))
    return H, cases, P, T0, heat, Nx, Nv, dt, nst, every, kin, sub, lift


def truth_case(tag):
    """Kinetic truth with f kept, and the gate (lift of the true history).  Starts the case file."""
    H, cases, P, T0, heat, Nx, Nv, dt, nst, every, kin, sub, lift = _setup(tag)
    t0 = time.time()
    s = VLB(P["L"], Nx, Nv, P["vmax"], **kin); s.set_maxwellian(1.0, 0.0, T0(s.x))
    htrue, ftrue = advance(s, nst, dt, H.TIMES)
    ref = cases.load(tag)["truth"]
    dref = max(abs(htrue["T"][int(round(tt/dt))] - ref[tt]["T"]).max() for tt in H.TIMES)
    wall = time.time() - t0
    gate = lift(htrue, nst)
    out = dict(tag=tag, params=dict(P, Nx=Nx, Nv=Nv, dt=dt), x=s.x, v=s.v, times=list(H.TIMES),
               t_series=T_SERIES*np.arange(nst//every + 1),
               truth=dict(series=sub(htrue), f=ftrue, dref=float(dref)), gate=gate, runs={})
    pickle.dump(out, open(path(tag), "wb"))
    return f"{tag:15s} truth {wall:.0f}s  max|T - T(case file)| = {dref:.1e}  gate {gate['wall']:.0f}s"


def closure_case(job):
    """One closure on one case: fluid run with output at every kinetic step, then the lift."""
    tag, name = job
    H, cases, P, T0, heat, Nx, Nv, dt, nst, every, kin, sub, lift = _setup(tag)
    from moments3 import Grid, a_priori
    cls = H.load_entry(specs()[name]); ref = cases.load(tag)["truth"]
    g = Grid(P["L"], Nx, P["nu0"], "coulomb", P["field"]); tgrid = dt*np.arange(nst + 1)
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
    with np.errstate(all="ignore"):
        run = dict(status=status, wall=wall, post=post, fluid=sub(h), lift=lift(h, n_ok) if n_ok > 0 else None)
    return tag, name, run, (f"{tag:15s} {name:14s} {status}  fluid {wall:.0f}s  a posteriori T: "
                            + " ".join(f"{v:.4f}" for v in post.values()))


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


def labels():
    """Slide labels and row order, from make_closure_slides.py (baselines first, colleagues last)."""
    import make_closure_slides as M
    lab = {k: l for k, l, _ in M.ROWS}; lab.update({k: l for k, l, _ in M.EXTRA}); lab.update({k: l for k, l, _ in M.colleagues()})
    base = ["Fourier", "FluxLimited", "FixedKernel", "LocalKernel", "Grad4"]
    order = base + [k for k, _, _ in M.ROWS if k not in base] + [k for k, _, _ in M.colleagues()]
    return lab, order


def colours(names):
    import matplotlib.pyplot as plt
    col = dict(COL); rest = [n for n in names if n not in col]; cm = plt.get_cmap("tab20")
    for j, n in enumerate(rest): col[n] = cm((j + 2) % 20)
    return col


def report(tags):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    os.makedirs("../figs", exist_ok=True)
    lab, order = labels()
    cols = ["err_T", "def_T", "lift_T", "err_q", "def_q", "lift_q", "tv_maxw", "tv_grad", "tv_lift", "min_grad", "min_lift"]
    head = f"{'case':15s} {'closure':14s} {'when':>5s} " + " ".join(f"{c:>8s}" for c in cols)
    print("err = closure against truth; def = lifted against closure (no truth used); lift = lifted against truth;")
    print("tv = total variation distance of f from the true f, mean over x; min = min f / max f_true.\n")
    print(head)
    pts, gate, fails, data = [], [], {}, {}
    for tag in tags:
        try:
            d = pickle.load(open(path(tag), "rb"))
        except FileNotFoundError:
            print(f"{tag}: missing {path(tag)}; run `python lift_f.py run {tag}`"); continue
        data[tag] = d
        fld = "Poisson" if d["params"]["field"] == "poisson" else "field-free"
        present = [n for n in order if n in d["runs"]] + [n for n in d["runs"] if n not in order]
        for name in [None] + present:
            label = "(true history)" if name is None else name
            M = {t: metrics(d, name, t) for t in d["times"]}
            if name is not None and d["runs"][name]["status"] != "ok":
                print(f"{tag:15s} {label:14s} {d['runs'][name]['status']}")
                fails.setdefault(name, {})[tag] = float(d["runs"][name]["status"].split("t=")[1].split()[0])
            ok = [t for t in d["times"] if M[t] is not None]
            if not ok: continue
            rows = [("mean", {c: float(np.mean([M[t][c] for t in ok])) for c in cols})] if len(ok) == len(d["times"]) else []
            rows += [(f"t={t}", M[t]) for t in ok if t == d["times"][-1]]
            for when, m in rows:
                print(f"{tag:15s} {label:14s} {when:>5s} " + " ".join(f"{m[c]:8.4f}" for c in cols))
            if name is None:
                gate += [dict(tag=tag, t=t, **M[t]) for t in ok]
            elif name not in fails:
                pts += [dict(tag=tag, fld=fld, name=name, t=t, **M[t]) for t in ok]
        figure_case(plt, d, tag, fld)
    pts = [p for p in pts if p["name"] not in fails]        # a closure that fails on any case is reported, not pooled
    if not pts:
        return
    names = [n for n in order if any(p["name"] == n for p in pts)]; col = colours(names)
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.6)); stats = {}
    for a, (ex, dy, ttl, key) in zip(ax, [("err_T", "def_T", "Temperature", "T"), ("err_q", "def_q", "Heat flux", "q")]):
        for p in pts:
            a.loglog(p[ex], p[dy], "o" if p["fld"] == "Poisson" else "s", color=col[p["name"]], ms=4,
                     mfc=col[p["name"]] if p["t"] == 100 else "none")
        lo = min(min(p[ex], p[dy]) for p in pts)/1.5; hi = max(max(p[ex], p[dy]) for p in pts)*1.5
        a.plot([lo, hi], [lo, hi], "k:", lw=0.8)
        rho = spearman([p[ex] for p in pts], [p[dy] for p in pts]); rat = np.array([p[dy]/p[ex] for p in pts])
        # one point per closure: its mean over cases and times
        mx = [np.mean([p[ex] for p in pts if p["name"] == n]) for n in names]
        my = [np.mean([p[dy] for p in pts if p["name"] == n]) for n in names]
        within = [spearman([p[ex] for p in pts if p["name"] == n], [p[dy] for p in pts if p["name"] == n]) for n in names]
        stats[key] = dict(rho=rho, rho_closure=spearman(mx, my), med=float(np.median(rat)), lo=float(rat.min()), hi=float(rat.max()),
                          over=float(np.mean(rat > 1)), within_lo=min(within), within_hi=max(within), within_med=float(np.median(within)))
        a.set_xlabel("true error (closure against kinetic truth)"); a.set_ylabel("defect (lifted against closure, no truth used)")
        a.set_title(f"{ttl}: rank correlation {rho:.2f} over {len(pts)} points", fontsize=10)
        print(f"\n{ttl}: Spearman rank correlation of defect with true error = {rho:.3f} ({len(pts)} points: closure x case x time);"
              f" {stats[key]['rho_closure']:.3f} between the {len(names)} closures' means")
        print(f"  defect/error over all points: median {np.median(rat):.2f}, range {rat.min():.2f} to {rat.max():.2f}, above 1 in {100*np.mean(rat > 1):.0f}%")
        for n, rw in zip(names, within):
            r = [p[dy]/p[ex] for p in pts if p["name"] == n]
            print(f"  {n:14s} defect/error: median {np.median(r):.2f}, range {min(r):.2f} to {max(r):.2f};"
                  f" rank correlation within this closure {rw:.2f}")
    for n in names: ax[1].plot([], [], "o", color=col[n], label=n)
    ax[0].plot([], [], "ko", label="Poisson, t = 100"); ax[0].plot([], [], "ks", label="field-free, t = 100")
    ax[0].plot([], [], "ko", mfc="none", label="open: t = 10, 25, 50"); ax[0].legend(fontsize=7)
    ax[1].legend(fontsize=5.5, ncol=2, loc="lower right")
    fig.tight_layout(); fig.savefig("../figs/lift_f_summary.png", dpi=150); fig.savefig("../figs/lift_f_summary.pdf"); plt.close(fig)

    # ---- table and numbers for the slides ----
    num = lambda v: f"{v:.3f}"
    tcols = ["err_T", "def_T", "err_q", "def_q", "tv_grad", "tv_lift"]
    mean = {n: {c: float(np.mean([p[c] for p in pts if p["name"] == n])) for c in tcols} for n in names}
    allnames = [n for n in order if n in mean or n in fails]
    L = [r"\begin{tabular}{@{}lcccccc@{}}", r"\toprule",
         r" & \multicolumn{2}{c}{Temperature} & \multicolumn{2}{c}{Heat flux} & \multicolumn{2}{c}{Distance of $f$ from truth}\\",
         r"\cmidrule(lr){2-3}\cmidrule(lr){4-5}\cmidrule(l){6-7}",
         r"Closure & true error & defect & true error & defect & Grad form & lifted\\", r"\midrule"]
    for n in allnames:
        if n in ("ChainClosure", "TunedChain", "QuasiSteady"): L.append(r"\addlinespace[2pt]")
        if n in fails:
            L.append(f"{lab.get(n, n)} & \\multicolumn{{6}}{{c}}{{fluid run fails on every case, first at $t={min(fails[n].values()):.1f}$}}\\\\")
        else:
            L.append(f"{lab.get(n, n)} & " + " & ".join(num(mean[n][c]) for c in tcols) + r"\\")
    gm = {c: float(np.mean([g[c] for g in gate])) for c in ("lift_T", "lift_q", "tv_grad", "tv_lift")}
    L += [r"\midrule", f"True history (the gate) & 0 & {gm['lift_T']:.4f} & 0 & {gm['lift_q']:.4f} & {num(gm['tv_grad'])} & {gm['tv_lift']:.4f}\\\\",
          r"\bottomrule", r"\end{tabular}"]
    open("../figs/lift_f_table.tex", "w").write("\n".join(L) + "\n")
    better = lambda a, b: int(sum(mean[n][a] < mean[n][b] for n in names))
    mac = dict(liftN=len(pts), liftNclosures=len(names), liftNcases=len(data), liftNfail=len(fails),
               liftRhoT=f"{stats['T']['rho']:.2f}", liftRhoQ=f"{stats['q']['rho']:.2f}",
               liftRhoClosureT=f"{stats['T']['rho_closure']:.2f}", liftRhoClosureQ=f"{stats['q']['rho_closure']:.2f}",
               liftWithinLoT=f"{stats['T']['within_lo']:.2f}", liftWithinHiT=f"{stats['T']['within_hi']:.2f}", liftWithinMedT=f"{stats['T']['within_med']:.2f}",
               liftRatioMedT=f"{stats['T']['med']:.2f}", liftRatioLoT=f"{stats['T']['lo']:.2f}", liftRatioHiT=f"{stats['T']['hi']:.2f}",
               liftRatioMedQ=f"{stats['q']['med']:.2f}", liftRatioLoQ=f"{stats['q']['lo']:.2f}", liftRatioHiQ=f"{stats['q']['hi']:.2f}",
               liftOverT=f"{100*stats['T']['over']:.0f}", liftOverQ=f"{100*stats['q']['over']:.0f}",
               liftGateT=f"{max(g['lift_T'] for g in gate):.4f}", liftGateQ=f"{max(g['lift_q'] for g in gate):.4f}",
               liftGateTV=f"{max(g['tv_lift'] for g in gate):.5f}", liftGradTruthTV=num(gm["tv_grad"]),
               liftTVbetter=better("tv_lift", "tv_grad"),
               liftMinGrad=f"{-100*min(p['min_grad'] for p in pts):.1f}", liftMinLift=f"{-100*min(p['min_lift'] for p in pts):.3f}",
               liftWall=f"{np.mean([d['gate']['wall'] for d in data.values()]):.0f}")
    open("../figs/lift_f_numbers.tex", "w").write("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in mac.items()))
    print("\n" + "  ".join(f"{k}={v}" for k, v in mac.items()))
    if "public_poisson" in data:
        figure_slide(plt, data["public_poisson"], lab)
    print("\nwrote ../figs/lift_f_summary.{png,pdf}, lift_f_<tag>.png, lift_f_profiles.pdf, lift_f_table.tex, lift_f_numbers.tex")


def figure_slide(plt, d, lab, t=100):
    """Public Poisson problem at one time, for the slides: true error, defect, and f at the front."""
    x, v = d["x"], d["v"]; names = [n for n in DEFAULT if n in d["runs"]]; i = int(round(t/T_SERIES))
    tr = {k: d["truth"]["series"][k][i] for k in KEYS}; ft = d["truth"]["f"][t].astype(float); ix = int(np.argmax(abs(tr["q"])))
    fig, ax = plt.subplots(1, 3, figsize=(12.5, 3.7))
    ax[2].semilogy(v, np.maximum(ft[ix], 1e-12), "k", lw=2, label="kinetic truth")
    for n in names:
        r = d["runs"][n]; c = {k: r["fluid"][k][i] for k in KEYS}; lf = r["lift"]["series"]["T"][i]
        ax[0].semilogy(x, abs(c["T"] - tr["T"]) + 1e-12, color=COL[n], label=lab.get(n, n))
        ax[1].semilogy(x, abs(lf - c["T"]) + 1e-12, color=COL[n], label=lab.get(n, n))
    n = names[0]; c = {k: d["runs"][n]["fluid"][k][i] for k in KEYS}; fg = grad_f(v, c["n"], c["u"], c["T"], c["q"])[ix]
    ax[2].semilogy(v, np.where(fg > 0, fg, np.nan), "--", color=COL[n], lw=1.2, label=f"{lab.get(n, n)}: Grad form (gaps: negative)")
    ax[2].semilogy(v, np.maximum(d["runs"][n]["lift"]["f"][t][ix], 1e-12), color=COL[n], lw=1.2, label=f"{lab.get(n, n)}: lifted")
    ax[1].semilogy(x, abs(d["gate"]["series"]["T"][i] - tr["T"]) + 1e-12, "k:", lw=1, label="floor: lift of the true history")
    ax[0].set_title(r"true error $|T_c - T_{\rm true}|$", fontsize=10); ax[1].set_title(r"defect $|\tilde T - T_c|$, no truth used", fontsize=10)
    ax[2].set_title(f"$f(v)$ at $x = {x[ix]:.0f}$, where $|q|$ is largest", fontsize=10)
    for a in ax[:2]: a.set_ylim(1e-6, 1); a.set_xlabel("$x$"); a.legend(fontsize=7, loc="lower center")
    ax[2].set_ylim(1e-7, 2); ax[2].set_xlabel("$v$"); ax[2].legend(fontsize=7, loc="lower center")
    fig.tight_layout(); fig.savefig("../figs/lift_f_profiles.pdf"); plt.close(fig)


def figure_case(plt, d, tag, fld):
    x, v = d["x"], d["v"]; names = [n for n in DEFAULT if n in d["runs"]]; col = COL      # the three default closures only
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
    names, nproc, tags, mode, fresh = [], 4, [], "tags", False
    for w in a:
        if w == "--fresh": fresh = True
        elif w in ("--closures", "--nproc"): mode = w
        elif mode == "--closures": names.append(w)
        elif mode == "--nproc": nproc = int(w); mode = "tags"
        else: tags.append(w)
    tags = cases.expand(tags or DEFAULT_TAGS); names = list(specs()) if names == ["all"] else names or DEFAULT
    if not do_run:
        return report(tags)
    os.makedirs("../data", exist_ok=True)
    from multiprocessing import Pool
    unknown = [n for n in names if n not in specs()]
    if unknown: raise SystemExit(f"unknown closures {unknown}; known: {sorted(specs())}")
    t0 = time.time()
    with Pool(nproc) as pool:
        for log in pool.imap(truth_case, [t for t in tags if fresh or not os.path.exists(path(t))]):
            print(log, flush=True)
        data = {t: pickle.load(open(path(t), "rb")) for t in tags}
        for tag, name, run, log in pool.imap_unordered(closure_case, [(t, n) for n in names for t in tags], chunksize=1):
            data[tag]["runs"][name] = run
            pickle.dump(data[tag], open(path(tag), "wb"))
            print(f"{time.time()-t0:5.0f}s  {log}", flush=True)
    print(f"total {time.time()-t0:.0f}s")


if __name__ == "__main__":
    main()
