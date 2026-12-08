"""make_f_movie.py -- movie of the kinetic distribution f(x, v, t) on a public hot-spot
problem, next to what each closure model implies for f.

A closure model does not carry f.  It carries n, u, T and its heat flux q.  The distribution
those four numbers imply, to lowest order, is a Maxwellian with one Hermite correction
(Grad's reconstruction):

    f_c(v) = n/sqrt(2 pi T) exp(-w^2/2) [1 + q/(3 p sqrt(T)) (w^3 - 3 w)],   w = (v - u)/sqrt(T)

It has exactly the model's n, u, T and q.  It can be negative where q is large; the movie
shows that as it is.  The kinetic f is drawn as a histogram over the velocity cells.

    python make_f_movie.py run [field] [Name ...]   # field = poisson (default) or none
    python make_f_movie.py [field] [x1 x2 x3]       # build the movie from the saved run

`run` steps vlb.VLB exactly as cases.py does (256 x 256, dt = 0.05), saves f every DT_FRAME,
runs the named closures (default: Fourier ChainClosure Chain5T; names as in lift_f.py: the
consolidated list, the sprint baselines FluxLimited, FixedKernel, Grad4, and colleagues') in the 3-moment solver with the same output times,
and writes ../data/f_movie_<field>.pkl.  It prints the difference between its truth moments
and the saved case file at t = 10, 25, 50, 100.  A closure run that fails stays in the file
with its failure time, and its curves stop there.

The build writes ../figs/f_movie_<field>.gif (and .mp4 when ffmpeg is installed), and one PDF
still every FRAME_STEP in time to ../figs/f_movie_<field>_frames/ for the slides.
"""
import sys, os, pickle, time, shutil
import numpy as np

CONS = "entries/consolidated_2026-11-28/"
DT_FRAME = 1.0
FRAME_STEP = 2.0        # time between the stills written for the slides (played by the animate package)
DEFAULT = ["Fourier", "ChainClosure", "Chain5T"]
XS = [200.0, 150.0, 100.0]
LABEL = {"FluxLimited": "Flux-limited", "FixedKernel": r"Kernel, fixed $\lambda$", "LocalKernel": r"Kernel, local $\lambda$",
         "ChainClosure": "Chain closure", "DepthSrc": "Chain + depth kernel", "Chain5T": "5-moment chain, $T$ source"}
COL = ["#d95f02", "#1b9e77", "#7570b3", "#e7298a", "#66a61e"]


def out_path(field):
    return f"../data/f_movie_{field}.pkl"


def run(field, names):
    import harness as H, cases
    from vlb import VLB
    from moments3 import Grid, a_priori
    from lift_f import specs
    spec = specs()            # the consolidated list, the sprint baselines and colleagues' entries
    tag = f"public_{field}"; P = cases.params(tag); T0, heat = H.problem(P)
    Nx, Nv, dt = cases.NX, cases.NV, cases.DT
    s = VLB(P["L"], Nx, Nv, P["vmax"], nu0=P["nu0"], nu_model="coulomb", field=P["field"], heating=heat)
    s.set_maxwellian(1.0, 0.0, T0(s.x))
    nfr = int(round(H.TIMES[-1]/DT_FRAME)); every = int(round(DT_FRAME/dt))
    keys = ("n", "u", "T", "q")
    f = np.empty((nfr + 1, Nx, Nv), np.float32); mom = {k: np.empty((nfr + 1, Nx)) for k in keys}
    def store(i):
        f[i] = s.f; m = s.moments()
        for k in keys: mom[k][i] = m[k]
    t0 = time.time(); store(0)
    for i in range(1, nfr*every + 1):
        s.step(dt)
        if i % every == 0: store(i//every)
    times = DT_FRAME*np.arange(nfr + 1)
    print(f"VLB {field}: {time.time()-t0:.0f}s, {nfr+1} frames, min f={s.f.min():.2e}")
    ref = cases.load(tag)["truth"]
    for tt in H.TIMES:
        i = int(round(tt/DT_FRAME))
        print(f"  t={tt:3d}: max|T - T(case file)| = {abs(mom['T'][i] - ref[tt]['T']).max():.1e}")
    g = Grid(P["L"], Nx, P["nu0"], "coulomb", P["field"]); fluid = {}
    for name in names:
        cls = H.load_entry(spec[name])
        snaps, status, wall = H.run_fluid(g, cls(), T0(g.x), list(times[1:]), heat)
        r = {k: np.full((nfr + 1, Nx), np.nan) for k in keys}
        r["n"][0], r["u"][0], r["T"][0] = 1.0, 0.0, T0(g.x)
        with np.errstate(all="ignore"):
            r["q"][0] = a_priori(cls(), g, dict(n=r["n"][0], u=r["u"][0], T=r["T"][0], t=0.0))
        for i, tt in enumerate(times[1:], 1):
            if tt in snaps:
                for k in keys: r[k][i] = snaps[tt][k]
        post = {tt: H.post_score(snaps[tt]["T"], ref[tt]["T"]) for tt in H.TIMES if tt in snaps}
        fluid[name] = dict(status=status, wall=wall, post=post, **r)
        print(f"  {name:14s} {status}  {wall:.0f}s  a posteriori T: "
              + " ".join(f"{v:.4f}" for v in post.values()), flush=True)
    pickle.dump(dict(params=dict(P, Nx=Nx, Nv=Nv, dt=dt), x=s.x, v=s.v, t=times, f=f, truth=mom,
                     fluid=fluid, argv=sys.argv, time=time.strftime("%Y-%m-%d %H:%M")),
                open(out_path(field), "wb"))
    print("wrote", out_path(field))


def implied_f(v, n, u, T, q):
    """Maxwellian plus the third Hermite term: the f with moments n, u, T, q."""
    w = (v - u)/np.sqrt(T)
    return n/np.sqrt(2*np.pi*T)*np.exp(-0.5*w**2)*(1 + q/(3*n*T**1.5)*(w**3 - 3*w))


def build(field, xs):
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.animation import FuncAnimation, PillowWriter, FFMpegWriter
    try:
        d = pickle.load(open(out_path(field), "rb"))
    except FileNotFoundError:
        raise SystemExit(f"missing {out_path(field)}: run `python make_f_movie.py run {field}` first")
    x, v, t, f, tr, fl = d["x"], d["v"], d["t"], d["f"], d["truth"], d["fluid"]
    dv = v[1] - v[0]; edges = np.append(v - dv/2, v[-1] + dv/2)
    ix = [int(np.argmin(abs(x - a))) for a in xs]; names = list(fl)
    # check: the reconstruction returns the moments it was given
    i0 = len(t)//2; j0 = ix[-1]
    fc = implied_f(v, tr["n"][i0, j0], tr["u"][i0, j0], tr["T"][i0, j0], tr["q"][i0, j0])
    print(f"reconstruction check at t={t[i0]:.0f}, x={x[j0]:.0f}: "
          f"q given {tr['q'][i0, j0]:.6f}, q of implied f {0.5*np.sum((v - tr['u'][i0, j0])**3*fc)*dv:.6f}")

    fig = plt.figure(figsize=(12, 8.4))
    gs = fig.add_gridspec(3, 6, height_ratios=[1, 1.05, 1.05], hspace=0.42, wspace=0.9,
                          left=0.07, right=0.985, top=0.93, bottom=0.07)
    aT, aq = fig.add_subplot(gs[0, :3]), fig.add_subplot(gs[0, 3:])
    alin = [fig.add_subplot(gs[1, 2*j:2*j+2]) for j in range(3)]
    alog = [fig.add_subplot(gs[2, 2*j:2*j+2]) for j in range(3)]
    lT = {"truth": aT.plot(x, tr["T"][0], "k", lw=2, label="kinetic")[0]}
    lq = {"truth": aq.plot(x, tr["q"][0], "k", lw=2)[0]}
    for c, nm in zip(COL, names):
        lT[nm] = aT.plot(x, fl[nm]["T"][0], color=c, lw=1.3, label=LABEL.get(nm, nm))[0]
        lq[nm] = aq.plot(x, fl[nm]["q"][0], color=c, lw=1.3)[0]
    for a, key, lab in ((aT, "T", "$T$"), (aq, "q", "$q$")):
        lo = min(np.nanmin(tr[key]), *[np.nanmin(fl[n][key]) for n in names])
        hi = max(np.nanmax(tr[key]), *[np.nanmax(fl[n][key]) for n in names])
        a.set_ylim(lo - 0.05*(hi - lo), hi + 0.05*(hi - lo)); a.set_xlim(0, x[-1] + x[1])
        a.set_xlabel("$x$"); a.set_ylabel(lab)
        for xx in xs: a.axvline(xx, color="0.6", ls=":", lw=1)
    aT.legend(fontsize=8, loc="upper right", frameon=False)
    hist, mx, lc = [], [], []
    for j, i in enumerate(ix):
        top = float(f[:, i].max())
        for a, log in ((alin[j], False), (alog[j], True)):
            hist.append((a.stairs(f[0, i], edges, fill=True, color="0.78",
                                  label="kinetic $f$" if j == 2 else None), i))
            mx.append((a.plot(v, v*0, "k--", lw=1, label="Maxwellian, kinetic $n,u,T$" if j == 2 else None)[0], i))
            for c, nm in zip(COL, names):
                lc.append((a.plot(v, v*0, color=c, lw=1.3)[0], i, nm))
            a.set_xlim(v[0], v[-1])
            if log:
                a.set_yscale("log"); a.set_ylim(top*1e-7, top*3); a.set_xlabel("$v$")
            else:
                a.set_ylim(-0.12*top, 1.3*top); a.axhline(0, color="0.5", lw=0.5)
                a.set_title(f"$x={x[i]:.0f}$", fontsize=10)
            if j == 0: a.set_ylabel("$f(v)$" + (", log scale" if log else ""))
    alin[2].legend(fontsize=7, loc="upper left", frameon=False)
    ttl = fig.suptitle("", fontsize=11)
    failed = {nm: fl[nm]["status"] for nm in names if fl[nm]["status"] != "ok"}

    def draw(k):
        lT["truth"].set_ydata(tr["T"][k]); lq["truth"].set_ydata(tr["q"][k])
        for nm in names:
            lT[nm].set_ydata(fl[nm]["T"][k]); lq[nm].set_ydata(fl[nm]["q"][k])
        for h, i in hist: h.set_data(f[k, i], edges)
        for l, i in mx:
            l.set_ydata(implied_f(v, tr["n"][k, i], tr["u"][k, i], tr["T"][k, i], 0.0))
        with np.errstate(all="ignore"):
            for l, i, nm in lc:
                r = fl[nm]
                l.set_ydata(implied_f(v, r["n"][k, i], r["u"][k, i], r["T"][k, i], r["q"][k, i]))
        ttl.set_text(f"{'Poisson' if field == 'poisson' else 'Field-free'} hot spot, $t={t[k]:.0f}$.  Grey: kinetic $f$.  Colours: "
                     "$f$ implied by each closure's $n,u,T,q$"
                     + "".join(f"   [{n}: {s}]" for n, s in failed.items()))

    an = FuncAnimation(fig, draw, frames=len(t), interval=100)
    out = f"../figs/f_movie_{field}"
    an.save(out + ".gif", writer=PillowWriter(fps=10), dpi=90); print("wrote", out + ".gif")
    if shutil.which("ffmpeg"):
        an.save(out + ".mp4", writer=FFMpegWriter(fps=10, bitrate=4000), dpi=120); print("wrote", out + ".mp4")
    else:
        print("ffmpeg not found: no .mp4 written")
    for k in (25, 100):
        kk = int(np.argmin(abs(t - k))); draw(kk); fig.savefig(f"{out}_t{k}.png", dpi=90)
    # stills for the slides: one page per frame, every FRAME_STEP in time (the frames of the movie embedded in the PDF)
    shutil.rmtree(out + "_frames", ignore_errors=True); os.makedirs(out + "_frames")
    ks = [k for k in range(len(t)) if abs(t[k]/FRAME_STEP - round(t[k]/FRAME_STEP)) < 1e-9]
    for j, k in enumerate(ks):
        draw(k); fig.savefig(f"{out}_frames/f-{j}.pdf")
    print(f"wrote {len(ks)} stills to {out}_frames/ (t = {t[ks[0]]:.0f} to {t[ks[-1]]:.0f} in steps of {FRAME_STEP:g})")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "run":
        field = a[1] if len(a) > 1 and a[1] in ("poisson", "none") else "poisson"
        names = [s for s in a[1:] if s not in ("poisson", "none")] or DEFAULT
        run(field, names)
    else:
        field = a[0] if a and a[0] in ("poisson", "none") else "poisson"
        xs = [float(s) for s in a if s not in ("poisson", "none")] or XS
        build(field, xs)
