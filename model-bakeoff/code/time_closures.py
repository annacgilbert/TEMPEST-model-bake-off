"""time_closures.py -- wall time of every closure's fluid run, one run at a time.

The wall times saved with the scores (make_closure_slides.py, cases.py) come from runs made
several at a time, and vary with the machine's load.  This driver repeats the a posteriori
runs serially, in one process, and counts the steps, so that the cost of a step and the
number of steps can be told apart.  It also times the kinetic code on the same cases.

    python time_closures.py run [tags or groups ...] [--closures Name ...] [--fresh]
    python time_closures.py                      # table and figure from the saved timings

Defaults: the public and hidden cases of cases.py and every closure lift_f.specs() knows
(entries/consolidated_2026-11-28/list.txt, the sprint baselines, entries/colleagues.txt).
`run` keeps what is already in the file unless --fresh is given, so it can be resumed.

For each closure and case:
    setup    seconds to construct the closure and the solver and set the initial state
    wall     seconds for the run to t = 100 (or to failure), the smallest of up to REPEATS
             runs; a run is repeated only while the total so far is under BUDGET seconds
    steps    number of time steps taken (the step is the solver's dt_max, which includes the
             closure's own dt_limit)
    status   "ok" or the failure, with its time
    post_100 the T error at t = 100 of this run, to check it against the saved score
    load     1-minute load average when the run started
The kinetic entry is vlb.py at the truth resolution (cases.NX x cases.NV, dt = cases.DT),
stepping only: no moments are taken and nothing is saved.

The run loop is harness.run_fluid with a step counter added; harness.py is unchanged.

Writes ../data/time_closures.pkl; the report writes ../figs/closure_timing.tex,
closure_timing_numbers.tex, closure_timing.pdf and closure_cost_error.pdf (the two figures follow
docs/closure_slides/closure_sprint_figures.pdf).  The report takes the T error from the
same saved scores as make_closure_slides.py.
"""
import sys, os, pickle, time, platform
import numpy as np

OUT = "../data/time_closures.pkl"
F = "../figs/"
REPEATS, BUDGET = 3, 20.0


def fluid_run(cls, tag):
    """harness.run_fluid, with the steps counted and the setup timed separately."""
    import harness as H, cases
    from moments3 import Grid, Moments3
    P = cases.params(tag); T0, heat = H.problem(P)
    g = Grid(P["L"], cases.NX, P["nu0"], "coulomb", P["field"])
    t0 = time.perf_counter()
    c = cls(); m = Moments3(g, c, heating=heat)
    status, steps = "ok", 0
    with np.errstate(all="ignore"):
        try:
            m.set_state(1.0, 0.0, T0(g.x))
            setup = time.perf_counter() - t0; t0 = time.perf_counter()
            for to in H.TIMES:
                while m.t < to - 1e-12:
                    dt = min(m.dt_max(), to - m.t)
                    if not (np.isfinite(dt) and dt > 0):
                        raise FloatingPointError("time step not finite")
                    m.step(dt); steps += 1
                    if not np.all(np.isfinite(m.U)) or np.any(m.prim(m.U)[2] <= 0):
                        raise FloatingPointError("state not finite or p <= 0")
        except Exception as e:
            status = f"failed at t={m.t:.1f} ({type(e).__name__}: {e})"
            if steps == 0: setup = time.perf_counter() - t0; t0 = time.perf_counter()
    wall = time.perf_counter() - t0
    post = H.post_score(m.snapshot()["T"], cases.load(tag)["truth"][100]["T"]) if status == "ok" else None
    return dict(setup=setup, wall=wall, steps=steps, status=status, t_end=float(m.t), post_100=post)


def kinetic_run(tag):
    import harness as H, cases
    from vlb import VLB
    P = cases.params(tag); T0, heat = H.problem(P)
    t0 = time.perf_counter()
    s = VLB(P["L"], cases.NX, cases.NV, P["vmax"], nu0=P["nu0"], nu_model="coulomb", field=P["field"], heating=heat)
    s.set_maxwellian(1.0, 0.0, T0(s.x))
    setup = time.perf_counter() - t0; t0 = time.perf_counter()
    n = int(round(H.TIMES[-1]/cases.DT))
    for _ in range(n): s.step(cases.DT)
    ok = bool(np.all(np.isfinite(s.f)))
    return dict(setup=setup, wall=time.perf_counter() - t0, steps=n, status="ok" if ok else "not finite", t_end=float(s.t))


def timed(fn):
    """Smallest wall time of up to REPEATS runs, repeating only while under BUDGET seconds."""
    best, walls, load = None, [], os.getloadavg()[0]
    while len(walls) < REPEATS and sum(walls) < BUDGET:
        r = fn(); walls.append(r["wall"])
        if best is None or r["wall"] < best["wall"]: best = r
        if r["status"] != "ok" and len(walls) >= 2: break
    return dict(best, walls=walls, load=load)


def args():
    import cases
    from lift_f import specs
    a = sys.argv[2:] if len(sys.argv) > 1 and sys.argv[1] == "run" else sys.argv[1:]
    fresh = "--fresh" in a; a = [x for x in a if x != "--fresh"]
    names = None
    if "--closures" in a:
        i = a.index("--closures"); names = a[i + 1:]; a = a[:i]
    tags = []
    for x in a or ["public", "hidden"]: tags += cases.GROUPS.get(x, [x])
    sp = specs()
    return tags, names or list(sp), sp, fresh


def run():
    import harness as H
    tags, names, sp, fresh = args()
    res = dict(runs={}, kinetic={})
    if os.path.exists(OUT) and not fresh: res = pickle.load(open(OUT, "rb"))
    res.update(argv=sys.argv, time=time.strftime("%Y-%m-%d %H:%M"), machine=platform.platform(),
               processor=platform.processor(), ncpu=os.cpu_count(), numpy=np.__version__,
               threads={k: os.environ.get(k) for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")},
               repeats=REPEATS, budget=BUDGET)
    save = lambda: pickle.dump(res, open(OUT, "wb"))
    for tag in tags:
        if tag not in res["kinetic"]:
            res["kinetic"][tag] = r = timed(lambda: kinetic_run(tag)); save()
            print(f"{'kinetic':16s} {tag:15s} {r['wall']:8.2f}s  {r['steps']:6d} steps  load {r['load']:.1f}", flush=True)
    for name in names:
        cls = H.load_entry(sp[name])
        for tag in tags:
            if (name, tag) in res["runs"]: continue
            res["runs"][name, tag] = r = timed(lambda: fluid_run(cls, tag)); save()
            print(f"{name:16s} {tag:15s} {r['wall']:8.2f}s  {r['steps']:6d} steps  setup {r['setup']:.2f}s  "
                  f"load {r['load']:.1f}  {r['status']}", flush=True)


def scores():
    """Held-out and public T error at t = 100, from the saved scores make_closure_slides.py uses."""
    import json, make_closure_slides as M
    rec = {n: json.load(open(f"{M.CONS}{n}.json"))["res"] for n, _, _ in M.ROWS}
    rec.update(pickle.load(open(M.EXTRA_OUT, "rb"))["scores"])
    def t100(n, tags):
        v = [rec[n][t]["post"].get(100, rec[n][t]["post"].get("100")) if rec[n][t]["status"] == "ok" else None for t in tags]
        return None if any(x is None for x in v) else float(np.mean(v))
    one = lambda n, t: t100(n, [t])
    return t100, one


def report():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import cases
    from lift_f import labels
    tags, names, _, _ = args()
    res = pickle.load(open(OUT, "rb")); R, K = res["runs"], res["kinetic"]
    lab, order = labels(); t100, saved = scores()
    names = [n for n in order if n in names and all((n, t) in R for t in tags)]
    kin = float(np.median([K[t]["wall"] for t in tags]))
    row = {}
    for n in names:
        rs = [R[n, t] for t in tags]; ok = all(r["status"] == "ok" for r in rs)
        w = [r["wall"] for r in rs]
        row[n] = dict(ok=ok, wall=float(np.median(w)), lo=min(w), hi=max(w), steps=float(np.median([r["steps"] for r in rs])),
                      ms=float(np.median([1e3*r["wall"]/max(r["steps"], 1) for r in rs])),
                      setup=float(np.median([r["setup"] for r in rs])),
                      speed=float(np.median([K[t]["wall"]/R[n, t]["wall"] for t in tags])),
                      fail=min((r["t_end"] for r in rs if r["status"] != "ok"), default=None),
                      err=t100(n, cases.GROUPS["hidden"]))
    print(f"kinetic: median {kin:.1f}s over {len(tags)} cases, {K[tags[0]]['steps']} steps; range "
          f"{min(K[t]['wall'] for t in tags):.1f}-{max(K[t]['wall'] for t in tags):.1f}s")
    print(f"{'closure':18s} {'steps':>7s} {'ms/step':>8s} {'wall s':>8s} {'range':>15s} {'setup':>6s} {'kin/clos':>8s} {'T err':>7s}")
    srt = sorted(names, key=lambda n: row[n]["wall"])
    for n in srt:
        r = row[n]
        print(f"{n:18s} {r['steps']:7.0f} {r['ms']:8.2f} {r['wall']:8.2f} {r['lo']:7.2f}-{r['hi']:<7.2f} {r['setup']:6.2f} "
              f"{r['speed']:8.1f} " + (f"{r['err']:7.3f}" if r["err"] is not None else f"fails t={r['fail']:.1f}"))
    sec = lambda v: f"{v:.1f}" if v < 100 else f"{v:.0f}"
    L = [r"\begin{tabular}{|l|r|r|r|r|r|c|}", r"\hline",
         r"\textbf{Closure} & \textbf{Steps} & \textbf{ms per step} & \textbf{Run, s} & \textbf{Range, s}"
         r" & \textbf{Kinetic / closure} & \textbf{$T$ error}\\", r"\hline"]
    for n in srt:
        r = row[n]
        if r["ok"]:
            L.append(f"{lab[n]} & {r['steps']:.0f} & {r['ms']:.2f} & {sec(r['wall'])} & {sec(r['lo'])}--{sec(r['hi'])}"
                     f" & {r['speed']:.1f} & {r['err']:.3f}" + r"\\")
        else:
            L.append(f"{lab[n]} & \\multicolumn{{5}}{{l|}}{{fails, first at $t={r['fail']:.1f}$; {r['ms']:.2f} ms per step until then}} & fails" + r"\\")
        L.append(r"\hline")
    chk = [(abs(R[n, t]["post_100"] - saved(n, t)), n, t) for n in names for t in tags
           if R[n, t]["status"] == "ok" and saved(n, t) is not None]
    same = all((R[n, t]["status"] == "ok") == (saved(n, t) is not None) for n in names for t in tags)
    d, n_, t_ = max(chk)
    print(f"T error at t=100 against the saved scores: largest difference {d:.2e} ({n_}, {t_}) over {len(chk)} runs; "
          f"same runs fail: {same}")
    L += [f"Kinetic code & {K[tags[0]]['steps']} & {1e3*kin/K[tags[0]]['steps']:.1f} & {sec(kin)} & "
          f"{sec(min(K[t]['wall'] for t in tags))}--{sec(max(K[t]['wall'] for t in tags))} & "
          f"1 & \\\\", r"\hline", r"\end{tabular}"]
    open(F + "closure_timing.tex", "w").write("\n".join(L) + "\n")
    okn = [n for n in srt if row[n]["ok"]]
    M = dict(timeKinetic=sec(kin), timeFastest=sec(row[okn[0]]["wall"]), timeSlowest=sec(row[okn[-1]]["wall"]),
             timeLoad=f"{np.median([r['load'] for r in list(R.values()) + list(K.values())]):.1f}",
             timeSetup=f"{max(r['setup'] for r in R.values()):.1f}",
             timeKinLo=sec(min(K[t]['wall'] for t in tags)), timeKinHi=sec(max(K[t]['wall'] for t in tags)),
             timeNslower=str(sum(row[n]["speed"] < 1 for n in okn)), timeN=str(len(okn)), timeDate=res["time"].split()[0],
             timeMaxDiff=(lambda m, e: f"${m}\\times10^{{{int(e)}}}$")(*f"{d:.0e}".split("e")) if d > 0 else "0", timeNchk=str(len(chk)))
    open(F + "closure_timing_numbers.tex", "w").write("".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items()))
    for k, v in M.items(): print(f"  {k} = {v}")

    # ---- figures, after closure_sprint_figures.pdf: one row per closure, one mark per case ----
    import make_closure_slides as MS
    kind = {n: ("baseline" if k == "baseline" else "derived" if k.startswith("derived") else "fitted") for n, _, k in MS.ROWS}
    kind.update({n: "baseline" for n, _, _ in MS.EXTRA}); kind.update({n: "colleague" for n, _, _ in MS.colleagues()})
    COL = dict(derived="#2a78d6", fitted="#eb6834", baseline="#7a7a78", colleague="#2e9e6b", kinetic="#1a1a19")
    KL = dict(derived="derived, nothing fitted", fitted="tuned or learned on training cases", baseline="baseline", colleague="colleague entry")
    plain = lambda n: lab[n].replace(r"$\lambda$", "λ").replace("$J=4$", "J = 4").replace("$J=6$", "J = 6").replace("$T$", "T").replace("$f=0.1$", "f = 0.1")
    pub = set(cases.GROUPS["public"])
    plt.rcParams.update({"font.size": 6.5, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False})

    fig, ax = plt.subplots(figsize=(5.9, 2.75))
    rows_ = srt + ["kinetic"]
    for i, n in enumerate(rows_):
        y = len(rows_) - 1 - i
        ws = {t: (K[t] if n == "kinetic" else R[n, t]) for t in tags}; c = COL["kinetic" if n == "kinetic" else kind[n]]
        w = [ws[t]["wall"] for t in tags]
        if any(ws[t]["status"] != "ok" for t in tags):       # a failed run's time is not a run time
            nf = sum(ws[t]["status"] != "ok" for t in tags)
            ax.plot(1.25, y, marker="x", ms=4, mew=1.0, color=c, ls="none")
            ax.text(1.25*1.18, y, f"fails on {nf} of {len(tags)} cases, first at t = {row[n]['fail']:.1f}", va="center", fontsize=5.5, color="#555555")
            continue
        ax.plot([min(w), max(w)], [y, y], color=c, lw=1.2, solid_capstyle="round", zorder=2)
        for t in tags:
            ax.plot(ws[t]["wall"], y, marker="o", ms=2.4 if t in pub else 3.8, mew=1.0, color=c,
                    mfc=c if t in pub else "white", ls="none", zorder=3)
        ax.text(max(w)*1.18, y, f"median {sec(float(np.median(w)))} s", va="center", fontsize=5.5, color="#555555")
    ax.set_yticks(range(len(rows_))); ax.set_yticklabels([("Kinetic code" if n == "kinetic" else plain(n)) for n in rows_][::-1])
    ax.set_xscale("log"); ax.set_xlim(1, ax.get_xlim()[1]*4); ax.set_ylim(-0.7, len(rows_) - 0.3)
    ax.grid(axis="x", which="both", alpha=0.3, lw=0.4); ax.tick_params(axis="y", length=0)
    ax.set_xlabel("wall time of one run to t = 100, seconds (log scale)")
    from matplotlib.lines import Line2D
    used = [k for k in ("derived", "fitted", "baseline", "colleague") if k in {kind[n] for n in srt}]
    h = [Line2D([], [], color=COL[k], lw=1.6, label=KL[k]) for k in used] + [Line2D([], [], color=COL["kinetic"], lw=1.6, label="kinetic code"),
         Line2D([], [], color="#555555", marker="o", ms=3.2, ls="none", label="public case"),
         Line2D([], [], color="#555555", marker="o", ms=5, mfc="white", ls="none", label="held-out case"),
         Line2D([], [], color="#555555", marker="x", ms=5, ls="none", label="run fails")]
    ax.legend(handles=h, ncol=4, fontsize=5.5, frameon=False, loc="lower center", bbox_to_anchor=(0.4, 1.0), columnspacing=1.2, handletextpad=0.5)
    fig.tight_layout(); fig.savefig(F + "closure_timing.pdf"); plt.close(fig)

    plt.rcParams.update({"axes.spines.left": True})
    fig, ax = plt.subplots(figsize=(5.9, 2.9))
    # label offsets in points, set by hand where points crowd; Dyn4 coincides with Chain5 and shares its label
    OFF = dict(ChainBurnett=(4, -7), Lin6=(4, 3), Chain5=(4, 3), Dyn4=None, Fourier=(-4, 3), FixedKernel=(4, -7), QuasiSteady=(4, 3),
               LearnedAB2=(4, -7), MLPAB2_ens=(4, 3), PinnClosure=(4, 3), HybridChainFit=(4, -7), TunedChain=(4, -7), LocalKernel=(-4, 4),
               FluxLimited=(4, -7))
    TXT = dict(Chain5="5-moment chain; dynamic chain, J = 4", Lin6="Dynamic chain, J = 6")
    for n in okn:
        r = row[n]; c = COL[kind[n]]; e = [R[n, t]["post_100"] for t in tags]
        ax.plot([r["wall"], r["wall"]], [r["err"], max(e)], color=c, lw=0.8, alpha=0.6)
        ax.plot(r["wall"], r["err"], "o", ms=4, color=c)
        if n in OFF and OFF[n] is None: continue
        dx, dy = OFF.get(n, (5, -2))
        ax.annotate(TXT.get(n, plain(n)), (r["wall"], r["err"]), xytext=(dx, dy), textcoords="offset points", fontsize=5.5,
                    color="#333333", ha="right" if dx < 0 else "left")
    ax.axvline(kin, color=COL["kinetic"], ls="--", lw=1); ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlim(left=ax.get_xlim()[0]*0.85)
    ax.text(kin*0.93, ax.get_ylim()[1]*0.95, "kinetic code", rotation=90, ha="right", va="top", fontsize=6.5)
    ax.grid(alpha=0.3, which="both", lw=0.4)
    ax.set_xlabel("median wall time of one run, seconds (log scale)")
    ax.set_ylabel("T error at t = 100")
    ax.legend(handles=h[:len(used)], fontsize=6, frameon=False, loc="upper left")
    fig.tight_layout(); fig.savefig(F + "closure_cost_error.pdf"); plt.close(fig)


if __name__ == "__main__":
    run() if len(sys.argv) > 1 and sys.argv[1] == "run" else report()
