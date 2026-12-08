"""make_closure_slides.py -- figures and tables for docs/closure_slides/closures.tex.

Run from model-bakeoff/code/ :

    python make_closure_slides.py run [nproc]   # reruns the closures; writes ../data/closure_slides.pkl
    python make_closure_slides.py extra [nproc] # scores the sprint baselines that have no consolidated
                                                # JSON, and any colleagues' entries, on the public and
                                                # held-out cases; writes ../data/closure_slides_extra.pkl
    python make_closure_slides.py               # figures and tables from saved output -> ../figs/

`run` does, for every closure in entries/consolidated_2026-11-28/list.txt:
  - the two public hot-spot problems (a posteriori T and q at t = 10, 25, 50, 100);
  - the linear tier (harness.linear_tier), i.e. recovery of exact linear theory from
    k lambda = 0.03 (Fourier limit) to k lambda = 3.
It needs `python cases.py gen public` (and the oracle.py runs for the solver floor).
No random numbers are used; the learned closures are evaluated with their saved weights.

The build step reads
  - entries/consolidated_2026-11-28/*.json   (scores on the held-out and public cases),
  - ../data/closure_slides.pkl               (profiles, linear tier, rerun scores),
  - ../data/oracle_<field>_256_256_0.05.pkl  (solver floor),
  - ../data/hotspot_poisson_256_256_0.05.pkl (f at t = 100, from `python hotspot.py poisson`),
  - entries/p4_inloop_params.json            (tuned knobs),
  - ../data/closure_slides_extra.pkl         (flux-limited, fixed-lambda kernel, Grad and colleagues'
                                              entries on the public and held-out cases; from `extra`),
and writes closure_kernel.pdf, closure_profiles.pdf (Poisson), closure_profiles_none.pdf
(field-free), closure_f.pdf, closure_scores.tex, closure_field_post.tex, closure_field_prior.tex,
closure_linear.tex, closure_cases.tex and closure_numbers.tex to ../figs/.

A posteriori T is reported at t = 100, the sprint's score (evaluate.py), with the mean over
t = 10, 25, 50, 100 next to it.  The slide footers and the ratios quoted in the text use
t = 100.  A priori q is the mean over the four times, as in evaluate.py.

Colleagues' entries: add one line per entry to entries/colleagues.txt,
    path/to/file.py:ClassName | Label on the slides
then run `extra` and the build.  Each gets a row in the two by-field tables.  `extra` scores
with cases.score_case, the same function that produced the consolidated JSON files.
"""
import sys, os, json, pickle, time
import numpy as np

CONS = "entries/consolidated_2026-11-28/"
OUT = "../data/closure_slides.pkl"
F = "../figs/"
PUBLIC = ["public_poisson", "public_none"]
HIDDEN = ["hidden_a", "hidden_b", "hidden_c"]

# (JSON name, label on the slides, kind)
ROWS = [("Fourier", "Fourier", "baseline"),
        ("LocalKernel", r"Linear kernel, local $\lambda$", "baseline"),
        ("ChainClosure", "Chain closure", "derived"),
        ("ChainBurnett", "+ second-order source", "derived"),
        ("DepthSrc", "+ depth kernel", "derived"),
        ("Chain5", "5-moment chain", "derived"),
        ("Dyn4", "Dynamic chain, $J=4$", "derived"),
        ("Lin6", "Dynamic chain, $J=6$, linear tail", "derived"),
        ("Chain5T", "5-moment chain, $T$-gradient source", "derived*"),
        ("TunedChain", "Chain + 3 knobs, tuned in the loop", "tuned"),
        ("HybridChainFit", "Hybrid chain (2 coefficients)", "tuned"),
        ("PinnClosure", "Local neural closure", "learned"),
        ("LearnedAB2", "Stateless learned kernel", "learned"),
        ("MLPAB2_ens", "Stateless kernel + MLP", "learned")]
EXTRA_OUT = "../data/closure_slides_extra.pkl"
COLLEAGUES = "entries/colleagues.txt"
# sprint baselines with no consolidated JSON: (key, label, spec)
EXTRA = [("FluxLimited", "Flux-limited Fourier ($f=0.1$)", "closures.py:FluxLimited"),
         ("FixedKernel", r"Linear kernel, fixed $\lambda$", "closures.py:LinearKernel"),
         ("Grad4", "Grad 4-moment", "closures.py:Grad4")]
# the two field settings: (column head, public case, held-out cases)
FIELDS = [("Poisson", ["public_poisson"], ["hidden_a", "hidden_c"]),
          ("field-free", ["public_none"], ["hidden_b"])]
SPEC = {os.path.basename(s).split(":")[1]: s for s in open(CONS + "list.txt").read().split()}


def _task(a):
    kind, name, arg = a
    import harness as H, cases
    from moments3 import Grid
    cls = H.load_entry(SPEC[name])
    if kind == "linear":
        with np.errstate(all="ignore"):
            return a, H.linear_tier(cls)
    d = cases.load(arg); P = d["params"]; T0, heat = H.problem(P)
    g = Grid(P["L"], P["Nx"], P["nu0"], "coulomb", P["field"])
    snaps, status, wall = H.run_fluid(g, cls(), T0(g.x), H.TIMES, heat)
    out = dict(status=status, wall=wall, T={t: s["T"] for t, s in snaps.items()},
               q={t: s["q"] for t, s in snaps.items()},
               post={t: H.post_score(s["T"], d["truth"][t]["T"]) for t, s in snaps.items()})
    return a, out


def run(nproc):
    from multiprocessing import Pool
    tasks = [("hot", n, c) for n in SPEC for c in PUBLIC] + [("linear", n, None) for n in SPEC]
    res = dict(hot={}, linear={}, argv=sys.argv, time=time.strftime("%Y-%m-%d %H:%M"))
    t0 = time.time()
    with Pool(nproc) as pool:
        for (kind, name, arg), out in pool.imap_unordered(_task, tasks, chunksize=1):
            if kind == "hot":
                res["hot"][name, arg] = out
                print(f"{time.time()-t0:5.0f}s  {name:16s} {arg:15s} {out['status']}  "
                      + " ".join(f"{v:.4f}" for v in out["post"].values()), flush=True)
            else:
                res["linear"][name] = out
                print(f"{time.time()-t0:5.0f}s  {name:16s} linear          "
                      + " ".join(v if isinstance(v, str) else f"{v:.4f}" for v in out.values()), flush=True)
            pickle.dump(res, open(OUT, "wb"))


def colleagues():
    """[(key, label, spec)] from entries/colleagues.txt; empty when the file is absent."""
    if not os.path.exists(COLLEAGUES): return []
    out = []
    for ln in open(COLLEAGUES):
        ln = ln.split("#")[0].strip()
        if not ln: continue
        spec, _, lab = [a.strip() for a in ln.partition("|")]
        key = spec.split(":")[-1] if ":" in spec else os.path.basename(spec)[:-3]
        out.append((key, lab or key, spec))
    return out


def _extra_task(a):
    key, spec, tag = a
    import harness as H, cases
    cls = H.load_entry(spec)
    with np.errstate(all="ignore"):
        if tag == "linear":
            return a, H.linear_tier(cls)
        r = cases.score_case(cls, tag)
        if tag in PUBLIC:                   # keep the profiles too, for the figures
            from moments3 import Grid
            d = cases.load(tag); P = d["params"]; T0, heat = H.problem(P)
            g = Grid(P["L"], P["Nx"], P["nu0"], "coulomb", P["field"])
            snaps, _, _ = H.run_fluid(g, cls(), T0(g.x), H.TIMES, heat)
            r["T"] = {t: sn["T"] for t, sn in snaps.items()}; r["q"] = {t: sn["q"] for t, sn in snaps.items()}
        return a, r


def extra(nproc):
    from multiprocessing import Pool
    import cases
    ents = EXTRA + colleagues()
    for tag in PUBLIC + HIDDEN:             # check the case files are for the field we say they are
        fld = cases.load(tag)["params"]["field"]
        assert any(tag in pub + hid and fld == ("poisson" if h == "Poisson" else "none") for h, pub, hid in FIELDS), (tag, fld)
    res = dict(linear={}, scores={k: {} for k, _, _ in ents}, label={k: l for k, l, _ in ents}, spec={k: s for k, _, s in ents},
               colleagues=[k for k, _, _ in colleagues()], argv=sys.argv, time=time.strftime("%Y-%m-%d %H:%M"))
    t0 = time.time()
    with Pool(nproc) as pool:
        for (key, spec, tag), r in pool.imap_unordered(_extra_task, [(k, s, t) for k, _, s in ents for t in PUBLIC + HIDDEN]
                                                         + [(k, s, "linear") for k, _, s in colleagues()], chunksize=1):
            if tag == "linear":
                res["linear"][key] = r
                print(f"{time.time()-t0:5.0f}s  {key:16s} linear          "
                      + " ".join(v if isinstance(v, str) else f"{v:.4f}" for v in r.values()), flush=True)
                continue
            res["scores"][key][tag] = r
            print(f"{time.time()-t0:5.0f}s  {key:16s} {tag:15s} {r['status']}  a priori {num(r['apriori_mean'])}  "
                  f"a posteriori {num(r['post_mean'])}", flush=True)
    pickle.dump(res, open(EXTRA_OUT, "wb"))


# ---------------------------------------------------------------------------------------
def num(v, p=3):
    return "--" if v is None else f"{v:.{p}f}"


def build():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import cases
    from my_closures import chain_G
    from linear_theory import kappa_static
    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#888", "axes.labelcolor": "#222", "xtick.color": "#444", "ytick.color": "#444",
        "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "legend.frameon": False,
        "lines.linewidth": 2.0, "font.family": "serif", "mathtext.fontset": "cm"})
    os.makedirs(F, exist_ok=True)
    cons = {n: json.load(open(f"{CONS}{n}.json"))["res"] for n, _, _ in ROWS}
    res = pickle.load(open(OUT, "rb"))
    try:
        ex = pickle.load(open(EXTRA_OUT, "rb"))
    except FileNotFoundError:
        raise SystemExit(f"missing {EXTRA_OUT}: run `python make_closure_slides.py extra` first")
    missing = [k for k, _, _ in colleagues() if k not in ex["scores"]]
    if missing: raise SystemExit(f"{COLLEAGUES} lists {missing}, not in {EXTRA_OUT}: rerun `extra`")
    # the sprint's a posteriori score is T at t = 100 (evaluate.py); post_mean is the mean of four times
    for rec in list(cons.values()) + list(ex["scores"].values()):
        for r in rec.values():
            r["post_100"] = r["post"].get(100, r["post"].get("100")) if r["status"] == "ok" else None

    # ---- 1. the chain response G and the conductivity it implies ----
    kl = np.logspace(-2, 2, 300); G = chain_G(kl)
    fig, axs = plt.subplots(1, 2, figsize=(6.8, 2.7))
    axs[0].loglog(kl, G, color="#1a1a19", label=r"$G(\kappa)=2i\kappa R_4(\kappa)$")
    axs[0].loglog(kl[kl < 1.5], kl[kl < 1.5]**2, color="#2a78d6", ls="--", lw=1.3, label=r"$\kappa^2$: diffusion of $q$")
    c = G[-1]/kl[-1]
    axs[0].loglog(kl[kl > 1], c*kl[kl > 1], color="#eb6834", ls=":", lw=1.6, label=fr"${c:.2f}\,\kappa$: phase mixing")
    axs[0].set_xlabel(r"$\kappa=k\lambda_{\rm mfp}$"); axs[0].set_ylabel(r"$G$"); axs[0].set_ylim(1e-4, 3e2)
    axs[0].legend(fontsize=8, loc="upper left")
    axs[1].semilogx(kl, 3/(3 + G), color="#1a1a19", label=r"$3/(3+G)$")
    axs[1].semilogx(kl[::12], kappa_static(kl[::12]), "o", ms=3.5, mfc="none", mec="#eb6834", mew=1.0,
                    label=r"exact static $\kappa(k)/\kappa_F$")
    axs[1].semilogx(kl, np.ones_like(kl), color="#2a78d6", ls="--", lw=1.3, label="Fourier")
    axs[1].set_xlabel(r"$\kappa=k\lambda_{\rm mfp}$"); axs[1].set_ylabel(r"$\kappa(k)/\kappa_F$"); axs[1].set_ylim(0, 1.15)
    axs[1].legend(fontsize=8, loc="lower left")
    fig.tight_layout(); fig.savefig(F + "closure_kernel.pdf"); plt.close(fig)
    check = float(np.max(np.abs(3/(3 + G[::12]) - kappa_static(kl[::12]))))

    # ---- 2. profiles on the two public problems ----
    show = [("Fourier", dict(color="#2a78d6", ls="--", lw=1.4)),
            ("ChainClosure", dict(color="#eb6834", ls="-.", lw=1.6)),
            ("Lin6", dict(color="#1baf7a", ls=":", lw=1.9)),
            ("PinnClosure", dict(color="#8a4fd3", ls=(0, (5, 1, 1, 1)), lw=1.5)),
            ("TunedChain", dict(color="#eda100", ls="-", lw=1.3))]
    label = {n: l for n, l, _ in ROWS}
    for tag, fname in (("public_poisson", "closure_profiles.pdf"), ("public_none", "closure_profiles_none.pdf")):
        d = cases.load(tag); x = d["x"]; tq, tT = 25, 100
        fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.8))
        Tt = d["truth"][tT]["T"]
        axs[0].plot(x, d["truth"][tq]["q"], color="#1a1a19", lw=2.6, label="VLB truth")
        axs[1].plot(x, Tt, color="#1a1a19", lw=2.6, label="VLB truth")
        axs[2].axhline(0, color="#1a1a19", lw=1.0)
        for n, sty in show:
            r = res["hot"][n, tag]
            if tq in r["q"]: axs[0].plot(x, r["q"][tq], **sty)
            if tT in r["T"]:
                axs[1].plot(x, r["T"][tT], **sty, label=label[n])
                axs[2].plot(x, r["T"][tT] - Tt, **sty)
        lim = 1.5*abs(d["truth"][tq]["q"]).max(); axs[0].set_ylim(-lim, lim)
        elim = 1.25*abs(res["hot"]["ChainClosure", tag]["T"][tT] - Tt).max(); axs[2].set_ylim(-elim, elim)
        axs[0].set_title(fr"Heat flux, $t={tq}$", fontsize=10)
        axs[1].set_title(fr"Temperature, $t={tT}$", fontsize=10)
        axs[2].set_title(fr"Temperature error, $t={tT}$", fontsize=10)
        for ax in axs: ax.set_xlabel(r"$x/\lambda_D$")
        axs[0].set_ylabel(r"$q$"); axs[1].set_ylabel(r"$T/T_0$"); axs[2].set_ylabel(r"$T-T_{\rm true}$")
        fig.legend(*axs[1].get_legend_handles_labels(), fontsize=8.5, loc="lower center", ncol=3, columnspacing=2.0)
        fig.tight_layout(rect=(0, 0.13, 1, 1)); fig.savefig(F + fname); plt.close(fig)

    # ---- 2a. each colleague's closure on the two public problems, T at t = 100 ----
    for key in ex["colleagues"]:
        fig, axs = plt.subplots(1, 2, figsize=(5.4, 2.6), sharey=True)
        for ax, (head, pub, _) in zip(axs, FIELDS):
            tag = pub[0]; d = cases.load(tag); x = d["x"]
            ax.plot(x, d["truth"][100]["T"], color="#1a1a19", lw=2.4, label="VLB truth")
            ax.plot(x, res["hot"]["Fourier", tag]["T"][100], color="#2a78d6", ls="--", lw=1.4, label="Fourier")
            r = ex["scores"][key][tag]
            if 100 in r["T"]: ax.plot(x, r["T"][100], color="#eb6834", lw=1.5, label=ex["label"][key])
            ax.set_title(f"{head}, $t=100$", fontsize=9); ax.set_xlabel(r"$x/\lambda_D$")
        axs[0].set_ylabel(r"$T/T_0$")
        fig.legend(*axs[0].get_legend_handles_labels(), fontsize=8, loc="lower center", ncol=3)
        fig.tight_layout(rect=(0, 0.1, 1, 1)); fig.savefig(F + f"closure_colleague_{key}.pdf"); plt.close(fig)

    # ---- 2b. what f looks like: the kinetic truth at t = 100, core and front ----
    hs = pickle.load(open("../data/hotspot_poisson_256_256_0.05.pkl", "rb"))
    xs, v, fe = hs["x"], hs["v"], hs["f_end"]; dv = v[1] - v[0]
    fig, axs = plt.subplots(1, 2, figsize=(5.6, 3.2), sharey=True)
    for ax, x0, where in zip(axs, (200.0, 70.0), ("core", "foot of the front")):
        i = int(np.argmin(abs(xs - x0))); fi = fe[i]
        n = fi.sum()*dv; u = (v*fi).sum()*dv/n; T = ((v - u)**2*fi).sum()*dv/n
        q = 0.5*((v - u)**3*fi).sum()*dv
        ax.semilogy(v, np.maximum(fi, 1e-30), color="#1a1a19", lw=2.2, label=r"$f$ (VLB)")
        ax.semilogy(v, n/np.sqrt(2*np.pi*T)*np.exp(-(v - u)**2/(2*T)), color="#2a78d6", ls="--", lw=1.4,
                    label="Maxwellian, same $n,u,T$")
        ax.set_title(f"{where}, $x={xs[i]:.0f}$\n" + fr"$T={T:.2f}$, $q={q:+.3f}$", fontsize=9)
        ax.set_xlabel(r"$v/v_{t0}$"); ax.set_xlim(-6, 6); ax.set_ylim(1e-11, 3)
    axs[0].set_ylabel(r"$f(x,v)$ at $t=100$"); fig.legend(*axs[0].get_legend_handles_labels(), fontsize=8.5, loc="lower center", ncol=2)
    fig.tight_layout(rect=(0, 0.08, 1, 1)); fig.savefig(F + "closure_f.pdf"); plt.close(fig)

    # ---- 3. score table from the consolidated JSON files ----
    def mean(n, tags, key):
        v = [cons[n][t].get(key) for t in tags]
        return None if any(a is None for a in v) or any(cons[n][t]["status"] != "ok" for t in tags) else float(np.mean(v))
    floor = {}
    for fld in ("poisson", "none"):
        o = pickle.load(open(f"../data/oracle_{fld}_256_256_0.05.pkl", "rb"))
        floor[fld] = float(np.mean([o["scores"][256]["by_time"][t]["score"] for t in (10, 25, 50, 100)]))
        floor[fld, 100] = float(o["scores"][256]["by_time"][100]["score"])
    best = {(tags, key): min(v for v in (mean(n, list(tags), key) for n, _, _ in ROWS) if v is not None)
            for tags in (tuple(HIDDEN), tuple(PUBLIC)) for key in ("post_100", "post_mean", "apriori_mean")}
    def cell(n, tags, key):
        v = mean(n, tags, key)
        s = num(v)
        return r"\textbf{" + s + "}" if v is not None and v == best[tuple(tags), key] else s
    L = [r"\begin{tabular}{@{}llcccccc@{}}", r"\toprule",
         r" & & \multicolumn{3}{c}{Held-out cases (3)} & \multicolumn{3}{c}{Public problems (2)}\\",
         r"\cmidrule(lr){3-5}\cmidrule(l){6-8}",
         r"Closure & Kind & $q$ & $T$, $t=100$ & $T$, mean & $q$ & $T$, $t=100$ & $T$, mean\\", r"\midrule"]
    prev = None
    for n, lab, kind in ROWS:
        grp = "b" if kind == "baseline" else "d" if kind.startswith("derived") else "l"
        if prev and grp != prev: L.append(r"\addlinespace[2pt]")
        prev = grp
        fails = [t for t in HIDDEN + PUBLIC if cons[n][t]["status"] != "ok"]
        L.append(f"{lab} & {kind.replace('*', '$^\\dagger$')} & {cell(n, HIDDEN, 'apriori_mean')} & {cell(n, HIDDEN, 'post_100')} & {cell(n, HIDDEN, 'post_mean')}"
                 f" & {cell(n, PUBLIC, 'apriori_mean')} & {cell(n, PUBLIC, 'post_100')} & {cell(n, PUBLIC, 'post_mean')}"
                 + (r" (failed: " + ", ".join(fails).replace("_", r"\_") + ")" if fails else "") + r"\\")
    L += [r"\midrule", f"Solver floor (true $q$) & & & & & & {num(np.mean([floor['poisson', 100], floor['none', 100]]), 4)} & {num(np.mean([floor['poisson'], floor['none']]), 4)}\\\\",
          r"\bottomrule", r"\end{tabular}"]
    open(F + "closure_scores.tex", "w").write("\n".join(L) + "\n")

    # ---- 3b. the same scores split by field: Poisson and field-free ----
    allrows = [(n, l, cons[n]) for n, l, _ in ROWS[:2]] \
        + [(k, ex["label"][k], ex["scores"][k]) for k, _, _ in EXTRA] \
        + [(n, l, cons[n]) for n, l, _ in ROWS[2:]] \
        + [(k, ex["label"][k], ex["scores"][k]) for k in ex["colleagues"]]
    base = ["Fourier", "FluxLimited", "FixedKernel", "LocalKernel", "Grad4"]
    allrows.sort(key=lambda r: base.index(r[0]) if r[0] in base else len(base))
    G = lambda r, t, key: r[t].get(key, r[t].get(str(key)))
    def fmean(r, tags, key):
        """Mean over the cases; for a posteriori, None when any run failed."""
        v = [r[t][key] for t in tags]
        return None if any(a is None for a in v) else float(np.mean(v))
    def tfail(r, tags):
        ts = [float(r[t]["status"].split("t=")[1].split()[0]) for t in tags if r[t]["status"] != "ok"]
        return min(ts) if ts else None
    cols = [(h, kind, tags) for kind in ("Public", "Held-out") for h, pub, hid in FIELDS for tags in [pub if kind == "Public" else hid]]
    def field_cells(key, fail_time):
        bst = [min(v for v in (fmean(r, tags, key) for _, _, r in allrows) if v is not None) for _, _, tags in cols]
        out = {}
        for n, _, r in allrows:
            cells = []
            for (h, kind, tags), b in zip(cols, bst):
                v = fmean(r, tags, key); tf = tfail(r, tags)
                cells.append((f"fails, $t={tf:.1f}$" if fail_time else "fails") if key.startswith("post") and tf is not None
                             else r"\textbf{" + num(v) + "}" if num(v) == num(b) else num(v))
            out[n] = cells
        return out
    heads = " & ".join(h + (f" ({len(tags)})" if kind == "Held-out" else "") for h, kind, tags in cols)
    gap = lambda n: [r"\addlinespace[2pt]"] if n in ("ChainClosure", "TunedChain") or (ex["colleagues"] and n == ex["colleagues"][0]) else []
    # a posteriori T: the sprint's score (t = 100) and the mean of the four output times, side by side
    c100, cmean = field_cells("post_100", False), field_cells("post_mean", False)
    short = " & ".join("P" + (f" ({len(tags)})" if kind == "Held-out" else "") if h == "Poisson" else "ff" for h, kind, tags in cols)
    L = [r"\begin{tabular}{@{}lcccccccc@{}}", r"\toprule",
         r" & \multicolumn{4}{c}{At $t=100$ (the sprint's score)} & \multicolumn{4}{c}{Mean of $t=10,25,50,100$}\\", r"\cmidrule(lr){2-5}\cmidrule(l){6-9}",
         r" & \multicolumn{2}{c}{Public} & \multicolumn{2}{c}{Held-out} & \multicolumn{2}{c}{Public} & \multicolumn{2}{c}{Held-out}\\",
         f"Closure & {short} & {short}" + r"\\", r"\midrule"]
    for n, lab, r in allrows:
        L += gap(n) + [lab + " & " + " & ".join(c100[n] + cmean[n]) + r"\\"]
    L += [r"\midrule", f"Solver floor (true $q$) & {num(floor['poisson', 100], 4)} & {num(floor['none', 100], 4)} & -- & -- & "
                       f"{num(floor['poisson'], 4)} & {num(floor['none'], 4)} & -- & --\\\\", r"\bottomrule", r"\end{tabular}"]
    open(F + "closure_field_post.tex", "w").write("\n".join(L) + "\n")
    cpri = field_cells("apriori_mean", False)
    L = [r"\begin{tabular}{@{}lcccc@{}}", r"\toprule",
         r" & \multicolumn{2}{c}{Public problems} & \multicolumn{2}{c}{Held-out cases}\\", r"\cmidrule(lr){2-3}\cmidrule(l){4-5}",
         f"Closure & {heads}" + r"\\", r"\midrule"]
    for n, lab, r in allrows:
        L += gap(n) + [lab + " & " + " & ".join(cpri[n]) + r"\\"]
    L += [r"\bottomrule", r"\end{tabular}"]
    open(F + "closure_field_prior.tex", "w").write("\n".join(L) + "\n")

    # ---- 4. linear tier ----
    kls = [0.03, 0.1, 0.3, 1.0, 3.0]
    L = [r"\begin{tabular}{@{}l" + "c"*len(kls) + "@{}}", r"\toprule",
         r" & \multicolumn{" + str(len(kls)) + r"}{c}{$k\lambda_{\rm mfp}$}\\", r"\cmidrule(l){2-" + str(len(kls) + 1) + "}",
         "Closure & " + " & ".join(f"{k:g}" for k in kls) + r"\\", r"\midrule"]
    for n, lab, r in [(n, lab, res["linear"].get(n)) for n, lab, _ in ROWS] + [(k, ex["label"][k], ex["linear"].get(k)) for k in ex["colleagues"]]:
        if r is None: continue
        L.append(lab + " & " + " & ".join("failed" if isinstance(r[k], str) else num(r[k]) for k in kls) + r"\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(F + "closure_linear.tex", "w").write("\n".join(L) + "\n")

    # ---- the cases, from cases.py: which set each belongs to and what it was used for ----
    sets = [("train", "Training", "fitting coefficients and weights"), ("val", "Validation", "choosing between variants"),
            ("public", "Public", "scoring only (the sprint's problems)"), ("hidden", "Held-out", "scoring only (made after the closures)")]
    L = [r"\begin{tabular}{|l|l|c|c|c|c|c|l|l|}", r"\hline",
         r"\textbf{Set} & \textbf{Case} & $T_c$ & $T_h$ & $p$ & $H_0$ & $\nu_0$ & \textbf{Field} & \textbf{Used for}\\", r"\hline"]
    for g, lab, use in sets:
        tags = cases.GROUPS[g]
        for i, t in enumerate(tags):
            P = cases.params(t)
            L.append((f"{lab} ({len(tags)})" if i == 0 else "") + " & " + r"\texttt{" + t.replace("_", r"\_") + "} & "
                     + " & ".join(f"{P[k]:g}" for k in ("Tc", "Th", "pw", "H0", "nu0"))
                     + " & " + ("Poisson" if P["field"] == "poisson" else "none") + " & " + (use if i == 0 else "") + r"\\")
            L.append(r"\hline" if i == len(tags) - 1 else r"\cline{2-8}")
    L.append(r"\end{tabular}")
    open(F + "closure_cases.tex", "w").write("\n".join(L) + "\n")
    M_cases = {f"n{lab.replace('-', '')}": str(len(cases.GROUPS[g])) for g, lab, _ in sets}

    # ---- 5. numbers quoted in the text ----
    kn = json.load(open("entries/p4_inloop_params.json"))["knobs"]
    ratio = lambda a, b, tags: mean(a, tags, "post_100")/mean(b, tags, "post_100")
    M = {"knobBeta": f"{kn['beta']:.2f}", "knobG": f"{kn['g']:.2f}", "knobD": f"{kn['d']:.1f}",
         "floorPoisson": f"{floor['poisson', 100]:.4f}", "floorNone": f"{floor['none', 100]:.4f}",
         "phaseMixSlope": f"{c:.2f}", "kappaCheck": f"{check:.1e}",
         "FourierOverChain": f"{ratio('Fourier', 'ChainClosure', HIDDEN):.1f}",
         "ChainOverBest": f"{mean('ChainClosure', HIDDEN, 'post_100')/best[tuple(HIDDEN), 'post_100']:.1f}"}
    h100 = lambda n: mean(n, HIDDEN, "post_100")
    M.update(heldChainFiveT=num(h100("Chain5T")), heldTuned=num(h100("TunedChain")), heldHybrid=num(h100("HybridChainFit")),
             srcFactor=f"{h100('ChainClosure')/h100('ChainBurnett'):.1f}", modeFactor=f"{h100('ChainClosure')/h100('Chain5'):.1f}",
             twinDiff=f"{max(abs(cons['Chain5'][t]['post_100'] - cons['Dyn4'][t]['post_100']) for t in HIDDEN + PUBLIC):.4f}")
    wz = lambda f: float(np.load("entries/" + f)["loss"])
    M["pinnLoss"], M["pinnLossG"] = f"{wz('p1_pinn_weights.npz'):.3f}", f"{wz('p1_pinn_weights_g.npz'):.2f}"
    # one score line per closure, shown in the footer of its slide: both fields, public and held-out
    def both(r, kind, key):          # "Poisson value / field-free value"
        return " / ".join("fails" if key == "post_100" and tfail(r, tags) is not None else num(fmean(r, tags, key))
                          for _, pub, hid in FIELDS for tags in [pub if kind == "Public" else hid])
    SL = {n: "Poisson / field-free. " + ". ".join(
              f"{kind}: $q$ {both(r, kind, 'apriori_mean')}, $T_{{100}}$ {both(r, kind, 'post_100')}"
              for kind in ("Public", "Held-out")) for n, _, r in allrows}
    g4 = ex["scores"]["Grad4"]
    M["gradFailP"], M["gradFailN"] = f"{tfail(g4, ['public_poisson']):.1f}", f"{tfail(g4, ['public_none']):.1f}"
    M["gradFailHP"], M["gradFailHN"] = f"{tfail(g4, FIELDS[0][2]):.1f}", f"{tfail(g4, FIELDS[1][2]):.1f}"
    byname = {n: r for n, _, r in allrows}
    fr = lambda n: fmean(byname[n], ["public_none"], "post_100")/fmean(byname[n], ["public_poisson"], "post_100")
    M["kernelFieldRatioA"], M["kernelFieldRatioB"] = f"{fr('LearnedAB2'):.1f}", f"{fr('MLPAB2_ens'):.1f}"
    chain = ["ChainClosure", "ChainBurnett", "DepthSrc", "Chain5", "Dyn4", "Lin6", "Chain5T"]
    M["chainFieldLo"], M["chainFieldHi"] = f"{min(fr(n) for n in chain):.1f}", f"{max(fr(n) for n in chain):.1f}"
    M.update(M_cases)
    out = "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items())
    out += "".join(f"\\expandafter\\def\\csname sl{k}\\endcsname{{{v}}}\n" for k, v in SL.items())
    # public scores, "Poisson / field-free", for the side-by-side comparison slides
    for n, _, r in allrows:
        if n in base or n in [k for k, _, _ in ROWS]:
            out += f"\\expandafter\\def\\csname blq{n}\\endcsname{{{both(r, 'Public', 'apriori_mean')}}}\n"
            out += f"\\expandafter\\def\\csname blT{n}\\endcsname{{{both(r, 'Public', 'post_100')}}}\n"
    open(F + "closure_numbers.tex", "w").write(out)

    # ---- rerun against the consolidated record ----
    print("a posteriori mean on the public problems: consolidated JSON vs this rerun")
    for n, _, _ in ROWS:
        for t in PUBLIC:
            r = res["hot"].get((n, t))
            if r is None: print(f"  {n:16s} {t:15s} not rerun"); continue
            new = float(np.mean(list(r["post"].values()))) if len(r["post"]) == 4 else float("nan")
            old = cons[n][t]["post_mean"]
            print(f"  {n:16s} {t:15s} {old:.4f} {new:.4f} {r['status']}" + ("" if abs(new - old) < 5e-4 else "   <-- differs"))
    for k, v in M.items(): print(f"  {k} = {v}")


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 6)
    elif len(sys.argv) > 1 and sys.argv[1] == "extra":
        extra(int(sys.argv[2]) if len(sys.argv) > 2 else 6)
    else:
        build()
