"""make_closure_slides.py -- figures and tables for docs/closure_slides/closures.tex.

Run from model-bakeoff/code/ :

    python make_closure_slides.py run [nproc]   # reruns the closures; writes ../data/closure_slides.pkl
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
  - ../data/evalplus_ChainClosure.pkl        (sprint baselines on the public problems; from
                                              `python evaluate_plus.py my_closures.py:ChainClosure`),
and writes closure_kernel.pdf, closure_profiles.pdf, closure_f.pdf, closure_scores.tex,
closure_linear.tex and closure_numbers.tex to ../figs/.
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

    # ---- 2. profiles on the public Poisson problem ----
    show = [("Fourier", dict(color="#2a78d6", ls="--", lw=1.4)),
            ("ChainClosure", dict(color="#eb6834", ls="-.", lw=1.6)),
            ("Lin6", dict(color="#1baf7a", ls=":", lw=1.9)),
            ("PinnClosure", dict(color="#8a4fd3", ls=(0, (5, 1, 1, 1)), lw=1.5)),
            ("TunedChain", dict(color="#eda100", ls="-", lw=1.3))]
    label = {n: l for n, l, _ in ROWS}
    d = cases.load("public_poisson"); x = d["x"]; tq, tT = 25, 100
    fig, axs = plt.subplots(1, 3, figsize=(9.6, 3.8))
    Tt = d["truth"][tT]["T"]
    axs[0].plot(x, d["truth"][tq]["q"], color="#1a1a19", lw=2.6, label="VLB truth")
    axs[1].plot(x, Tt, color="#1a1a19", lw=2.6, label="VLB truth")
    axs[2].axhline(0, color="#1a1a19", lw=1.0)
    for n, sty in show:
        r = res["hot"][n, "public_poisson"]
        if tq in r["q"]: axs[0].plot(x, r["q"][tq], **sty)
        if tT in r["T"]:
            axs[1].plot(x, r["T"][tT], **sty, label=label[n])
            axs[2].plot(x, r["T"][tT] - Tt, **sty)
    lim = 1.5*abs(d["truth"][tq]["q"]).max(); axs[0].set_ylim(-lim, lim)
    elim = 1.25*abs(res["hot"]["ChainClosure", "public_poisson"]["T"][tT] - Tt).max(); axs[2].set_ylim(-elim, elim)
    axs[0].set_title(fr"Heat flux, $t={tq}$", fontsize=10)
    axs[1].set_title(fr"Temperature, $t={tT}$", fontsize=10)
    axs[2].set_title(fr"Temperature error, $t={tT}$", fontsize=10)
    for ax in axs: ax.set_xlabel(r"$x/\lambda_D$")
    axs[0].set_ylabel(r"$q$"); axs[1].set_ylabel(r"$T/T_0$"); axs[2].set_ylabel(r"$T-T_{\rm true}$")
    fig.legend(*axs[1].get_legend_handles_labels(), fontsize=8.5, loc="lower center", ncol=3, columnspacing=2.0)
    fig.tight_layout(rect=(0, 0.13, 1, 1)); fig.savefig(F + "closure_profiles.pdf"); plt.close(fig)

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
    best = {(tags, key): min(v for v in (mean(n, list(tags), key) for n, _, _ in ROWS) if v is not None)
            for tags in (tuple(HIDDEN), tuple(PUBLIC)) for key in ("post_mean", "apriori_mean")}
    def cell(n, tags, key):
        v = mean(n, tags, key)
        s = num(v)
        return r"\textbf{" + s + "}" if v is not None and v == best[tuple(tags), key] else s
    L = [r"\begin{tabular}{@{}llcccc@{}}", r"\toprule",
         r" & & \multicolumn{2}{c}{Held-out cases (3)} & \multicolumn{2}{c}{Public problems (2)}\\",
         r"\cmidrule(lr){3-4}\cmidrule(l){5-6}",
         r"Closure & Kind & a priori $q$ & a posteriori $T$ & a priori $q$ & a posteriori $T$\\", r"\midrule"]
    prev = None
    for n, lab, kind in ROWS:
        grp = "b" if kind == "baseline" else "d" if kind.startswith("derived") else "l"
        if prev and grp != prev: L.append(r"\addlinespace[2pt]")
        prev = grp
        fails = [t for t in HIDDEN + PUBLIC if cons[n][t]["status"] != "ok"]
        L.append(f"{lab} & {kind.replace('*', '$^\\dagger$')} & {cell(n, HIDDEN, 'apriori_mean')} & {cell(n, HIDDEN, 'post_mean')}"
                 f" & {cell(n, PUBLIC, 'apriori_mean')} & {cell(n, PUBLIC, 'post_mean')}"
                 + (r" (failed: " + ", ".join(fails).replace("_", r"\_") + ")" if fails else "") + r"\\")
    L += [r"\midrule", f"Solver floor (true $q$) & & & & & {num(np.mean(list(floor.values())), 4)}\\\\",
          r"\bottomrule", r"\end{tabular}"]
    open(F + "closure_scores.tex", "w").write("\n".join(L) + "\n")

    # ---- 4. linear tier ----
    kls = [0.03, 0.1, 0.3, 1.0, 3.0]
    L = [r"\begin{tabular}{@{}l" + "c"*len(kls) + "@{}}", r"\toprule",
         r" & \multicolumn{" + str(len(kls)) + r"}{c}{$k\lambda_{\rm mfp}$}\\", r"\cmidrule(l){2-" + str(len(kls) + 1) + "}",
         "Closure & " + " & ".join(f"{k:g}" for k in kls) + r"\\", r"\midrule"]
    for n, lab, kind in ROWS:
        r = res["linear"].get(n)
        if r is None: continue
        L.append(lab + " & " + " & ".join("failed" if isinstance(r[k], str) else num(r[k]) for k in kls) + r"\\")
    L += [r"\bottomrule", r"\end{tabular}"]
    open(F + "closure_linear.tex", "w").write("\n".join(L) + "\n")

    # ---- 5. numbers quoted in the text ----
    kn = json.load(open("entries/p4_inloop_params.json"))["knobs"]
    ratio = lambda a, b, tags: mean(a, tags, "post_mean")/mean(b, tags, "post_mean")
    M = {"knobBeta": f"{kn['beta']:.2f}", "knobG": f"{kn['g']:.2f}", "knobD": f"{kn['d']:.1f}",
         "floorPoisson": f"{floor['poisson']:.4f}", "floorNone": f"{floor['none']:.4f}",
         "phaseMixSlope": f"{c:.2f}", "kappaCheck": f"{check:.1e}",
         "FourierOverChain": f"{ratio('Fourier', 'ChainClosure', HIDDEN):.1f}",
         "ChainOverBest": f"{mean('ChainClosure', HIDDEN, 'post_mean')/best[tuple(HIDDEN), 'post_mean']:.1f}"}
    wz = lambda f: float(np.load("entries/" + f)["loss"])
    M["pinnLoss"], M["pinnLossG"] = f"{wz('p1_pinn_weights.npz'):.3f}", f"{wz('p1_pinn_weights_g.npz'):.2f}"
    out = "".join(f"\\newcommand{{\\{k}}}{{{v}}}\n" for k, v in M.items())
    # one score line per closure, shown in the footer of its slide
    SL = {n: f"Held-out cases: a priori $q$ {num(mean(n, HIDDEN, 'apriori_mean'))}, a posteriori $T$ {num(mean(n, HIDDEN, 'post_mean'))}"
          for n, _, _ in ROWS}
    ev = pickle.load(open("../data/evalplus_ChainClosure.pkl", "rb"))["tier2"]      # baselines on the public problems
    for key, name in [("FluxLimited", "Flux-limited (f=0.1)"), ("FixedKernel", "Linear kernel (fixed lambda)"), ("Grad4", "Grad (4-moment)")]:
        r = {f: next(x for x in ev[f] if x["name"] == name) for f in ("poisson", "none")}
        if all(x["status"] == "ok" for x in r.values()):
            SL[key] = (f"Public problems (Poisson, field-free): a priori $q$ {num(r['poisson']['apriori_mean'])}, {num(r['none']['apriori_mean'])};"
                       f" a posteriori $T$ {num(r['poisson']['post_mean'])}, {num(r['none']['post_mean'])}")
        else:
            tf = {f: x["status"].split("t=")[1].split()[0] if "t=" in x["status"] else "ok" for f, x in r.items()}
            SL[key] = f"Public problems: the run fails at $t={tf['poisson']}$ (Poisson) and $t={tf['none']}$ (field-free)"
            M["gradFailP"], M["gradFailN"] = tf["poisson"], tf["none"]
            out += f"\\newcommand{{\\gradFailP}}{{{tf['poisson']}}}\n\\newcommand{{\\gradFailN}}{{{tf['none']}}}\n"
    out += "".join(f"\\expandafter\\def\\csname sl{k}\\endcsname{{{v}}}\n" for k, v in SL.items())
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
    else:
        build()
