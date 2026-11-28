import numpy as np, pickle, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from linear_theory import kappa_static
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
    "axes.edgecolor": "#888", "axes.labelcolor": "#222", "xtick.color": "#444", "ytick.color": "#444",
    "axes.grid": True, "grid.color": "#e6e6e6", "grid.linewidth": 0.6, "legend.frameon": False,
    "lines.linewidth": 2.0, "font.family": "serif", "mathtext.fontset": "cm"})
TRUTH = dict(color="#1a1a19", lw=2.6)
STY = {"Fourier": dict(color="#2a78d6", ls="--"),
       "Flux-limited (f=0.1)": dict(color="#eb6834", ls="-."),
       "Linear kernel": dict(color="#1baf7a", ls=":"),
       "Grad (4-moment)": dict(color="#eda100", ls=(0, (5, 1, 1, 1)))}
W1, W2 = (4.6, 3.0), (9.4, 3.1)
F = "../figs/"

# ---- 1. static kappa(k lambda) -----------------------------------------------------------
lin = pickle.load(open("../data/gate_linear.pkl", "rb")); k = 0.05
kl = np.logspace(-2, 1.3, 200)
fig, ax = plt.subplots(figsize=W1)
ax.semilogx(kl, np.ones_like(kl), **STY["Fourier"], label="Fourier")
ax.semilogx(kl, kappa_static(kl), color="#1a1a19", lw=2.0, label="Exact linear VLB (static)")
ax.semilogx(kl, 1.5/kl, color="#999", lw=1, ls=":", label=r"$\propto (k\lambda)^{-1}$ free streaming")
ax.set_ylim(0, 1.15); ax.set_xlabel(r"$k\lambda_{\rm mfp}$"); ax.set_ylabel(r"$\kappa(k)/\kappa_F$")
ax.legend(loc="lower left", fontsize=8.5)
fig.tight_layout(); fig.savefig(F+"kappa_static.pdf"); plt.close(fig)

# ---- 2. linear gate: T_hat(t) truth vs exact vs closures --------------------------------
fl = pickle.load(open("../data/fluid_linear.pkl", "rb"))
fig, axs = plt.subplots(1, 3, figsize=(9.4, 2.9), sharey=True)
for ax, kl_ in zip(axs, [0.1, 1.0, 3.0]):
    d = lin[kl_]; nu = d["nu"]; tau = nu*kl_**2
    ax.plot(d["tl"]*tau, d["dT"].real/1e-3, color="#1a1a19", lw=1.4, label="Exact linear theory")
    ax.plot(d["t"][::3]*tau, d["Th"][::3]/1e-3, "o", ms=4, mfc="none", mec="#1a1a19", mew=1.0, label="VLB code")
    for name in ["Fourier", "Linear kernel", "Grad (4-moment)"]:
        t, Th = fl[kl_][name]; ax.plot(t*tau, Th/1e-3, **STY[name], lw=1.6, label=name)
    ax.set_title(fr"$k\lambda_{{\rm mfp}}={kl_:g}$", fontsize=10); ax.set_xlabel(r"$t\,\nu (k\lambda)^2$")
    ax.set_xlim(0, min(d["tl"][-1]*tau, 4 if kl_ < 1 else 12))
axs[0].set_ylabel(r"$\hat T(t)/\hat T(0)$"); axs[0].set_ylim(-0.25, 1.05)
axs[-1].legend(fontsize=7.5, loc="upper right")
fig.tight_layout(); fig.savefig(F+"linear_gate.pdf"); plt.close(fig)

# ---- 3/4. hot spot ------------------------------------------------------------------------
def hot(field, tag):
    d = pickle.load(open(f"../data/hotspot_{field}_256_256_0.05.pkl", "rb"))
    x = d["x"]; tr = d["truth"]; names = ["Fourier", "Flux-limited (f=0.1)", "Linear kernel"]
    # a priori q at t=10 and t=50 ; a posteriori T at t=10 and 100
    fig, axs = plt.subplots(1, 2, figsize=W2)
    i = 1
    axs[0].plot(x, tr[i]["q"], **TRUTH, label="VLB truth")
    for nm in names: axs[0].plot(x, d["apriori"][nm][i], **STY[nm], lw=1.7, label=nm)
    axs[0].set_title(fr"A priori: $q$ from the true state, $t={tr[i]['t']:.0f}$", fontsize=10)
    axs[0].set_xlabel(r"$x/\lambda_D$"); axs[0].set_ylabel(r"$q$")
    lim = 1.6*abs(tr[i]["q"]).max(); axs[0].set_ylim(-lim, lim)
    big = abs(d["apriori"]["Fourier"][i]).max()/abs(tr[i]["q"]).max()
    axs[0].text(0.02, 0.04, f"Fourier peak is {big:.1f}x the true peak (off scale)", transform=axs[0].transAxes, fontsize=7.5, color="#444")
    axs[0].legend(fontsize=7.5, loc="upper left")
    j = 4
    axs[1].plot(x, tr[0]["T"], color="#bbb", lw=1.2, label="Initial")
    axs[1].plot(x, tr[j]["T"], **TRUTH, label="VLB truth")
    for nm in names: axs[1].plot(x, d["fluid"][nm][j]["T"], **STY[nm], lw=1.7, label=nm)
    axs[1].set_title(fr"A posteriori: $T$ after running to $t={tr[j]['t']:.0f}$", fontsize=10)
    axs[1].set_xlabel(r"$x/\lambda_D$"); axs[1].set_ylabel(r"$T/T_0$")
    axs[1].legend(fontsize=7.5, loc="upper left")
    fig.tight_layout(); fig.savefig(F+f"hotspot_{tag}.pdf"); plt.close(fig)
    return d
d = hot("poisson", "poisson"); hot("none", "none")

# ---- 5. distribution in the cold foot -----------------------------------------------------
x, v, f = d["x"], d["v"], d["f_end"]; tr = d["truth"][-1]
fig, ax = plt.subplots(figsize=W1)
cols = ["#2a78d6", "#eb6834", "#1baf7a", "#e87ba4"]
for c, x0 in zip(cols, [200, 120, 90, 70]):
    i = np.argmin(abs(x - x0)); n, u, T = tr["n"][i], tr["u"][i], tr["T"][i]
    fm = n/np.sqrt(2*np.pi*T)*np.exp(-(v-u)**2/(2*T))
    ax.semilogy(v, f[i], color=c, lw=1.8, label=fr"$x={x0}$, $T={T:.2f}$")
    ax.semilogy(v, fm, color=c, lw=1.0, ls="--")
ax.set_ylim(1e-12, 3); ax.set_xlim(-6.5, 6.5); ax.set_xlabel(r"$v/v_{t0}$"); ax.set_ylabel(r"$f(x,v)$")
ax.set_title("Solid: VLB.  Dashed: local Maxwellian", fontsize=9)
ax.legend(fontsize=7.5, loc="lower center")
fig.tight_layout(); fig.savefig(F+"f_tails.pdf"); plt.close(fig)

# ---- score table --------------------------------------------------------------------------
for field in ["poisson", "none"]:
    d = pickle.load(open(f"../data/hotspot_{field}_256_256_0.05.pkl", "rb")); tr = d["truth"]
    print(field)
    for nm in d["fluid"]:
        pri = np.mean([np.linalg.norm(d["apriori"][nm][i]-tr[i]["q"])/np.linalg.norm(tr[i]["q"]) for i in range(1, 5)])
        Tf = d["fluid"][nm][4]["T"]
        post = np.linalg.norm(Tf-tr[4]["T"])/np.linalg.norm(tr[4]["T"]-tr[4]["T"].mean()) if np.all(np.isfinite(Tf)) else np.nan
        print(f"  {nm:22s} a priori {pri:.2f}   a posteriori(t=100) {post:.2f}")
