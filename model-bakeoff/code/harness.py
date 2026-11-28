"""harness.py -- shared machinery for evaluate.py (sprint rules as delivered) and
evaluate_plus.py (extended rules).  Uses only the public interface of moments3.py."""
import sys, os, time, pickle, importlib, importlib.util, inspect
import numpy as np
from moments3 import Grid, Moments3, Closure, a_priori
from linear_theory import linear_history

DATA = "../data/"
TIMES = [10, 25, 50, 100]
LINEAR_CASES = [(0.03, 1000.), (0.1, 600.), (0.3, 300.), (1.0, 200.), (3.0, 200.)]   # (k lambda, t_end)


def load_entry(spec):
    """'path/to/file.py:ClassName', 'module:ClassName', or either without the class name
    when the file defines exactly one Closure subclass.  Returns the class."""
    path, _, cls = spec.partition(":")
    if path.endswith(".py"):
        sys.path.insert(0, os.path.dirname(os.path.abspath(path)))
        sp = importlib.util.spec_from_file_location("entry_module", path)
        mod = importlib.util.module_from_spec(sp); sp.loader.exec_module(mod)
    else:
        mod = importlib.import_module(path)
    if cls:
        return getattr(mod, cls)
    found = [c for _, c in inspect.getmembers(mod, inspect.isclass)
             if issubclass(c, Closure) and c.__module__ == mod.__name__]
    if len(found) != 1:
        raise SystemExit(f"{spec}: name the class, e.g. {path}:MyClosure (found {[c.__name__ for c in found]})")
    return found[0]


def load_pickle(name, hint):
    try:
        return pickle.load(open(DATA + name, "rb"))
    except FileNotFoundError:
        raise SystemExit(f"missing {DATA}{name}: run `{hint}` first")


def load_truth(field):
    return load_pickle(f"hotspot_{field}_256_256_0.05.pkl", f"python hotspot.py {field}")


def problem(params):
    """Initial temperature and heating of the Tier-2 hot spot, from the truth file's parameters."""
    L, pw = params["L"], params["pw"]
    shape = lambda x: ((1 + np.cos(2*np.pi*(x - L/2)/L))/2)**pw
    T0 = lambda x: params["Tc"] + (params["Th"] - params["Tc"])*shape(x)
    heat = lambda x, t: params["H0"]*shape(x)
    return T0, heat


def run_fluid(grid, closure, T_init, times, heating=None):
    """Run the 3-moment solver, stopping at the first non-finite state or exception.
    Returns (snapshots by time, status, wall seconds).  Failures stay in the record."""
    m = Moments3(grid, closure, heating=heating)
    snaps, status, t0 = {}, "ok", time.time()
    with np.errstate(all="ignore"):
        try:
            m.set_state(1.0, 0.0, T_init)
            for to in times:
                while m.t < to - 1e-12:
                    dt = min(m.dt_max(), to - m.t)
                    if not (np.isfinite(dt) and dt > 0):
                        raise FloatingPointError("time step not finite")
                    m.step(dt)
                    if not np.all(np.isfinite(m.U)) or np.any(m.prim(m.U)[2] <= 0):
                        raise FloatingPointError("state not finite or p <= 0")
                snaps[to] = m.snapshot()
        except Exception as e:
            status = f"failed at t={m.t:.1f} ({type(e).__name__}: {e})"
    return snaps, status, time.time() - t0


def rel_q(q, qtrue):
    return float(np.linalg.norm(q - qtrue)/np.linalg.norm(qtrue))


def post_score(T, Ttrue):
    return float(np.linalg.norm(T - Ttrue)/np.linalg.norm(Ttrue - Ttrue.mean()))


def hotspot_run(cls, field):
    """Tier 2 for one closure class on one track.  One instance does the a posteriori run
    and then the a priori evaluation, as in hotspot.py."""
    d = load_truth(field); P = d["params"]; truth = {int(round(s["t"])): s for s in d["truth"]}
    T0, heat = problem(P)
    g = Grid(P["L"], P["Nx"], P["nu0"], "coulomb", field)
    c = cls()
    snaps, status, wall = run_fluid(g, c, T0(g.x), TIMES, heat)
    return dict(c=c, g=g, truth=truth, snaps=snaps, status=status, wall=wall, name=c.name)


def apriori_snapshots(run):
    """Tier 0 as delivered: q from each truth snapshot's own state.  None for closures with
    their own evolving fields, which have no answer from a single snapshot."""
    c, g = run["c"], run["g"]
    if c.n_aux > 0:
        return None
    with np.errstate(all="ignore"):
        return {t: rel_q(a_priori(c, g, run["truth"][t]), run["truth"][t]["q"]) for t in TIMES}


def post_scores(run):
    return {t: post_score(run["snaps"][t]["T"], run["truth"][t]["T"]) for t in TIMES if t in run["snaps"]}


def linear_tier(cls, Nx=64, k=0.05, eps=1e-3):
    """Tier 1: T_hat(t) against exact linear theory; error = max_t |T_hat - exact| / eps."""
    out = {}
    for kl, tend in LINEAR_CASES:
        nu = k/kl; L = 2*np.pi/k
        g = Grid(L, Nx, nu)
        tout = list(np.linspace(tend/200, tend, 200))
        snaps, status, _ = run_fluid(g, cls(), 1 + eps*np.cos(k*g.x), tout)
        if status != "ok":
            out[kl] = status; continue
        Th = np.array([2*np.real(np.fft.fft(snaps[t]["T"])[1])/Nx for t in tout])
        tl = np.linspace(0, tend, 2001)
        dT, _ = linear_history(k, nu, eps, tl, N=500)
        out[kl] = float(np.max(np.abs(Th - np.interp(tout, tl, dT.real)))/eps)
    return out


def fmt(x, w=6, p=2):
    return f"{x:{w}.{p}f}" if isinstance(x, float) else f"{str(x):>{w}}"
