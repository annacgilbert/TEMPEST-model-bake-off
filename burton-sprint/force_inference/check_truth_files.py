"""Check what the recorded forces in the simulated runs mean.  Usage: python3 check_truth_files.py <data_dir>
1. Recompute the pair force from the simulator's formula (simulate.py, pair_forces_wake) at the recorded positions.
2. Find which time window of traj.npz the forces in case_truth.npz correspond to."""
import sys, math, numpy as np
EPS0 = 8.8541878128e-12   # values below are from data/run_1001/case_source.toml
A = 2.0949e-19; LAMC = np.array([0.0033091, 0.00054558]); QC = np.array([1.0, 0.78224]); QT, HW, BW, LQ, ZREF = 0.5, 0.00024, 0.2, 0.001, 3e-5
FLOOR = 8e-16 / (QC * math.sqrt(4 * math.pi * EPS0 * A)); LAM = np.sqrt(np.outer(LAMC, LAMC))

def pair_force(x, cls):
    d = x[..., :, None, :] - x[..., None, :, :]; eye = np.eye(x.shape[-2], dtype=bool)
    r = np.where(eye, 1.0, np.linalg.norm(d, axis=-1)); lam = LAM[cls[:, None], cls[None, :]]
    q = QC[cls] * np.maximum((LQ - x[..., 2]) / (LQ - ZREF), FLOOR[cls]); qq = q[..., :, None] * q[..., None, :]
    fy = A * np.exp(-r / lam) / r * (1 / r + 1 / lam) / r
    dw = d + np.array([0, 0, HW]); rw = np.linalg.norm(dw, axis=-1); e = np.exp(-rw / lam)
    fw = A * QT * e * (1 / rw + 1 / lam) / rw**2 / (1 + BW * lam * e / rw)**2
    return np.where(eye[..., None], 0.0, (qq * fy)[..., None] * d - (qq * fw)[..., None] * dw).sum(-2)

rel = lambda p, y: np.sqrt(((p - y)**2).sum() / (y**2).sum())
data = sys.argv[1]; J = np.load(f"{data}/run_1001/traj.npz"); C = np.load(f"{data}/run_1001/case_truth.npz"); cls = J["size_class"]
print("formula at traj.npz positions vs traj.npz f_pair:        rel. diff %.3f" % rel(pair_force(J["x"][1::20], cls), J["f_pair"][1::20]))
ok = np.isfinite(C["f_pair"]).all((1, 2))
print("formula at case_truth.npz positions vs its f_pair:       rel. diff %.3f" % rel(pair_force(C["xyz"][ok], cls), C["f_pair"][ok]))
k = np.arange(5, 595); i = np.searchsorted(J["t"], C["t"][k] - 1e-9); y = C["f_pair"][k]
print("case_truth f_pair vs traj f_pair at the same instant:    rel. diff %.3f" % rel(J["f_pair"][i], y))
print("case_truth f_pair vs mean of traj f_pair over the 20 samples ending at that instant: rel. diff %.3f" % rel(np.mean([J["f_pair"][i + o] for o in range(-19, 1)], 0), y))
