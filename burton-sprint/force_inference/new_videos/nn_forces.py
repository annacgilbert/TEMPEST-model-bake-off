"""Lab force program (ForceInfer.py, commit b067cca, unmodified) on the new simulated videos, leave-one-run-out.
usage: nn_forces.py <folder holding ForceInfer.py> <out_dir of run_one.sh> <result_dir> <tool|truth> <held-out run> <epochs>.
  Training settings are cross_val_dat's for a 0.75Pa 15p file:
w=(t^2-1)^2, tau=16, ndim=4, networks 32/16, scale=18 (370 epochs), delta=0.25 std(Y), descriptor = mean height x 0.2.
Only change: training data are the 7 other runs instead of 9 blocks of one recording. True forces are used for scoring only."""
import sys, os, json, time, numpy as np, pandas as pd
LAB, NS, OUT = sys.argv[1:4]; sys.path.insert(0, LAB)
import ForceInfer as FI, tensorflow as tf
tf.config.threading.set_intra_op_parallelism_threads(1); tf.config.threading.set_inter_op_parallelism_threads(1)
src, held, epochs = sys.argv[4], int(sys.argv[5]), int(sys.argv[6]); RUNS = list(range(9001, 9009)); tf.random.set_seed(held); np.random.seed(held)
W = (FI.t**2 - 1)**2; TAU = 16; D = f"{NS}/nominal/run_%d"; CSV = OUT + "/csv"; os.makedirs(CSV, exist_ok=True)

def stretch(r):
    d = np.load(D % r + "/track/common/tracks.npz"); f = d["frame"]; ok = np.bincount(f, minlength=600) == 15; best = (0, 0); s = None
    for k in range(601):
        if k < 600 and ok[k]: s = k if s is None else s
        elif s is not None:
            if k - s > best[1] - best[0]: best = (s, k)
            s = None
    m = (f >= best[0]) & (f < best[1]); assert len(np.unique(d["track_id"][m])) == 15; return best, d, m

def make_csv(r):
    (a, b), d, m = stretch(r); p = f"{CSV}/{src}_{r}_{os.getpid()}_0.75Pa15p.csv"
    if src == "tool":
        ids = np.unique(d["track_id"][m]); df = pd.DataFrame(dict(frame=d["frame"][m] - a, particle=np.searchsorted(ids, d["track_id"][m]),
            x=d["x_px"][m] * .0439, y=d["y_px"][m] * .0439, z=d["z_sl"][m] * .1253, mass=d["brightness"][m]))
    else:
        J = np.load(D % r + "/traj.npz"); C = np.load(D % r + "/case_truth.npz"); L = C["t_lit"][a:b]; assert np.isfinite(L).all()
        X = np.stack([[np.interp(L[:, i], J["t"], J["x"][:, i, k]) for k in range(3)] for i in range(15)], 1).transpose(2, 1, 0) * 1e3   # (sweep, particle, xyz) mm
        k, i = np.meshgrid(np.arange(b - a), np.arange(15), indexing="ij")
        df = pd.DataFrame(dict(frame=k.ravel(), particle=i.ravel(), x=X[..., 0].ravel(), y=X[..., 1].ravel(), z=X[..., 2].ravel(), mass=1.0))
    df.sort_values(["frame", "particle"]).reset_index(drop=True).to_csv(p); return p

def xy(r):
    p = make_csv(r); X1, X2, Y1, Y2 = FI.get_data(p, [.9], W, TAU, nparticles=15, ndim=4, deltat=.005); os.remove(p)
    return tf.concat([X1[0], X2[0]], 0), tf.concat([X1[1], X2[1]], 0), tf.concat([Y1, Y2], 0)

tr = [xy(r) for r in RUNS if r != held]; te = xy(held); X = [tf.concat([q[0] for q in tr], 0), tf.concat([q[1] for q in tr], 0)]; Y = tf.concat([q[2] for q in tr], 0)
mdl = FI.MyModel1(FI.w_to_coef(W, TAU), 15, 4, 2, 32, 16); mb = 64
mdl.compile(loss=tf.keras.losses.Huber(delta=float(Y.numpy().std()) * .25), metrics=[FI.myr2()], optimizer=tf.keras.optimizers.legacy.RMSprop(learning_rate=.004))
t0 = time.time(); sc = (epochs - 10) // 20
h = mdl.fit(X, Y, mb, epochs, verbose=0, callbacks=[tf.keras.callbacks.LearningRateScheduler(FI.exp_decay_epoch(max(sc, 1)), 0)]); sec = time.time() - t0
P = mdl.predict([te[0], te[1]], batch_size=512, verbose=0); r2 = 1 - ((P - te[2].numpy())**2).sum() / (te[2].numpy()**2).sum()
# true forces at true positions of the held-out run
J = np.load(D % held + "/traj.npz"); C = np.load(D % held + "/case_truth.npz"); (a, b), _, _ = stretch(held); ii = np.searchsorted(J["t"], C["t"] - 1e-9)[a:b]
x = J["x"][ii] * 1e3; x = x - x.mean((0, 1)); s = x[..., 2].mean(0) * .2; s = s - s.mean(); inp = np.concatenate([x, np.broadcast_to(s[None, :, None], x.shape[:2] + (1,))], -1).astype("f4"); f = np.zeros(x.shape[:2] + (2,))
for i in range(15):
    for j in range(15):
        if i != j: f[:, i] += mdl.F_int(tf.constant(np.repeat(np.concatenate([inp[:, i], inp[:, j]], -1)[:, None], 2, 1))).numpy()[:, 0]   # doubled middle axis: the lab code squeezes length-1 axes
f = f * 100 * 1e-3 * J["mass_kg"][None, :, None]; tp = J["f_pair"][ii][..., :2]
rel = lambda p, y: float(np.sqrt(((p - y)**2).sum() / (y**2).sum()))
g = mdl.g_w(tf.constant(s[:, None].astype("f4"))).numpy()[:, 0]
o = dict(src=src, held=held, epochs=epochs, seconds=sec, n_train=int(len(Y)), stretch=[int(a), int(b)], r2_accel=float(r2), pair=rel(f, tp), net=rel(f.sum(1), tp.sum(1)),
         gamma=[float(g[J["size_class"] == c].mean()) for c in (0, 1)])
print(json.dumps(o)); json.dump(o, open(f"{OUT}/res_{src}_{held}_{epochs}.json", "w"))
