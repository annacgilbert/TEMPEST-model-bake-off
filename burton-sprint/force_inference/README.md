# Force inference check

A first test of Algorithm 1 (weak-form regression) from the force-inference note
(`force_inference.pdf`, posted in #ai_sprint on 2026-12-16), run on 2026-12-29.
It asks how well the sideways pair forces can be recovered on simulated data
where the forces are known, and whether the tracker used makes a difference.

## Data

The eight simulated 15-particle runs (1001 to 1008, 3 s each) in
`github.com/JunlinYuan/tempest-ai-sprint-share`, commit `1ec5086`. They are not
copied here. Clone that repository and pass its `data/` folder to the scripts.

- True positions and forces: `traj.npz`.
- `ours/kinematics.npz`: the sprint tool's tracks.
- `lab/kinematics.npz`: Junlin's rerun of the original lab pipeline. Tracks from
  Zhicheng's corrected code are not in that repository.
- Zhicheng's own tracks of the same eight runs: `tracks_for_tempest.zip`, posted
  in #ai_sprint on 2026-12-16. Not copied here. Three sets: `asis` (the lab
  pipeline unchanged), `fixed` (link predictor corrected for TrackPy 0.6),
  `fixed_dz5` (predictor corrected and a locate size of 5 slices in z, chosen
  on run 1001). They are CSV tracks; each was converted to `kinematics.npz` with
  the commands in Junlin's README (`to_tracks.py`, `trim_window.py`,
  `track --only kinematics`). The same commands applied to that repository's
  `run_1001/lab/joined.csv` reproduce its `lab/kinematics.npz` to rounding error.

## Commands

```
python3 check_truth_files.py <data_dir>                        # a few seconds
python3 force_check.py <data_dir> results/force_check.json     # about 2 to 3 min
python3 force_check.py <data_dir> results/force_check_with_zhicheng.json <extra_tracks_dir>   # about 4 min
```

`<extra_tracks_dir>` holds the converted sets as
`zhicheng_<set>/run_<r>/kinematics.npz`. The rows shared by the two result files
are identical.

Both need Python 3 and NumPy only. Nothing is random.

## What is fitted and how it is scored

The sideways force on each particle is a per-class linear field (constant, trap,
rotation), drag, and a sum of pair forces. Three pair bases are compared:

- **radial**: a reciprocal central force, any function of 3D distance along the
  line of centres, per unordered class pair (51 columns). No wake, no height
  dependence. It stands in for the assumption made by the sprint tool's own
  force fit (`forces.py`: one radial curve, equal and opposite); it is not that
  code, and it is more flexible, since each class pair gets its own curve.
- **tensor**: hat functions in sideways separation and in height difference,
  times a linear term in mean height (864 columns).
- **charges**: screened point charges. Each particle carries a charge and a
  softened wake charge below it, on generic grids of screening length (0.25 to
  4 mm) and wake offset (0.15, 0.3 mm), with charge linear in height
  (144 columns).

Scoring is leave-one-run-out. The fitted law is evaluated at the true positions
of the held-out run and compared with the simulator's instantaneous forces. The
ridge penalty is chosen on one of the training runs.

## Results (relative rms error, mean ± standard error over 8 held-out runs)

| Fit | Pair force, tensor | Pair force, charges | Net force on cloud, charges |
|---|---|---|---|
| Basis fitted directly to true forces | 0.097 ± 0.012 | 0.025 ± 0.002 | 0.141 ± 0.012 |
| Weak form, true positions | 0.441 ± 0.098 | 0.065 ± 0.004 | 0.580 ± 0.030 |
| Weak form, tool tracks | 0.451 ± 0.098 | 0.067 ± 0.003 | 0.589 ± 0.032 |
| Weak form, original lab pipeline tracks | 0.507 ± 0.061 | 0.174 ± 0.009 | 1.292 ± 0.092 |
| Smoothed accelerations, tool tracks | 0.519 ± 0.017 | 0.499 ± 0.016 | 0.762 ± 0.015 |
| Smoothed accelerations, lab pipeline tracks | 0.509 ± 0.016 | 0.497 ± 0.015 | 0.819 ± 0.018 |
| Weak form, true positions smoothed by me | 73 ± 60 (failed) | 0.240 ± 0.011 | 1.062 ± 0.051 |

The net force on the cloud is the sum of the pair forces over all particles. It
is non-zero only because of the non-reciprocal wake.

Paired differences in pair-force error, charges basis: lab pipeline minus tool
+0.107 ± 0.010 (8 of 8 runs); tool minus true positions +0.002 ± 0.001.

### What assuming reciprocal forces costs (run on 2026-12-29)

Weak form unless stated. "Equation misfit" is the held-out misfit of the fitted
equations. It uses no true forces, so it can be computed on real data, but it
includes the thermal noise.

| Fit | Pair force, radial | Pair force, charges | Equation misfit, radial minus charges |
|---|---|---|---|
| Direct fit to true forces | 0.186 ± 0.007 | 0.025 ± 0.002 | |
| True positions | 0.199 ± 0.007 | 0.065 ± 0.004 | +0.014 ± 0.001 (8 of 8 runs) |
| Tool tracks | 0.212 ± 0.013 | 0.067 ± 0.003 | +0.015 ± 0.001 (8 of 8) |
| Lab pipeline, Junlin's rerun | 0.214 ± 0.009 | 0.174 ± 0.009 | +0.004 ± 0.006 (6 of 8) |
| Lab pipeline, predictor fixed | 0.218 ± 0.009 | 0.126 ± 0.010 | +0.016 ± 0.003 (8 of 8) |

A reciprocal law gives zero net force on the cloud by construction, so its
net-force error is exactly 1. The charges basis differs from the radial one in
both the wake and the height-dependent charge; these runs do not separate the
two. The ridge penalty is chosen with true forces of a training run, so on real
data that step needs replacing too.

### With Zhicheng's corrected lab-pipeline tracks (run on 2026-12-29)

Weak form, from `results/force_check_with_zhicheng.json`:

| Tracks | Pair force, tensor | Pair force, charges | Net force on cloud, charges | Runs with mixed-identity tracks |
|---|---|---|---|---|
| Tool | 0.451 ± 0.098 | 0.067 ± 0.003 | 0.589 ± 0.032 | 0 of 8 |
| Lab pipeline, Junlin's rerun | 0.507 ± 0.061 | 0.174 ± 0.009 | 1.292 ± 0.092 | 7 of 8 |
| Lab pipeline, Zhicheng as-is | 0.461 ± 0.054 | 0.175 ± 0.007 | 1.267 ± 0.078 | 8 of 8 |
| Lab pipeline, predictor fixed | 0.347 ± 0.043 | 0.126 ± 0.010 | 0.930 ± 0.040 | 4 of 8 |
| Lab pipeline, predictor fixed, z size 5 | 0.390 ± 0.046 | 0.129 ± 0.008 | 0.957 ± 0.046 | 5 of 8 |

Paired differences in pair-force error, charges basis: predictor fixed minus
as-is −0.049 ± 0.008 (lower in 8 of 8 runs); predictor fixed minus tool
+0.058 ± 0.010 (higher in 8 of 8); z size 5 minus z size 3, both fixed,
+0.003 ± 0.005 (4 of 8). With the tensor basis the differences between track
sets are within their standard errors, except predictor fixed minus Junlin's
rerun (−0.160 ± 0.046, lower in 8 of 8). The smoothed-acceleration regression
stays at 0.50 for every track set.

A track counts as mixed-identity when more than 2% of its samples are nearest to
a different true particle than the one it mostly follows.

Drag is not recovered in any fit (about 0.01 and 0.12 per second against true
values 0.714 and 1.142).

## Truth-file check

`results/check_truth_files.txt`. The forces in `case_truth.npz` are means over
the preceding 5 ms sweep, while its positions are instantaneous; the two differ
by about 30% if used together. `traj.npz` forces agree with the simulator's
formula to 2%.

## Limits

- The charges basis is the same family as the simulator's force law (screened
  charge plus wake charge). Its grids are not the simulator's values, but real
  forces need not be in this family.
- The wake softening length was picked from direct fits to true forces on all
  eight runs.
- The tool was developed on these eight runs.
- Each track's size class and mass are taken from the truth.
- Track positions are the repository's smoothed positions (0.08 s quadratic fit).
- Two rows are unexplained: the fit to true positions that I smoothed myself,
  and the 50% error of the smoothed-acceleration regression in both bases.
- Not done: the lab's published real tracks, Algorithms 2 and 3. The lab's own
  force program and more simulated data are in the next section.

## New simulated videos and the lab's force program (run on 2026-12-29)

Junlin's tracker, with its published settings frozen (`setups/proposed/run_1001.toml`),
was run on 22 newly simulated videos that nobody had tuned on. The pass marks in
`new_videos/PASS_MARKS.txt` were written before any of them was scored. Two force
methods were then run on the resulting tracks. The lab's tracker was not used.

Conditions: normal; half the spot brightness (dim); sideways trap 3 times
stiffer (crowded); sideways trap 0.4 times as stiff (spread out). Seeds and
lengths are in `new_videos/jobs.txt`.

### Commands

Needs `uv` and a clone of `JunlinYuan/tempest-ai-sprint-share` at `1ec5086`, with
`burton-sprint/mdtrack/mdtrack.py` copied into `code/src/tempest_track/_vendor/`
as its README says. Use absolute paths.

```
cd new_videos
bash make_setups.sh <junlin_repo> <out_dir>
xargs -P 9 -L 1 bash run_one.sh <junlin_repo> <out_dir> < jobs.txt     # 3.5 min per 3 s video on one core
python3 score_new.py <out_dir> ../results/new_videos/score_new.json    # tracking and weak-form forces
python3 weak_same_data.py <out_dir> ../results/new_videos/weak_same_data.json
<python> nn_forces.py <lab_code> <out_dir> <result_dir> <tool|truth> <held-out run> 370    # 31 min at most, 14 at a time
python3 summarize_nn.py ../results/new_videos                          # prints the network table
```

`<lab_code>` is a clone of `wyu54/many-body-force-infer` at `b067cca`, used
unmodified and not copied here. `<python>` was Python 3.11 with tensorflow
2.15.1, keras 2.15.0, numpy 1.26.4, pandas 3.0.6. The network results do not
repeat exactly even with the seeds set: two 12-epoch runs of the same case gave
pair errors 0.139 and 0.137. The other results do repeat.

### Tracking (mean ± standard error over videos)

| Condition | Videos | Height error (µm) | Wrong links per video | Broken links per video | Acceleration error (m/s²) |
|---|---|---|---|---|---|
| Pass mark, normal 3 s only | | 4.3 | 0.5 | 0.5 | 0.015 |
| Normal, 3 s | 8 | 3.86 ± 0.06 | 0 | 0 | 0.0118 ± 0.0004 |
| Normal, 10 s | 2 | 3.76 ± 0.05 | 1.5 ± 1.5 | 0 | 0.0107 ± 0.0005 |
| Dim | 4 | 4.82 ± 0.03 | 0.75 ± 0.48 | 0.75 ± 0.48 | 0.0114 ± 0.0003 |
| Crowded | 4 | 4.28 ± 0.08 | 0 | 0.50 ± 0.50 | 0.0138 ± 0.0003 |
| Spread out | 4 | 3.71 ± 0.05 | 0.75 ± 0.48 | 4.0 ± 1.8 | 0.0101 ± 0.0004 |

The normal 3 s videos met all four tracking marks and the force mark below. In
the spread-out videos particles leave the view, and the 15 particles become 36
to 44 tracks.

### Weak-form pair force, charges basis, all data

| Condition | Tool tracks | True positions | Tool minus true, paired |
|---|---|---|---|
| Normal, 3 s | 0.062 ± 0.005 | 0.057 ± 0.005 | +0.005 ± 0.001 (mark: 0.01) |
| Dim | 0.100 ± 0.032 | 0.092 ± 0.030 | +0.008 ± 0.003 |
| Crowded | 0.055 ± 0.003 | 0.050 ± 0.002 | +0.005 ± 0.003 |
| Spread out | 0.143 ± 0.022 | 0.140 ± 0.024 | +0.003 ± 0.003 |

Fits train on 7 videos in the normal condition and on 3 in the others, so their
errors are not directly comparable. The two 10 s videos are too few for this.

### Weak form and the lab's network on the same data

Normal 3 s videos, longest stretch of each with all 15 particles tracked, train
on 7 and test on the 8th. Errors are against true forces at true positions.

| Method | Pair force, tool tracks | Pair force, true positions | Net force on cloud, tool tracks |
|---|---|---|---|
| Weak form, charges | 0.067 ± 0.006 | 0.065 ± 0.006 | 0.451 ± 0.025 |
| Lab's network | 0.142 ± 0.007 | 0.141 ± 0.010 | 1.575 ± 0.110 |
| Weak form, radial (reciprocal) | 0.181 ± 0.010 | 0.180 ± 0.009 | 1 by construction |

On tool tracks the network's pair error is higher than the charges basis by
0.074 ± 0.006 (8 of 8 videos) and lower than the radial one by 0.040 ± 0.009
(7 of 8). Its held-out acceleration R² is 0.885 ± 0.004, so a good acceleration
score does not by itself show that the forces are right. Its drag has the wrong
sign (about −0.07 and −0.06 per second; true 0.714 and 1.142).

### Limits of this test

- The videos come from the simulator the tool was built with. Real video is
  untested, and the simulator uses the lab's own published force rule.
- The weak form had advantages: its charges basis resembles the simulator's
  force law, it was given true sizes and masses, and its ridge penalty was
  chosen with the true forces of a training video. The network infers size from
  mean height; true mass is used only to convert its output to forces.
- The network was trained on short separate videos, where the lab trains on
  blocks of one long recording. Each case was trained once.
- The sprint tool's own built-in force fit has not been scored; the radial basis
  only stands in for it.
