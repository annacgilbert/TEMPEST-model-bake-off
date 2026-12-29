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

## Commands

```
python3 check_truth_files.py <data_dir>                        # a few seconds
python3 force_check.py <data_dir> results/force_check.json     # about 90 s
```

Both need Python 3 and NumPy only. Nothing is random.

## What is fitted and how it is scored

The sideways force on each particle is a per-class linear field (constant, trap,
rotation), drag, and a sum of pair forces. Two pair bases are compared:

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
- Not done: the lab's published real tracks, the lab's own force program, more
  simulated data, Algorithms 2 and 3.
