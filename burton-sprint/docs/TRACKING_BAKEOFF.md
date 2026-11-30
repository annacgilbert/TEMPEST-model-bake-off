# Particle-Tracking Bake-off: Directions

Status: proposed 2026-11-30. Not binding until recorded in
`model-bakeoff/docs/DECISIONS.md`.

## What is tested

The truth comes from `mdtrack/mdtrack.py`, which simulates the particles and
keeps their identities. There are two levels, and an entry may take either or
both:

- **Point level (linking).** You are given unlabelled 3D particle positions,
  frame by frame, and must say which positions belong to the same particle.
- **Image level (detection and linking).** You are given synthetic camera
  sweeps rendered from the same trajectories and must find the particles and
  follow them.

## Ground truth

- Simulator: `mdtrack/mdtrack.py`, unedited. SHA-256
  `0092326647e3b45deefe251ad3c8a98b4621ef20f63abf0b1053e96ef8c8a7b2`.
- Cases: the four shipped input files, unedited: `free_cold`, `free_hot`,
  `tube_poiseuille`, `yukawa_tube` (200 particles, 401 frames, frame interval
  0.25 in reduced units).
- A run is one case and one seed:

  ```
  python mdtrack.py --config examples/<case>.toml --seed <seed> --out <case>_s<seed>
  ```

| Set | Seeds | Who has the truth |
|---|---|---|
| Development | 101, 102, 103 for each case (12 runs) | Everyone |
| Test | 3 per case, each above 10000, chosen by the organizer (12 runs) | Organizer only, until scoring closes |
| Held-out | 3 seeds of one extra configuration that uses only mdtrack's delivered options | Organizer only; the configuration is not announced |

Seeds 0 to 9999 are free for tuning and training data. Do not use seeds above
10000.

## Point level: what the tracker sees

Each run is degraded into four tiers by the code below. This code is the
definition; the organizer runs it and distributes the result.

| Tier | Frame stride | Frames | Noise σ (x, y, z) | Missed | Spurious | Purpose |
|---|---|---|---|---|---|---|
| A | 1 | 401 | 0 | 0 | 0 | Pipeline gate |
| B | 1 | 401 | 0.05, 0.05, 0.10 | 2% | 2% | Easy |
| C | 2 | 201 | same | 2% | 2% | Medium |
| D | 4 | 101 | same | 2% | 2% | Hard |

```python
def degrade(x, stride, sigma, p_miss, p_spur, seed):
    """x: mdtrack positions (n_snap, N, 3). Returns frame, xyz, true_id."""
    rng = np.random.default_rng(seed)
    x = x[::stride]; K, N, _ = x.shape
    fr, pos, tid = [], [], []
    for k in range(K):
        det = rng.random(N) >= p_miss                       # missed detections
        xm = x[k, det] + rng.normal(0, 1, (det.sum(), 3)) * sigma
        ns = rng.poisson(p_spur * N)                        # spurious points,
        src = rng.integers(0, N, ns)                        # each near a real
        xs = x[k, src] + rng.normal(0, 1.0, (ns, 3))        # particle
        P = np.vstack([xm, xs])
        T = np.concatenate([np.flatnonzero(det), -np.ones(ns, int)])
        o = rng.permutation(len(P))                         # shuffle rows
        fr.append(np.full(len(P), k)); pos.append(P[o]); tid.append(T[o])
    return np.concatenate(fr), np.vstack(pos), np.concatenate(tid)
```

`sigma` is the array `[0.05, 0.05, 0.10]` (zeros for tier A). The degradation
seed is the run seed, for every tier.

Files, per run and tier, under the git-ignored `data/samples/tracking_bakeoff/`:

- `obs.npz` (given to trackers): `frame` (M,), `xyz` (M, 3), plus the tier
  settings and the mdtrack parameters without the seed. For held-out runs the
  mdtrack parameters are withheld.
- `truth.npz` (organizer only for test and held-out): `true_id` (M,), with −1
  for a spurious point.

SHA-256 checksums of every file go in `data/manifests/`.

## Point level: what you hand in

For each `obs.npz`:

- `tracks.npz`: `track_id` (M,), one integer per row of `obs.npz`. Rows with
  the same value are one track. −1 means "rejected as spurious". A track may
  hold at most one row per frame.
- `run.json`: method name, code revision, every parameter, random seeds,
  wall-clock seconds, hardware, what training data was used (seeds and number
  of runs), and any failure with the frame at which it happened.

## Point level: score

Definitions, all exact because every row has a known true identity:

- **True link:** two consecutive detections of the same particle, at most 3
  frames apart.
- **Submitted link:** two consecutive rows of one submitted track.
- A submitted link is **correct** if it is a true link. It is **ignored** if
  it joins the same particle across more than 3 frames. Otherwise it is false.
- **Hard link:** a true link between successive frames whose earlier point has
  some other detection in the later frame nearer to it than its true partner.

| Metric | Definition |
|---|---|
| Link F1 (ranking metric) | Harmonic mean of precision (correct / (correct + false)) and recall (correct / true links); 0 if there are no correct links |
| Swaps | Submitted links joining two different particles, or a particle and a spurious point |
| Breaks | True links not submitted |
| Coverage | For each particle, the largest share of its detections held by one submitted track; averaged over particles |
| Hard-link recall | Fraction of hard links submitted |
| Runtime | Wall-clock seconds per run |

Entries are ranked by link F1 averaged over tiers B, C, D and the 12 test
runs. The table also gives every other metric per case and tier, as the mean
and range over the three seeds, and the held-out runs in a separate block.

## Image level

**Images.** `src/burton_sprint/synth_images.py` renders each mdtrack frame as
one sweep: 48 slices of 128 × 256 pixels, 12-bit, camera looking along z. Each
particle is a Gaussian spot integrated over pixels, dimmed by its distance from
the laser sheet, with background, shot noise, and read noise. The camera moves
along x at `v_cam` so the cloud stays in view; particles that stray leave the
field of view and may return. The forward model and coordinate convention are
in the module docstring.

```
python -m burton_sprint.synth_images <case>_s<seed>.npz --out <dir> \
    --stride 2 --seed <seed> --v_cam <v_cam> [--flux 800 --psf_sigma 1.5]
```

| Setting | Options | Sweeps | Size per run |
|---|---|---|---|
| Bright | defaults (flux 4000, spot σ 1.0 px) | 201 | about 280 MB |
| Dim | `--flux 800 --psf_sigma 1.5` | 201 | about 280 MB |

`v_cam` is 0.5 for `free_cold`, `free_hot`, and `yukawa_tube`, and 0.6 for
`tube_poiseuille`. Pixels are 0.1 and slices 0.25 reduced units, the same
ratio as the lab's 0.05 mm pixels and 0.125 mm slices.

Trackers get `frames/` and `meta.json`. `truth.npz` (true positions in pixel
and slice coordinates, identities, and an in-view flag) is the organizer's for
test and held-out runs.

**Hand in** `detections.npz` with `frame`, `x_px`, `y_px`, `z_sl`, and
`track_id`, one row per detection, and the same `run.json` as the point level.

**Matching.** In each sweep, detections are matched one-to-one to the true
in-view particles by minimum total distance, measured in pixels with z
multiplied by 2.5, and no match beyond 3 pixels. A matched detection takes the
particle's identity; an unmatched one is spurious.

**Score.** The point-level metrics, with a true link defined as two
consecutive in-view appearances of a particle at most 3 sweeps apart, whether
or not they were detected. A missed detection therefore costs recall. A
submitted link that joins the same particle across appearances that were all
undetected is ignored, not false. In addition:

| Metric | Definition |
|---|---|
| Detection recall and precision | Matched / true in view, and matched / submitted |
| Position error | RMS of matched error in x and y (pixels) and z (slices), separately |
| Sub-pixel bias | Histogram of the fractional part of submitted x, y, and z; flat is unbiased |

Image-level entries are ranked by link F1 averaged over both settings and the
12 test runs.

**Gate.** `tests/test_synth_images.py` passes: a noise-free spot's centroid
and total counts, the sheet profile between two slices, the coordinate
convention, and the noise statistics each reproduce their exact values.

**Reference baseline.** Detector: smooth, 3D local maxima above a threshold,
centroid in a 7 × 7 × 3 window. Linker: the point-level reference linker
(frame-to-frame assignment, distance cutoff, no memory), applied to the
detections. Development seed 101, 201 sweeps per run.

| Case | Setting | In view, first to last sweep | Detection recall | Detection precision | RMS x, y (px) | RMS z (slices) | Link F1 | Swaps | Breaks | Coverage |
|---|---|---|---|---|---|---|---|---|---|---|
| free_cold | Bright | 200 to 177 | 1.000 | 0.999 | 0.070, 0.072 | 0.144 | 0.999 | 41 | 12 | 0.966 |
| free_cold | Dim | 200 to 177 | 0.977 | 0.892 | 0.333, 0.335 | 0.226 | 0.952 | 336 | 3032 | 0.422 |
| free_hot | Bright | 200 to 11 | 1.000 | 0.989 | 0.073, 0.086 | 0.145 | 0.984 | 305 | 150 | 0.743 |
| free_hot | Dim | 200 to 11 | 0.976 | 0.769 | 0.333, 0.342 | 0.227 | 0.908 | 1319 | 1354 | 0.497 |
| tube_poiseuille | Bright | 200 to 99 | 1.000 | 0.994 | 0.086, 0.070 | 0.143 | 0.986 | 547 | 324 | 0.793 |
| tube_poiseuille | Dim | 200 to 99 | 0.977 | 0.873 | 0.342, 0.332 | 0.225 | 0.907 | 2670 | 3148 | 0.324 |
| yukawa_tube | Bright | 200 to 61 | 1.000 | 0.991 | 0.094, 0.070 | 0.144 | 0.993 | 203 | 57 | 0.874 |
| yukawa_tube | Dim | 200 to 61 | 0.973 | 0.799 | 0.354, 0.336 | 0.226 | 0.948 | 727 | 1104 | 0.617 |

These numbers are optimistic for this method in two ways. The detection
thresholds (40 counts bright, 10 dim) were picked on `tube_poiseuille` seed
101, and the linker's cutoff was picked per file as the best of 0.5, 0.75,
1.0, 1.5, 2.5 on that same file.

The detector's z estimates pile up at slice centres: 57% of bright and 69 to
72% of dim detections fall in the central fifth of a slice, against 20% for an
unbiased estimate. In x and y the figures are 24% bright and 34 to 37% dim.

## Rules

1. Tune and train on development data and seeds 0 to 9999 only.
2. One frozen configuration per method for all test and held-out files. The
   method may adapt automatically to what is in `obs.npz`; no per-file hand
   tuning.
3. One scored test submission per method. Any rerun is recorded with its
   reason.
4. Learned linkers report their training budget (runs and compute) so entries
   can be compared at matched budgets.
5. A run that fails or does not finish stays in the table as a failure.
6. Tables are printed from saved JSON metrics and state the code revision.

## Gates (before any score is quoted)

1. `python check.py` in `mdtrack/` prints `11/11 checks passed`, and the
   SHA-256 of `mdtrack.py` matches.
2. The degraded development files for seed 101 have M = 80200, 80337, 40315,
   20280 rows in tiers A to D, and the hard-link fractions in the table below.
3. The scorer reproduces these toy results. Two particles P and Q are each
   detected in frames 0 to 3 (8 rows, 6 true links):

   | Submission | Precision | Recall | F1 | Swaps | Breaks | Coverage |
   |---|---|---|---|---|---|---|
   | The truth | 1 | 1 | 1 | 0 | 0 | 1 |
   | P and Q exchanged from frame 2 on | 0.667 | 0.667 | 0.667 | 2 | 2 | 0.5 |
   | Every row its own track | 0 | 0 | 0 | 0 | 6 | 0.25 |
   | P's frame-2 row rejected, the rest correct | 0.8 | 0.667 | 0.727 | 0 | 2 | 0.875 |
   | Truth, plus a spurious frame-4 point added to P | 0.857 | 1 | 0.923 | 1 | 0 | 1 |

4. Each entry scores link F1 ≥ 0.999 on tier A. An entry that does not is
   reported as a pipeline failure, with its other scores.

## Reference baseline

Frame-to-frame assignment (Hungarian, squared distance, a distance cutoff, no
memory across missed frames), on development seed 101. The cutoff was picked
per file as the best of 0.5, 0.75, 1.0, 1.5, 2.5 on that same file, so these
numbers are optimistic for this method. Tier A scored 1.000 on all four cases.

| Case | Tier | Hard-link fraction | Link F1 | Swaps | Breaks | Coverage | Hard-link recall |
|---|---|---|---|---|---|---|---|
| free_cold | B | 0.003 | 0.985 | 361 | 1936 | 0.295 | 0.21 |
| free_cold | C | 0.060 | 0.931 | 2230 | 3120 | 0.226 | 0.69 |
| free_cold | D | 0.379 | 0.827 | 3482 | 3324 | 0.250 | 0.72 |
| free_hot | B | 0.002 | 0.988 | 220 | 1703 | 0.317 | 0.54 |
| free_hot | C | 0.047 | 0.958 | 1415 | 1829 | 0.399 | 0.77 |
| free_hot | D | 0.191 | 0.841 | 2670 | 3455 | 0.313 | 0.48 |
| tube_poiseuille | B | 0.008 | 0.983 | 653 | 1988 | 0.287 | 0.74 |
| tube_poiseuille | C | 0.155 | 0.909 | 3328 | 3742 | 0.247 | 0.75 |
| tube_poiseuille | D | 0.497 | 0.640 | 7004 | 7099 | 0.149 | 0.45 |
| yukawa_tube | B | 0.001 | 0.989 | 100 | 1591 | 0.329 | 0.16 |
| yukawa_tube | C | 0.010 | 0.981 | 300 | 1155 | 0.440 | 0.43 |
| yukawa_tube | D | 0.110 | 0.909 | 1659 | 1903 | 0.386 | 0.63 |

Produced 2026-11-30 with Python 3.13.0, NumPy 2.4.4, SciPy 1.17.1, by
`bakeoff_prototype/points.py`; the image-level table above is from
`bakeoff_prototype/images.py`. These are prototypes. The scoring harness,
which must reproduce both tables, is workstream E's to write.

## Limits

- **The camera is not calibrated to the lab.** The spot width, brightness,
  and noise are round numbers, not fits to the lab's frames. That calibration
  is workstream B's, and until it is done the image level says how trackers
  compare, not how they will do on the lab's data.
- **No motion during a sweep.** All slices of a sweep show the same instant.
  A real sweep takes time, so a moving particle is sheared in z.
- **Not the lab's regime.** The cases are in reduced units with 200 particles,
  against 9 to 18 trapped particles in the lab's runs. The z noise is twice
  the x and y noise, as in the lab's stated resolution, but nothing else is
  calibrated to the lab.
- **Simple point-level measurement model.** Every particle is in view; tracks
  begin and end only through missed detections. Noise is Gaussian and
  independent between frames. The image level has a finite field of view.
