# Bake-off prototype

Prototype scorer and reference baselines for
[`../docs/TRACKING_BAKEOFF.md`](../docs/TRACKING_BAKEOFF.md). They produced
the gates and baseline tables in that document. They are a reference to
reproduce, not the sprint's scoring harness, which is workstream E's to write.

Needs NumPy and SciPy. Run from this directory.

```
# trajectories (about 20 s each), from ../mdtrack/
python mdtrack.py --config examples/<case>.toml --seed 101 --out <runs>/<case>_s101

# point level: scorer gate and baseline table for all four cases
python points.py <runs>

# image level: render one case and setting, then detect, link, and score
PYTHONPATH=../src python -m burton_sprint.synth_images <runs>/<case>_s101.npz \
    --out <sweeps> --stride 2 --seed 101 --v_cam <v_cam>
python images.py <sweeps> 40        # threshold 40 for bright, 10 for dim
```

| File | Contents |
|---|---|
| `points.py` | Tier degradation, point-level scorer, reference linker, toy gate |
| `images.py` | Reference detector, matching to truth, image-level scorer |
