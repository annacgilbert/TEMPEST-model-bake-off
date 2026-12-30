#!/bin/bash
# run_one.sh <junlin_repo> <out_dir> <condition> <seed> <sweeps>     (both folders as absolute paths)
# Simulate, render, track and score one new video with the tool's published settings. Run make_setups.sh first.
set -u; unset PYTHONPATH PYTHONHOME
NS=$2; C=$3; S=$4; K=$5
cd "$1/code" || exit 1
D=$NS/$C/run_$S; mkdir -p $D/track; T="uv run --frozen --no-dev"; cfg=setups/proposed/run_1001.toml
L=$((K-1)); E=$((K-2)); src=$NS/src_$C.toml; w=$D/track
{ $T -m tempest_track simulate --setup $src --sweeps $K --seed $S --out $D/traj.npz &&
  $T -m tempest_track render --setup $src --traj $D/traj.npz --out $D/case --seed $S --brightness-mode matched &&
  $T -m tempest_track track --method tool --workers 1 --setup $cfg --input $D/case/manifest.json --out $w/full &&
  $T tools/tracks_to_csv.py $w/full/tracks.npz $w/pieces.csv &&
  { $T tools/join_adapter.py $w/pieces.csv $w/joined.csv $w/join.json --n 15 --first-sweep 0 --last-sweep $L || test $? = 3; } &&
  $T tools/join_tracks.py $w/full/tracks.npz $w/join.json $w/common && cp $w/full/positions.npz $w/common/ &&
  $T tools/trim_window.py tracks $w/common/tracks.npz 0 $E && $T tools/trim_window.py positions $w/common/positions.npz 0 $E &&
  $T -m tempest_track track --only kinematics --setup $cfg --input $w/common/tracks.npz --out $w/common &&
  { $T -m tempest_track score --test --setup $D/case/setup.toml --input $w/common --truth $D/case_truth.npz --out $w/score.json || true; }
} > $D/log.txt 2>&1
test -f $w/score_diagnostics.json && echo "done $C $S" || echo "FAILED $C $S"
