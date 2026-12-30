#!/bin/bash
# make_setups.sh <junlin_repo> <out_dir>: the simulator setups. Each harder one changes a single number in the published setup.
set -eu; P="$1/data/run_1001/case_source.toml"; mkdir -p "$2"; cp "$P" "$2/src_nominal.toml"
sed 's/^value = 889.9499$/value = 444.97495/' "$P" > "$2/src_dim.toml"                                                       # spot brightness x 0.5
sed 's/^k_xy_n_m = 3.4822473426928867e-10$/k_xy_n_m = 1.0446742028078660e-09/' "$P" > "$2/src_crowded.toml"                  # sideways trap x 3
sed 's/^k_xy_n_m = 3.4822473426928867e-10$/k_xy_n_m = 1.3928989370771547e-10/' "$P" > "$2/src_wide.toml"                     # sideways trap x 0.4
for c in dim crowded wide; do ! cmp -s "$P" "$2/src_$c.toml" || { echo "$c: setup unchanged"; exit 1; }; done
