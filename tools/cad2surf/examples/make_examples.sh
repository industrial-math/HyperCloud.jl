#!/usr/bin/env bash
# Regenerates the example parts and meshes (from tools/cad2surf: bash examples/make_examples.sh).
# Committed: the part scripts, the STEP files, the 2-D sections and the coarse 3-D channel; the finer 3-D meshes and
# the previews are written here too but are gitignored (examples/.gitignore).
set -euo pipefail
cd "$(dirname "$0")/.."
run() { uv run --quiet "$@"; }
run python examples/cylinder_channel.py
run python examples/vessel.py
# 2-D sections (plane z = 0): the rectangle with the circular hole, the vessel's profile
run cad2surf examples/cylinder_channel.step examples/cylinder_channel_2d.msh --h 0.02 --section z=0 --preview examples/cylinder_channel_2d.png
run cad2surf examples/vessel.step examples/vessel_2d.msh --h 0.02 --section z=0 --preview examples/vessel_2d.png
# 3-D surfaces: the channel coarse (committed) and at h = 0.05; the vessel at h = 0.05 (knuckle radius 0.15 = 3 h)
run cad2surf examples/cylinder_channel.step examples/cylinder_channel.msh --h 0.1 --digits 8 --preview examples/cylinder_channel.png
run cad2surf examples/cylinder_channel.step examples/cylinder_channel_h0.05.msh --h 0.05
run cad2surf examples/vessel.step examples/vessel_h0.05.msh --h 0.05 --preview examples/vessel.png
