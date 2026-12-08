#!/usr/bin/env bash
# Make a model folder for the toy06 model of Blondin et al. (2022), A&A, 668, A163, doi:10.1051/0004-6361/202244134,
# with the classic preset. docs/validation.md gives the source of each value.
#
# Usage: validation/blondin2022_toy06/setup.sh <model folder> [NUM_PACKETS] [timestep_finish]
#
# NUM_PACKETS replaces the value of the preset, and timestep_finish replaces the stop timestep 200 of input-newrun.txt.
# Use both for a short run that tests the scripts.

set -euo pipefail

if [ $# -lt 1 ] || [ $# -gt 3 ]; then
    echo "Usage: $0 <model folder> [NUM_PACKETS] [timestep_finish]" >&2
    exit 1
fi

setupfolder=$(cd "$(dirname "$0")" && pwd)
repopath=$(cd "$setupfolder/../.." && pwd)
num_packets=${2:-}
timestep_finish=${3:-}

if [ -e "$1" ]; then
    echo "[error] $1 exists. Give the path of a new model folder." >&2
    exit 1
fi
mkdir -p "$1"
modelpath=$(cd "$1" && pwd)

# setupfuncs.sh reads atomic_data_release.txt from the current folder, and getatomicdata keeps the archive in tests/
cd "$repopath/tests"
source ./setupfuncs.sh
getatomicdata atomicdata_classic.tar.xz
tar -xf atomicdata_classic.tar.xz --directory "$modelpath"

cd "$modelpath"
ln -s "$repopath" artis
cp "$setupfolder/input-newrun.txt" ./
python3 artis/scripts/validation_blondin2022.py makemodel ./

copypreset artisoptions_classic.h
setoption GRID_TYPE_OVERRIDE 'GridType::CARTESIAN3D'
if [ -n "$num_packets" ]; then
    setoption NUM_PACKETS "$num_packets"
fi

if [ -n "$timestep_finish" ]; then
    # the third line of the file holds timestep_start and timestep_finish
    awk -v finish="$timestep_finish" 'NR == 3 {$2 = sprintf("%03d", finish)} {print}' input-newrun.txt >input-newrun.txt.new
    mv input-newrun.txt.new input-newrun.txt
fi

echo "The model folder $modelpath is ready. Build the programs with validation/blondin2022_toy06/build.sh."
