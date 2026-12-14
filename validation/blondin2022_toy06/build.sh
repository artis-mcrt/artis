#!/usr/bin/env bash
# Build sn3d and exspec with the artisoptions.h of a model folder, and copy them into that folder.
#
# Usage: validation/blondin2022_toy06/build.sh <model folder> [make options]
#
# The make options go to make unchanged, e.g. OPENMP=ON or FASTMATH=OFF. Your own artisoptions.h of the repository
# comes back after the build.

set -euo pipefail

if [ $# -lt 1 ]; then
    echo "Usage: $0 <model folder> [make options]" >&2
    exit 1
fi

repopath=$(cd "$(dirname "$0")/../.." && pwd)
modelpath=$(cd "$1" && pwd)
shift

if [ ! -f "$modelpath/artisoptions.h" ]; then
    echo "[error] $modelpath has no artisoptions.h. Make the model folder with setup.sh first." >&2
    exit 1
fi

cd "$repopath"
saved_options=artisoptions.h.saved_by_validation_build
if [ -L "$saved_options" ] || [ -e "$saved_options" ]; then
    echo "[error] $saved_options exists. Another build runs now, or an earlier build did not restore it. If no build runs, rename it to artisoptions.h." >&2
    exit 1
fi
if [ -L artisoptions.h ] || [ -e artisoptions.h ]; then
    mv artisoptions.h "$saved_options"
    trap 'mv -f "$saved_options" artisoptions.h' EXIT
else
    trap 'rm -f artisoptions.h' EXIT
fi
ln -s "$modelpath/artisoptions.h" artisoptions.h
make --jobs="$(getconf _NPROCESSORS_ONLN)" "$@" sn3d exspec
cp -L sn3d exspec "$modelpath/"
echo "The model folder $modelpath has sn3d and exspec."
