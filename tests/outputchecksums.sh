#!/usr/bin/env bash
# Write the checksums of the output files of the current folder, which must be a model folder. The optional argument $1
# is a job folder whose output files the list must also hold.
# The checksums are of the decompressed content under the plain name, in the output format of md5sum.

set -eo pipefail
shopt -s nullglob

jobfolder_files=()
if [ $# -gt 0 ]; then
    jobfolder_files=("$1"/*.out.zst)
fi

for zstfile in *.out.zst "${jobfolder_files[@]}" packets/*.out.zst vpackets/*.out.zst vspecpol/*.out.zst \
    vpkt_grid/*.out.zst speclc_angle_res/*.zst; do
    zstdcat "$zstfile" | md5sum | sed "s|  -$|  ${zstfile%.zst}|"
done
