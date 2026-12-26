#!/usr/bin/env bash
# Write the checksums of the output files in the model folder. The optional argument $1 selects a job folder.

set -eo pipefail
export LC_ALL=C
shopt -s nullglob

# The tests require ZSTD=ON. A reader can select a plain copy before the compressed file.
# Slurm can write its log in the model folder.
for plainfile in *.out job_from_ts*/*.out packets/*.out vpackets/*.out vspecpol/*.out vpkt_grid/*.out \
    speclc_angle_res/*.out; do
    if [[ $plainfile == slurm-*.out ]]; then
        continue
    fi
    echo "[error] The output file $plainfile is plain. The test requires zstd compression." >&2
    exit 1
done

# The comparison with a simulation in one job checks the job folders separately.
# Use the plain names and the checksums of the decompressed files.
jobfiles=()
if [ "$#" -gt 0 ]; then
    jobfiles=("$1"/*.out.zst)
fi
for zstfile in *.out.zst "${jobfiles[@]}" packets/*.out.zst vpackets/*.out.zst vspecpol/*.out.zst \
    vpkt_grid/*.out.zst speclc_angle_res/*.zst; do
    zstdcat "$zstfile" | md5sum | sed "s|  -$|  ${zstfile%.zst}|"
done
