#!/usr/bin/env bash

# A job script sources this file, and a sourced file sees the arguments of the job script.
if [ "${BASH_SOURCE:-$0}" = "$0" ] && [ $# -gt 0 ]; then
  echo "Usage: artis/scripts/exspec-after.sh with no argument, in the model folder. After the last timestep, the script removes the restart files and compresses the output files." >&2
  exit 1
fi

# only change the model folder if sn3d finished cleanly after the last timestep of the model. A run that
# stopped at an earlier timestep_finish needs its restart files to continue.
if grep -qs "No need for restart" output_0-0.txt && grep -qs "sn3d finished" output_0-0.txt; then
  rm -f packets_*.tmp gridsave_*.tmp vspecpol_*.tmp vpkt_grid_*.tmp vpackets_*.tmp

  # join 3D direction files, if they exist
  if ! python3 ./artis/scripts/mergeangleres.py; then
    echo "ERROR: mergeangleres.py stopped with an error. A merged file of the direction bins can be missing or can be an old file." >&2
    echo "Correct the cause. Then run 'python3 artis/scripts/mergeangleres.py' again in the model folder." >&2
  fi

  # remove empty directories, but keep the artis folder
  find . -maxdepth 1 -type d -empty ! -name artis -delete

  # One zstd process compresses its files one after the other. At level 13, -T0 divides a file
  # into jobs of 16 MiB, so a packet file of 44 MiB uses a maximum of three cores. xargs therefore
  # starts one zstd for each file, and runs one zstd on each CPU of the job. Without -n1, xargs
  # gives all the file names to one zstd. -T1 keeps the memory of each zstd small and gives the
  # same output as -T0.
  ncpus=$(nproc)

  # 3D kilonova model.txt and abundances.txt can be huge, so compress txt files
  # do maxdepth 1 first in case Slurm stops the job while zstd compresses the model folder
  echo "$(LC_ALL=C date): zstd compresses the .txt files of the model folder"
  find . -maxdepth 1 -name '*.txt' ! -name "output_0-0.txt" -size +200k -print0 | sort -z | xargs -r0 -n1 -P"$ncpus" zstd -T1 -13 -v --rm -f
  echo "$(LC_ALL=C date): zstd compresses the .out files of the model folder"
  find . -maxdepth 1 -name '*.out' ! -name "slurm-*.out" -size +200k -print0 | sort -z | xargs -r0 -n1 -P"$ncpus" zstd -T1 -13 -v --rm -f

  echo "$(LC_ALL=C date): zstd compresses the packet files"
  find packets/ -name 'packets*.out' -size +200k -print0 | sort -z | xargs -r0 -n1 -P"$ncpus" zstd -T1 -13 -v --rm -f

  # the artis folder holds the code and the data files of the code, so do not change them
  echo "$(LC_ALL=C date): zstd compresses the .txt files of the subfolders"
  find . -path ./artis -prune -o -name '*.txt' ! -name "output_0-0.txt" -size +200k -print0 | sort -z | xargs -r0 -n1 -P"$ncpus" zstd -T1 -13 -v --rm -f
  echo "$(LC_ALL=C date): zstd compresses the .out files of the subfolders"
  find . -path ./artis -prune -o -name '*.out' ! -name "slurm-*.out" -size +200k -print0 | sort -z | xargs -r0 -n1 -P"$ncpus" zstd -T1 -13 -v --rm -f

  echo "$(LC_ALL=C date): tar_rm_logs.sh archives the log files"
  ./artis/scripts/tar_rm_logs.sh

  echo "$(LC_ALL=C date): artistools makes the parquet caches of the output files"
  export PATH="$(pwd)/../uv/bin:$PATH"
  export PATH="$HOME/.local/bin/:$PATH"
  if ! command -v uv >/dev/null 2>&1
  then
    # curl -LsSf https://astral.sh/uv/install.sh | sh
    # cosma disallows curl, so install uv with pip
    python3 -m ensurepip --upgrade
    python3 -m pip install --upgrade uv --target "$(pwd)/../uv"
  fi
  uv tool install -U artistools@latest

  # the caches of the input model, the line list, the estimators, the packets, and the virtual packets
  uvx artistools cache make . || true

else
  echo "sn3d did not finish cleanly after the last timestep of the model, so exspec-after.sh changes no file"
fi
