#!/usr/bin/env bash
# Make a model folder for a new simulation.
# The folder gets the ARTIS source in the subfolder artis, and an input.toml from scripts/input-template.toml.
# A source from before December 2026 reads input.txt, so the folder then gets that file from input-template.txt.
# A folder that has an input.txt of such a source gets no input.toml, because that file must come from the input.txt.

set -euo pipefail

symlink_source=false
if [ "${1:-}" = "--symlink" ]; then
    symlink_source=true
    shift
fi

if [ $# -ne 1 ] || [ "${1#-}" != "$1" ]; then
    echo "Usage: $0 [--symlink] <model folder>" >&2
    echo "  The script clones the branch release of ARTIS into <model folder>/artis." >&2
    echo "  With --symlink, it makes a symlink to this copy of the source instead." >&2
    exit 1
fi

model_folder=$1
artis_source=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd -P)

if [ -e "$model_folder/artis" ] || [ -L "$model_folder/artis" ]; then
    echo "$0: '$model_folder/artis' exists, so the script changes nothing." >&2
    exit 1
fi

mkdir -p "$model_folder"

model_folder_absolute=$(cd "$model_folder" && pwd -P)
if [ "$model_folder_absolute" = "$artis_source" ]; then
    echo "$0: '$model_folder' is the folder of the ARTIS source, so the script changes nothing." >&2
    exit 1
fi

if $symlink_source; then
    ln -s "$artis_source" "$model_folder/artis"
else
    # git runs in the source folder, so that a relative URL of origin gives the same repository as there
    git -C "$artis_source" clone --branch release "$(git -C "$artis_source" remote get-url origin)" "$model_folder_absolute/artis"
fi

input_suffix=toml
if [ ! -e "$model_folder/artis/scripts/input-template.toml" ]; then
    input_suffix=txt
fi
input_step="  3. In '$model_folder/input.$input_suffix', set the timesteps, the times, and the LTE and grey timesteps for your model."
if [ -e "$model_folder/input.$input_suffix" ] || [ -L "$model_folder/input.$input_suffix" ]; then
    echo "The script keeps the input.$input_suffix of '$model_folder'."
elif [ "$input_suffix" = toml ] && { [ -e "$model_folder/input.txt" ] || [ -e "$model_folder/input.txt.zst" ] || [ -e "$model_folder/input-newrun.txt" ]; }; then
    # a template input.toml beside these files hides them from sn3d, which then runs with the values of the template
    input_step="  3. '$model_folder' has an input.txt or an input-newrun.txt, and this version of sn3d reads only input.toml.
     Convert the files:
       cd '$model_folder' && artis/scripts/convert_input_txt.py"
else
    cp "$model_folder/artis/scripts/input-template.$input_suffix" "$model_folder/input.$input_suffix"
fi

if [ -e "$model_folder/artis/artisoptions.h" ] || [ -L "$model_folder/artis/artisoptions.h" ]; then
    build_step="  1. The source already has an artisoptions.h. Build with these options:
       cd '$model_folder/artis' && make"
else
    build_step="  1. Select a preset and build, e.g. with the classic preset:
       cd '$model_folder/artis' && ln -s artisoptions_classic.h artisoptions.h && make"
fi

cat << EOF

The model folder '$model_folder' is ready. The next steps:
$build_step
  2. Put model.txt, abundances.txt (only for a model.txt of format version 1), and an atomic database into
     '$model_folder'.
$input_step
EOF
