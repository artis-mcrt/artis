# Bundled scripts

The `scripts` folder holds the job scripts of the clusters that we use and some helper tools.

## The job scripts

- `artis-<cluster>.sh`: the Slurm job scripts of `sn3d`. On Leonardo and Virgo, `artis-<cluster>-submit.sh` submits
  `artis-<cluster>-slurmjob.sh`.
- `submit.sh`: it finds the cluster from the host name and submits the `sn3d` job script of that cluster.
- `exspec-zip-<cluster>.sh`: the post-processing job. It runs `run-exspec-if-needed.sh` and then `exspec-after.sh`. On
  Leonardo and Virgo, `exspec-zip-<cluster>-submit.sh` submits `exspec-zip-<cluster>-slurmjob.sh`.
- `run-exspec-if-needed.sh` runs `exspec` only if both `emission.out` and `emission.out.zst` are absent.
- `exspec-after.sh`: after the last {term}`timestep` of the model, the script does these steps:
    - It removes the {term}`restart files <restart file>`.
    - It merges the direction-resolved files with `mergeangleres.py`.
    - It compresses the large text files with zstd.
    - It archives the logs with `tar_rm_logs.sh`.
    - It makes the parquet caches of artistools with `artistools cache make`, e.g. of the {term}`estimators <estimator>`
      and the packets.
- `corehours-before.sh` and `corehours-after.sh`: the job scripts source these files to log the CPU allocation, the
  wall time, and the core hours.

## The helper tools

- `slurmjobhoursleft.py`: print the hours that remain in a Slurm job. The job scripts give this value to `sn3d -w`.
- `mergeangleres.py`: merge the files of the direction bins into `light_curve_res.out`, `spec_res.out`, and
  `specpol_res.out`.
- `combine_allrank_out_files.py`: make the combined files of all {term}`ranks <rank>` (see
  [Output files](outputfiles.md)).
- `tar_rm_logs.sh`: the script archives the log files of the ranks into `logfiles.tar.zst`. It then removes them,
  except `output_0-0.txt`.
- `rsyncnooutput.sh`: copy a {term}`model folder` with rsync, without the output files and the restart files. After a
  job, `input.toml` holds the values of a resumed run. To start a new simulation in the copy, copy `input-newrun.toml`
  to `input.toml`.
- `new-model-folder.sh`: make a model folder with the ARTIS source in its subfolder `artis` and an `input.toml` from
  `input-template.toml`. The script clones the branch `release`, or with `--symlink` it makes a symlink to the source
  that holds the script.
- `input-template.toml`: an `input.toml` with a comment on each line of a key. It holds the values of the
  `classicmode_3d` test, with a timestep range that covers the whole model.
- `aliases.sh`: shell aliases for Slurm and the `MAKEFLAGS` setting. Source the file from your `.bashrc`. The file
  sets no `EMAIL`, so export your address in your `.bashrc` too.
- `clean.sh` removes the previous output and restart files from the model folder. It restores `input.toml` if
  `input-newrun.toml` exists. Check the
  [names it removes](outputfiles.md#a-new-simulation-removes-the-files-of-the-previous-one) before use.
- `sumcorehoursslurm.py`: calculate the summed core hours of all jobs from the Slurm job output files.
- `make_options_docs.py`: write the [Compile-time options](options.md) page from `artisoptions_doc.md` and the
  {term}`presets <preset>`. The script also writes the comparison table of [Option presets](presets.md).
- `check_docs.py`: compare the make options, the quoted log messages, and the `input.toml` table of `docs/` with the
  source. With `--quickstart-testrun`, it makes a different check. It compares the values that the
  [Quickstart](quickstart.md) and [Plan a simulation](planning.md) quote with a run of the `kilonova_1d` test.
- `convert_input_txt.py`: write `input.toml` from the `input.txt` of a version of ARTIS before December 2026, and add
  `.converted` to the name of the old file (see [Input files](inputfiles.md#inputtoml)).
- `wrap_docs.py`: wrap the long lines of the pages of `docs/` at 120 characters.
- `text_only_change.py`: tell CI if a branch changes only text files. CI then runs no simulation (see
  [Testing](testing.md)).
