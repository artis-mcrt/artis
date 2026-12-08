# AGENTS.md

Guidance for the AI coding agents that work on ARTIS. The pages of `docs/`
describe the project, and [README.md](README.md) gives the overview and the
links to the documentation site.

This file names where a fact lives. It does not copy the fact. If an exact
value matters, read it from the Makefile, from `.github/workflows/`, or from
the source.

## Writing style

Write all English in ASD-STE100 (Simplified Technical English). This applies to:

- code comments;
- documentation;
- commit messages;
- pull request text;
- replies to the maintainers;
- new log, warning, and error strings in the code.

Obey these rules:

- Use the approved STE words, in the approved part of speech and the approved
  meaning. Technical names and technical verbs are permitted, e.g. `sn3d`,
  `MPI_shared_array`, "packet", "opacity", and "to sample".
- Use one term for one thing. Do not change between synonyms, e.g. between
  "cell" and "grid cell", or between "time step" and "timestep".
- Use the active voice. Write "the Makefile writes `version.cc`" and not
  "`version.cc` is written by the Makefile".
- Use the simple tenses (present, past, and future). Do not use the -ing form
  as a noun or as an adjective if a simple form is possible.
- Write short sentences. Use a maximum of 20 words in an instruction and a
  maximum of 32 words in descriptive text. Write a maximum of 6 sentences in a
  descriptive paragraph.
- Give one instruction in one sentence. Write the reason in a different
  sentence.
- Keep the articles "a", "an", and "the".
- Use a maximum of three words in a noun cluster. Write "the checksums of the
  output files" and not "output file checksum comparison".
- Write positive statements. Do not write a double negative.
- Do not use slang, idioms, or jokes. Do not use an abbreviation that the text
  does not define.
- Use a vertical list if the text contains more than three related items or
  conditions.

These rules do not apply to:

- Identifiers in the code, e.g. the names of variables, functions, and
  namespaces. Keep the conventions of the file that you change.
- The format and the content of the output files (see "Code conventions").
- A log string that a script reads. `sn3d` writes `RESTART_NEEDED` or
  `No need for restart`, and the job scripts in `scripts/` search the log for
  these texts. Do not change such a string.
- Quoted text from an external source, e.g. a compiler message or a title of a
  publication.

Keep the British spellings that this repository uses, e.g. "parallelised" and
"normalise". STE controls the choice of words and the structure of the
sentences. It does not control the spelling variant here.

Do not tell a reader of the documentation to contact the developers, e.g. to
ask a question or to open an issue for help. The developers give no support.

## References

When mentioning a scientific paper, always give the full reference:
authors, year, journal, volume, page range, and DOI or arXiv ID. The
title is optional.

In a source file, give the full reference at the first mention of the
paper in that file. A later mention in the same file can use the authors
and the year, for example "Axelrod (1980)". Do not use a short form such
as "A80" or "KF92". Do not use a bare author-year citation without the
full reference in the same file, commit message, or pull request.

## Project overview

ARTIS is a 3D Monte Carlo radiative transfer code for supernovae and kilonovae.
The code uses modern C++ and the Message Passing Interface (MPI). You can also
add OpenMP threads or C++ standard parallelism. gcc and clang compile the code
as C++26, and so does nvc++. hipcc compiles it as C++23, so the code must stay
compatible with C++23. The Makefile builds three programs from the same sources:

- `sn3d`: the main simulation. It does the radiative transfer over a sequence
  of timesteps.
- `exspec`: it combines the packet files into spectra and light curves.
- `unittests`: the unit tests. They cover the numeric and the parsing helpers,
  and also some physics functions, e.g. the Compton cross-section and the
  triangular solve of the Spencer-Fano matrix.

## Repository layout

- `*.cc` and `*.h` in the repository root: all of the C++ source. `sn3d.cc`,
  `exspec.cc`, and `unittests.cc` contain the three `main()` functions. The
  Makefile compiles every other `.cc` file into all three programs. That list
  is the variable `common_files` in the Makefile. Add a new source file to it,
  because the Makefile finds no file automatically.
- `artisoptions_*.h`: the presets of the compile-time options. The build needs
  an `artisoptions.h` in the repository root. That file is gitignored and is
  normally a symlink to one preset. `artisoptions_doc.md` documents the options
  in a single fenced C++ block.
- `data/`: the physics data that comes with the code, e.g. the decay data and
  the gamma spectra.
- `docs/`: the pages of the documentation site. They are MyST Markdown, and
  Read the Docs builds them with Sphinx (`docs/conf.py` and
  `.readthedocs.yaml`). `docs/options.md` and the comparison table of
  `docs/presets.md` are generated, so change `artisoptions_doc.md` instead.
  `scripts/make_options_docs.py` writes them, and a pre-commit hook runs that
  script. `scripts/check_docs.py` compares the make options, the quoted log
  messages, and the `input.txt` table of `docs/` with the source. README.md keeps the overview
  and links to the site.
- `tests/`: the end-to-end tests. `runtest.sh` runs one test from its setup
  script (`setup_*.sh`) and its input folder (`*_inputfiles/`).
- `scripts/`: the job scripts for HPC clusters and some helper tools.
- `third_party/`: a pruned copy of Eigen (see `third_party/eigenversion.txt`).
  Do not edit it and do not lint it.
- `pixi.toml`: a conda-forge environment with gcc. The MPI library comes from
  the system. `pixi run make` is the quickest way to get a toolchain that
  works.

`CONTRIBUTING.md` gives the steps of a change for a human contributor, in a
shorter form than this file. It also names when to open an issue first, and it
says that a pull request from a fork gets no automatic run.
`.github/pull_request_template.md`
is the template of a pull request, and `.github/ISSUE_TEMPLATE/` holds the
form to report a defect.

## Build

The build needs gcc 14 or later, clang, nvc++, or hipcc, and an MPI library
that supplies `mpicxx`. With Open MPI, select the compiler with
`export OMPI_CXX=g++`. The build needs no other program.

```sh
export MAKEFLAGS="--jobs=$(nproc)"
ln -s artisoptions_classic.h artisoptions.h   # required, gitignored
make                                          # builds sn3d and exspec
```

Symlink the preset instead of a copy. The symlink keeps `artisoptions.h`
correct when the preset changes, e.g. after a change of branch.

`docs/makeoptions.md` lists the make options, and the Makefile is the
authority. `make OPTIMIZE=OFF` is the quickest test that everything compiles. The other targets
are `sn3d`, `exspec`, `unittests`, `check` (clang-tidy), `compile_commands.json`, `sn3dwhole`, `clean`, and `help`. `make help` prints
one line for each target and each make option, and it needs no `artisoptions.h` and no compiler.

`make` puts the objects in `build/<configuration>/` and makes a symlink in the
repository root to each program that it builds. The default target builds
`sn3d` and `exspec`, so `unittests` gets its symlink from `make unittests`. Each symlink
points to the most recent build of any configuration. Look at the symlink
before you copy a binary or start a run. Copy a binary with `cp -L` from the
repository root. A stale build folder of an older compiler otherwise gives a
benchmark that does not measure your change.

Each build also writes `compile_commands.json` (see "Linting and formatting").

Points that surprise a new agent:

- Each option adds a suffix to the name of the build folder, so different
  option sets coexist. `GCCTOOLCHAIN` is the exception. A new option that
  changes `CXXFLAGS` must also add a suffix to `BUILD_DIR`.
- The name of the build folder holds `_options` and a checksum of the
  content of `artisoptions.h`, so the builds of different presets coexist.
  Only the `_pgo` suffix of `PGO` comes after it. A
  change of the preset or of an option value compiles all objects in a new
  build folder, and a change back to an earlier content compiles nothing. The
  timestamp of `artisoptions.h` has no effect, so a symlink and a copy give the
  same build folder. Each edit of an option keeps the build folder of the old value,
  and `make clean` removes all build folders.
- The Makefile decides how the options interact, e.g. `REPRODUCIBLE=ON` with
  `FASTMATH`, and `OPENMP=ON` with `STDPAR=ON`. Read the Makefile for the rule.
- The build uses `-Werror` for all compilers except nvc++.
- The Makefile probes for libzstd with pkg-config and a link test, and adds
  `-DUSE_ZSTD` and the `_zstd` suffix of the build folder when it finds the
  library. `ZSTD=OFF` skips the probe. Code that needs `<zstd.h>` goes inside
  `#ifdef USE_ZSTD`.
- clang adds `-Wunsafe-buffer-usage`, which gcc does not have. A build that is
  clean with gcc can still fail with clang.
- `TESTMODE=ON` adds the sanitizers, the extra assertions, and the hardened
  modes of the standard library. A run then needs
  `ASAN_OPTIONS=detect_stack_use_after_return=1:detect_leaks=0` and, for Open
  MPI, `OMPI_MCA_memory=^patcher`. `tests/runtest.sh` sets both when
  `TESTMODE=ON` is in the environment.
- `GCCTOOLCHAIN` selects the gcc toolchain of nvc++. The Makefile has fallbacks
  for some known hosts, so this option is not always necessary. CI sets it in
  the environment.
- The Makefile writes `version.cc` into the build folder from the git metadata,
  from `artisoptions.h` and its symlink target, and from the compiler, but only
  when the content changes. The file also holds the lines of the symlink target
  that differ from the git commit HEAD, or from the preset that the symlink
  `artisoptions_base.h` next to an untracked target names. `sn3d` and
  `exspec` log these strings. `version.h` is a tracked file that declares the
  strings. Keep the definitions in `version.cc`.
  The git metadata changes at almost every git operation, so a definition in
  the header makes `sn3d.cc` and `exspec.cc` compile again each time.

## Tests

`make OPTIMIZE=OFF unittests && ./unittests` builds and runs `unittests.cc`.
The `OPTIMIZE=OFF` build folder already holds the objects of the compile test,
so only `unittests.cc` compiles again. The harness is hand-written, so there is
no gtest and no catch. Read `unittests.cc` to see if it calls a function that
you changed. The `constexpr` helpers also have `static_assert` checks next to
their definitions.

The main coverage is the end-to-end tests in `tests/`. Each test does a new run
and then a resume run, and then post-processes the packets with `exspec`.
Continuous integration (CI) compares md5 checksums of the output files with the
reference files in `tests/<testname>_inputfiles/`. Each test has two of them:
`results_md5_job0.txt` and `results_md5_final.txt`. CI is the test bed. Commit
and push early, and let CI run the full matrix.

To repeat one test locally, run `tests/runtest.sh <testname>`. The test job in
`.github/workflows/ci.yml` calls the same script for each step. Use
`nebular_1d_3dgrid` as the default test. It
builds the nebular preset with the NLTE populations, the non-thermal solver,
and the detailed bound-free estimators on a 3D grid, so it covers the physics
that most changes touch. The `kilonova_1d` test is faster, but it uses the LTE
preset. The setup script downloads about 15 MB of atomic data from a GitHub
release, so this step needs the network. The script keeps the archive in
`tests/`, and a later run of the script uses that copy.

The script does these steps in order. It stops at the first step that fails,
except a checksum step that finds different checksums. The other steps then
run, and at the end the script lists the files that differ and exits with an
error status. To run only one step, give its name as the second argument.
`tests/runtest.sh --list` prints the names of the tests.

- `setup` removes the model folder `tests/<testname>_testrun` and runs
  `tests/setup_<testname>.sh`. That script copies a preset with `copypreset`,
  which also makes the symlink `artisoptions_base.h` to the preset. Then it
  changes some option values with `setoption`. Both functions are in
  `tests/setupfuncs.sh`.
- `build` moves your `artisoptions.h` aside and makes a symlink to the options
  of the model folder. It builds with the make options of CI and copies `sn3d`
  and `exspec` into the model folder. Then it moves your `artisoptions.h` back.
  The test options have their own build folder, so a later build of your own
  options compiles nothing again. A second run of the same test also compiles
  nothing again. The `sn3d` and `exspec` symlinks of the repository root then
  point to the build of the test.
- `inputcheck` removes `input.txt` and runs `sn3d -c`, which reads the input
  from `input-newrun.txt` and runs no timestep. The step fails if the check
  changes a file or a folder of the model folder outside the folder
  `inputcheck`.
- `formatcheck` checks the reader of `model.txt` of format version 2 with
  `sn3d -c`, in folders outside the model folder. `tests/runtest.sh` uses the
  1D model and the 2D model of the folder `formatcheck_models` in
  `tests/<testname>_inputfiles/` by their file names. From them, it makes
  damaged copies, mirrored models, and a full model for each of two mirrored
  models. `sn3d` must read each model except the damaged copies, and it must
  log the same masses for a mirrored model and its full model. It must stop
  with the correct message for each damaged copy, and for the 2D model next
  to a `Ye.txt` or an `abundances.txt`. Only `classicmode_3d_formatversion2`
  has the folder `formatcheck_models`, so the step checks nothing for each
  other test.
- `job0` removes `input.txt` and starts a new simulation. `sn3d` then restores
  `input.txt` from `input-newrun.txt`. After a run, `input.txt` holds the
  values that continue that run.
- `checksums_job0` writes `results_md5_job0.txt` into the model folder and
  compares it with the reference file. Run it only directly after `job0`,
  because the resume run changes the output files.
- `resume` copies `input-resume.txt` to `input.txt` and runs `sn3d`. That file
  tells `sn3d` to read the restart files of the first run, and it sets a
  different range of timesteps. Before the run, the step does the same check
  with `sn3d -c` as `inputcheck`, which here also reads the restart files.
- `exspec` removes the `*.tmp` files, runs `exspec`, and then runs
  `scripts/mergeangleres.py`. That script merges the direction bin files into
  `light_curve_res.out`, `spec_res.out`, and `specpol_res.out`. The tests with
  a 2D or a 3D model, e.g. `kilonova_2d`, have the first two files in
  `results_md5_final.txt`. Only `classicmode_3d` and
  `classicmode_3d_formatversion2` also have `specpol_res.out`.
- `checksums_final` writes `results_md5_final.txt` into the model folder and
  compares it with the reference file.

Change a step of a test in `tests/runtest.sh`, not in `ci.yml`. The test job
of the workflow adds only the marker files for `updatechecksums.yml`, the
comparison with a simulation in one job, and the steps that show or upload the
results. The `OPENMP=ON` and `STDPAR=ON` jobs have their own steps. Give each
new step of the test job the condition on `TEXT_ONLY_CHANGE` (see "Continuous
integration").

CI builds with libzstd, so the output files are `.zst`. The checksum steps of
`tests/runtest.sh` pipe each output file through `zstdcat` and `md5sum` and
write the checksum under the plain name. `results_md5_job0.txt` holds the files of the
first job, and `results_md5_final.txt` the files of the resume run and of
`exspec`. The log files stay outside both sets, because their names do not match.
CI also compares the lists of file names, so a missing or an extra output file
is an error.

CI makes the reference checksums on an arm64 runner with g++-16. A local build
with `REPRODUCIBLE=ON` can give the same checksums on a different CPU type and
with a different gcc version, but no test covers that. Examine a local mismatch
as a real change of the results first. Let CI give the decision.

A change that must not alter the results must give identical checksums in CI.
For such a change, a checksum mismatch is an error in the change. Find and
correct the cause. Do not regenerate the checksums.

If a change alters the numerical results for a good reason, regenerate the
stored checksums yourself with the `updatechecksums.yml` workflow. This needs
write access to the repository, and the branch must be in `artis-mcrt/artis`.
Without these, ask a maintainer to start the workflow. Do not start the workflow
if all of the CI tests pass. The stored checksums are then correct.

1. Wait until the CI run of the head commit is complete.
2. Make sure that each failed test job failed only at a checksum step, with no
   crash and no failed assertion.
3. Make sure that only the tests that the change must affect have different
   checksums.
4. Start the workflow with the branch of the pull request as the input. Without
   `--ref`, `gh` runs the reviewed version of the workflow on `main`. The
   workflow gets a token with write access, so it runs only from `main`. The
   first command prints the URL of the new run, and the URL ends with the run
   ID. The second command waits until the run is complete and fails if the run
   fails.

   ```sh
   gh workflow run updatechecksums.yml -f branch=<branch>
   gh run watch <run ID> --exit-status
   ```

5. If the run fails, read its log and correct the cause.
6. Read the log of the workflow. Make sure that it selected the artifact of the
   head commit.
7. Make sure that the CI run of the commit with the new checksums passes.

The workflow takes the checksums from the nearest commit in the history of the
branch head that has a complete artifact, and it pushes a commit with them. A
crash or a failed assertion in a test job leaves the artifact incomplete. The
workflow then takes an older commit and gives only a warning. An older commit is
correct only if the later commits do not change the results.

Say in the commit message and in the pull request that you expect the results to
change. Name the tests that change.

A new end-to-end test must run in CI in about ten minutes or less. Each push
runs the full matrix, except for a branch that changes only text files (see
"Continuous integration").

## Continuous integration

The workflows in `.github/workflows/`:

- `ci.yml` runs each model of its `testname` matrix on arm64, and compares the
  checksums. For `nebular_1d_3dgrid`, it also runs all the timesteps in one
  job and compares the outputs with the outputs of the two jobs. Two more jobs
  run one model with `OPENMP=ON` and with `STDPAR=ON`. These two jobs compare
  no checksums (see "Reproducible results"). In the merge queue, one more job
  fails in seconds if the merge group has other checksums than the pull
  request for a test that the pull request changes. The checksums of the
  combined code are then unknown, so the pull request must merge `main` and get
  new checksums. The merge queue removes the pull request only if this job is
  a required check.
- `cislowtestmode.yml` calls `ci.yml` again with `TESTMODE=ON`. The sanitizers
  and the extra assertions make this run slow, so `ci.yml` gives it a longer
  timeout. This workflow does not enforce the checksums, because both checksum
  steps then continue after an error. It skips the tests that the `exclude`
  list of the `ci.yml` matrix names, because other tests reach their code.
- `ci-checks.yml` runs the pre-commit hooks, clang-tidy, and cppcheck, and it
  builds the documentation site with `-W`, so a broken cross-reference stops
  the job. It then compiles the code with each compiler of its matrix, and on macOS, with
  hipcc, and with nvc++. The GPU compilers build the classic and the nebular
  presets with `STDPAR=ON GPU=ON`. The matrix entries with `extrabuilds: true`
  and the macOS job also do the OpenMP builds, the STDPAR builds, and the
  builds of the remaining presets. The options and the `if` conditions of these
  steps say which compiler skips a build and which build uses `OPTIMIZE=OFF`.
  The gcc and the clang jobs also build and run the unit tests, for the classic
  and for the nebular preset.
- `updatechecksums.yml` writes the reference checksums of a branch (see
  "Tests"). It runs only from `main`, and it takes the branch as an input.
- `depapprove.yml` enables auto-merge for the pull requests of Dependabot and
  of pre-commit-ci.
- `labeler.yml` labels each pull request from the paths of its changed files.
  The rules are in `.github/labeler.yml`. For example, `checksums changed`
  shows a change of the stored checksums, and `no C++ changes` shows that no
  C++ file changes.
  The workflow removes a label when its rule no longer matches.
- `copilot-setup-steps.yml` runs when you change that file, or when you start
  it by hand.
- `linkcheck.yml` builds the site with the `linkcheck` builder once each week.
  `linkcheck_ignore` of `docs/conf.py` holds the pages that give the status 405
  to an automated request.

The first three run on each push, except on a `classic*` branch. Your code
must therefore compile with each of these compilers, and also on the paths for
`GPU=ON`. A new compile-time option must go into every `artisoptions_*.h`
preset, because CI finds the presets with a glob.

For a push of a branch that changes only text files, `ci.yml` runs no
simulation. Its first job compares the branch head with its merge base on
`main`, so a text-only commit after a code commit runs the simulations.
`scripts/text_only_change.py` reads the list of changed files and holds the
allowlist of text files, e.g. the pages of `docs/` and `artisoptions_doc.md`.
Each other path runs the simulations. `ci-checks.yml` runs in full for each
push. These events always run the simulations:

- the merge queue;
- a push to `main` or to `release`;
- a schedule;
- a manual start.

The condition is on each step of the test job, so its required checks pass in
seconds. A `paths` filter or a job-level condition leaves the required check of
a matrix job pending, and the pull request then cannot merge. The `OPENMP=ON`
and `STDPAR=ON` jobs are not required checks, so they skip at the job level. A
skipped run uploads no `checksums` artifact, so `updatechecksums.yml` takes the
artifact of an older commit. Add a path to the allowlist only if no build and
no simulation reads the file.

CI also installs the artistools Python package and plots the output of each
test (see "Input and output files").

## Linting and formatting

- clang-format uses a Google-based style with a limit of 120 columns
  (`.clang-format`). It applies to all C++ files except `third_party/`.
- clang-tidy has a long list of checks (`.clang-tidy`) and makes almost every
  diagnostic an error. Make the compile database with the Makefile, then name
  the files that you changed:

  ```sh
  make TESTMODE=ON compile_commands.json
  run-clang-tidy grid.cc
  ```

  Each build of a program and the `make` pre-commit hook also write the
  database. The recipe needs python3 and replaces the file only when the
  content changes. A host without python3 gets a message and a normal build.
  The database always has the flags of `TESTMODE=ON`, also when the build does
  not, so that clangd and clang-tidy examine the body of each
  `assert_testmodeonly()`. `make TESTMODE=ON check` runs the same check as CI
  over all three programs and takes many minutes. Never make the database with
  `compiledb`, because it drops `mpicxx` from each command and every diagnostic
  is then false.
- cppcheck runs in CI and stops the job on an error. Read the command in
  `ci-checks.yml`: it excludes `third_party`, and it suppresses some message
  types that the code does not correct. Write a suppression as an inline
  `// cppcheck-suppress <id>` comment. That comment works because the command
  has `--inline-suppr`.
- The pre-commit hooks (`.pre-commit-config.yaml`, run with `prek`) apply
  clang-format, more than a dozen whitespace and file checks, the two
  documentation scripts, and a `make OPTIMIZE=OFF` compile. `prek run --all-files` runs all of them. CI runs
  the same hooks but skips the compile. One check finds a destroyed symlink,
  which is important here: `CLAUDE.md` is a symlink to `AGENTS.md`.
- The Python scripts in `scripts/` get the checks of artistools: ruff with all
  rules, pyrefly with the strict preset, and ty. `scripts/ruff.toml`,
  `scripts/pyrefly.toml`, and `scripts/ty.toml` hold the settings. Keep them
  equal to `pyproject.toml` of artistools. The scripts use only the standard
  library. Add a new dependency of a script to the `additional_dependencies`
  of both type-check hooks, so that the checkers can resolve its imports.

## Code conventions

### Methods

The users of ARTIS must understand what the code does, because they must
check and describe the method of their results. Make each method clear:

- Give each option that selects a method a name that says which method it
  selects. Describe the method in `artisoptions_doc.md`, with its formula and
  its reference where they exist (see "References").
- Give each enumerator of a method option the name of its method, e.g.
  `EXPANSION`, `LINEBINNEDCAPPED`, and `LINEBINNED` of
  `BINNED_OPACITY_LINE_WEIGHT`.
- Put a choice of method for a user into `artisoptions.h` or `input.txt`. A
  local `constexpr bool` switch (see "Logs and assertions") is for a developer
  only.
- Log each automatic change of method that you add, e.g. a fallback to LTE for
  a cell. A user must not find a change of method only in the source. Write the
  log line in the host code, at most once for each cell and timestep, e.g. in
  the grid update. Do not call a logger in a `DEVICE_FUNC` or for each packet.

### Names

The readers of this code are scientists, not only programmers. Give each
function, variable, and type a name that says which physical quantity it holds.
Do not name a thing after its role in an abstract algorithm.

A name must explain itself. This rule is as important as a correct result,
because a reader checks the physics through the names. It applies to every new
name, also to a local variable, a counter, a flag, and a temporary string.

- Name the quantity, not the position in a procedure. Write
  `get_log_te_nne_ionpops()` and not `get_outer_state()`. The first name says
  that the result holds the logarithms of T_e, of nne, and of the ion
  populations. The second name says only that some state belongs to some outer
  loop, which a reader cannot check against the physics.
- Use the symbol of the quantity if the code already uses it, e.g. `T_e`, `nne`,
  `nnion`, `phi`, and `Gamma`. Keep the case of the existing symbol.
- A single letter is permitted only for a mathematical object that has no
  physical value, e.g. the index `i` of a loop. Do not give a single letter to a
  vector of physical quantities.
- Give an index variable the name of its index space (see "Cell indices").
- Expand an abbreviation that this repository does not already use. `mgi`,
  `nne`, and `bf` are established here. A new short form is not.
- The name must stay correct for a reader who does not know the algorithm. A
  comment that explains the name is a sign that the name is wrong.
- Separate the words of a new name with underscores. Write
  `atomic_numbers_without_atomic_data` and not `atomic_numbers_noatomicdata`.
- Name a count or a flag after the condition that it tests. Write
  `ncells_emptied` and `has_mass_in_composition_elements`, and not
  `ncells_noincludedelements` and `has_included_elements`. "Included" does not
  say where the element is included.
- Prefer a long name that explains itself to a short name that needs a comment.

### Comments

- A comment explains the physics, the algorithm, or the reason for a choice.
  Cite the journal article where one exists. Do not repeat the code.
- A better name is better than a comment. Rename the variable or the function
  instead.
- Describe the current code only. The version control system holds the history.

### Cell indices

ARTIS uses three different index spaces for the cells, and all three are plain
integers. A mix of two of them compiles cleanly and reads the wrong cell. The
comment above `get_propcell_modelgridindex()` in `grid.h` defines them:

- `cellindex` selects a cell of the propagation grid.
- `modelgridindex` (`mgi`) selects a cell of the input model.
- `nonemptymgi` selects a model cell that contains matter. The per-cell physics
  arrays have only these entries, so the physics modules use this index.

Convert between the last two with `grid::get_nonemptymgi_of_mgi()` and
`grid::get_mgi_of_nonemptymgi()`. Do not call
`grid::get_nonemptymgi_of_mgi()` for an empty model cell. Its `assert_always()`
stops the run in every build.

`get_propcell_modelgridindex()` and `get_propcell_nonemptymgi()` give -1 for an
empty cell. Test for -1 before you use the result as an index. These two
functions are the only correct test for an empty cell of the propagation grid.

Give each variable the name of its index space, e.g. `nonemptymgi` for a
`nonemptymgi`. The compiler cannot find a mix of two index spaces, so the names
are the only defence.

### Logs and assertions

- Write log lines with `printlog()` and `printlnlog()` from `mpi_logging.h`.
  They take a `std::format` string and write to the log file of the rank. Do
  not use `printf`, `std::cout`, or `std::cerr`. Their text does not go into
  the log files, and the standard output stays quiet unless there is a crash.
- Every log line gets a timestamp and a flush, so a log line in a hot loop is
  expensive.
- Keep a `verbose` flag and the code that it controls, also when each caller
  sets the flag to false. A developer sets the flag to true to examine a
  calculation, so this code is not dead code.
- Keep a local `constexpr bool` switch, e.g. `include_collisional_recombination`,
  and the code that it controls, also when the switch is false. The switch is a
  developer setting at compile time, so this code is not dead code.
- Do not call the loggers in a `DEVICE_FUNC`. Their device branch does not
  compile with nvc++ or hipcc, and a local gcc or clang build does not find
  this. Put a diagnostic of a device function inside `MY_IF_HOST()`.
- `assert_always()` stays active in an optimised build, and its reporter works
  on the host and on the device. `assert_testmodeonly()` becomes nothing unless
  `TESTMODE=ON`, so its expression must have no side effect. A parameter that
  only an `assert_testmodeonly()` uses needs `[[maybe_unused]]`.
- Many `assert_always()` calls hold a call with a side effect, e.g. a read
  from a file. Do not change such an assertion to `assert_testmodeonly()` and
  do not delete it.
- A fatal error is an `assert_always()` on the condition, or a
  `fatal_crash("...", values)` when the message must show the values. Both
  come from `mpi_logging.h`. `fatal_crash()` takes a `std::format` string and
  writes the message with the rank, the file, the line, and the function to
  the rank log and to stderr. Do not call `std::abort()` directly. A direct
  abort is very hard to debug. Both reporters work on the host and on the
  device. On a device, `fatal_crash()` prints the values with `printf` and
  ignores the spec inside a `{}` placeholder.
- An invalid input stops the run. Do not give a warning for it.
- Two numeric helpers are an exception. `toms748.h` throws `std::domain_error`
  on the host, inside a guard that returns a NaN for a GPU build.
  `gausskronrod.h` throws without a guard, because a GPU build uses the Simpson
  integrator and does not compile it. No code catches these exceptions, so the
  terminate handler of `mpi_logging.cc` reports them as a fatal error. Keep
  the guards, because device code permits no exception. Both files are bit-exact extractions of Boost.Math. Do
  not change their floating-point expressions or their table literals.

### Global and shared state

- `namespace globals` holds the global simulation state. Two headers open it:
  `globals.h` and `mpi_logging.h`, which has the MPI ranks and communicators.
- Large read-mostly arrays are `MPI_shared_array` members, so all ranks on a
  node share one copy. Search for `MPI_shared_array` to find them. Some are
  outside `namespace globals`.
- The construction of a shared array is collective over the node. Every rank on
  the node must call it. Only `rank_in_node == 0` asks for the memory, but the
  other ranks must take part, or the run stops. Do not put a construction
  inside `if (globals::rank_in_node == 0)`.
- Each rank then fills its own slice of the new array, so that the operating
  system puts the pages near that rank. The constructor ends with a barrier
  over the node, so you do not add one.
- In the grid update, each rank changes only the cells of its own range. See
  `update_grid.cc` and the assignment of the ranks in `grid.cc`. After the grid
  update, `sn3d.cc` broadcasts the per-cell state to the other nodes. A new
  per-cell array that the packets read must join that broadcast. Without it,
  the other nodes propagate with stale values and give no error.
- The propagation of the packets is different. Each rank adds to the estimators
  of every cell that its packets enter. A new estimator therefore needs a sum
  over the ranks with `MPI_Allreduce_safe()`, as `radfield.cc` does. Without
  that sum the code loses the results of the other ranks and gives no error.
- Use the wrappers `MPI_Allreduce_safe()`, `MPI_Bcast_safe()`, and
  `MPI_Reduce_safe()`. They map the types and divide a large message into
  chunks, because MPI counts are 32-bit.

### Reproducible results

- Sort with the macro `SORT_OR_STABLE_SORT` if the order of two equal elements
  can change a result. The macro gives a stable sort when `REPRODUCIBLE=ON`.
  Some sorts use `std::ranges::sort` directly, because their key is unique.
  Keep them as they are.
- A multithreaded run is never reproducible, because each thread seeds its own
  generator and the accumulation order changes.
- Do not regroup a floating-point sum for elegance. Some operation orders are
  frozen on purpose, e.g. the panel structure in `solve_upper_triangular()` in
  `nonthermal.cc`.
- The random generator is a Xoshiro128PP in `random.h`. Take numbers with
  `rng_uniform(get_rngstate(pkt))` and `rng_uniform_pos(get_rngstate(pkt))`.
  `get_rngstate()` hides the difference between the builds. The host keeps one
  generator for each thread. A GPU build keeps the state inside each `Packet`,
  because device code cannot use `thread_local`.

### Portability to GPUs

The code must compile with nvc++ and with hipcc, also with `STDPAR=ON GPU=ON`.

- Mark a function that device code calls with `DEVICE_FUNC`.
- Separate a host path from a device path with `MY_IF_HOST()` and
  `MY_IF_DEVICE()`.
- Device code permits no exception and no `thread_local` variable. Use
  `THREADLOCALONHOST` for a variable that is thread-local on the host only.
- Give a parallel algorithm the macro `EXEC_PAR` or `EXEC_PAR_UNSEQ`.
- Accumulate into shared counters with `atomicadd()`, `atomicload()`, and
  `atomicstore()`. Add `ALIGNAS_AVOID_FALSE_SHARING` to a shared counter. For a
  lock, use `PaddedMutex` and `ScopedMutex`, not `std::mutex`.
- Some workarounds look like unnecessary complexity but are necessary. An
  example is `lowest_set_bit()` in `constants.h`, because nvc++ cannot
  translate `std::countr_zero` for a device.

### Input and output files

- The artistools Python package reads the output files. Do not change their
  formats. Do not make them optional. `linelist.out` must stay
  byte-compatible. CI plots each test with artistools, so a change of a format
  fails CI there.
- The numeric values of some enumerations are also part of that interface, e.g.
  `packet_type`, `absorption_type`, and the `EMTYPE_*` constants in `packet.h`.
  Do not renumber them.
- A simulation uses two types of folder:
  - The model folder is the top-level folder. It holds the input files and
    the restart files. Each `tests/*_testrun` folder is a model folder.
  - A job folder is a subfolder of the model folder. `sn3d` writes one job
    folder in each Slurm job. "Run folder" is a synonym of "job folder".

  Write "job folder" and not "run folder". Do not use either term for the
  model folder.
- `sn3d` writes one log file for each rank and thread
  (`output_<rank>-<thread>.txt`). The per-job files go into the job folder
  `job_from_ts<start timestep>`. The files of the whole simulation, e.g. the
  restart files, stay in the model folder, together with a symlink to the
  log of rank 0. Rank 0 writes one line with the job folder to the standard
  output. The standard output is otherwise quiet unless there is a crash.
- The restart files (`gridsave_ts*.tmp` and the packet files) must only be
  consistent with the binary that wrote them. A resumed run uses the same
  `artisoptions.h` and the same source version as the run that wrote the
  files. Do not add a format version or a fallback for a restart file of a
  different option set or of an older binary.
- `input.txt` is positional. Each line has its fixed meaning, and some lines
  are unused placeholders that must stay. `read_parameterfile()` reads each
  line with `read_inputtxt_line()`, which stops the run for a missing or an
  unreadable line. Use that helper for a new line. At the start of a
  new simulation, `sn3d` writes `input.txt` again with the standard comments
  and with its rank count in the `nprocs_exspec` line, and it writes the same
  content to `input-newrun.txt`. If `input.txt` and `input.txt.zst` are both
  absent at the start of a run, rank 0 restores `input.txt` from that copy. `exspec` does the same and changes no other
  input file.
- The model files use a different helper. `model.txt`, `abundances.txt`, and
  `transitiondata.txt` take each number with `parse_next_token()`, which
  advances a `std::string_view`.
- Open a text input file with `istream_required()` from `inputfilestream.h`.
  It looks in `./`, `data/`, and `artis/data/`, and in each folder it opens the
  plain file or, in a build with libzstd, the `.zst` file of the same name.
  Test for an optional input file with `inputfile_exists()`, which also finds
  the `.zst` file.
- Open an output file with `open_output_file()` from `outputfilestream.h`.
  In a build with libzstd, it writes the file zstd compressed under the name
  with `.zst`, and it removes a stale file of the other form. `output_filepath()`
  gives that name, e.g. for a rename. Every file gets the level
  `ZSTD_LEVEL_DEFAULT`.
  `open_uncompressed_output_file()` is for the files that stay plain in every
  build:
  - `input.txt`;
  - `artis.pid`;
  - the logs;
  - the restart files.
  `JobFolderOutputFile` also uses it for a combined file, e.g.
  `estimators_allranks.out`, because each rank compresses its own frame.
  `fopen_required()` remains for the binary restart files.
- `sn3d` writes the final packet files into `packets/` and the virtual packet
  files into `vpackets/`, `vspecpol/`, and `vpkt_grid/`. `exspec` reads the
  packet files there.

### C++ style

- Prefer modern C++: `constexpr`, `std::ranges`, `std::span`, and structured
  bindings. Put a compile-time option into `artisoptions.h` as a `constexpr`
  value, not into a runtime flag. Prefer a boolean option when only one other
  value is useful.
- Write a trailing return type: `auto f(...) -> T`. clang-tidy requires it.
- Give each `.cc` file an anonymous namespace for its internal helpers. Close
  it with the comment `}  // anonymous namespace`. Every tracked `.cc` file
  with internal helpers does this.
- Some modules put their interface in a namespace, e.g. `grid::` and `decay::`.
  Other modules declare their functions at global scope. Follow the header of
  the module that you change.
- Use `#ifndef` header guards, not `#pragma once`.
- clang-format sorts the includes. The header of the module comes first, then
  the system headers, then the project headers.
- clang gives `-Wunsafe-buffer-usage` for some system headers and for the
  construction of a `std::span` from a raw pointer. Enclose the `#include` or
  the construction in `#pragma clang unsafe_buffer_usage begin` and `end`. Most
  of the existing pragmas enclose an `#include`.

## Review guidelines

These rules apply to an automated review of a pull request, e.g. by Codex.

- Do not comment that the checksums of the tests can change or must be
  regenerated. CI compares the checksums and shows each mismatch. The author of
  the pull request then regenerates them with `updatechecksums.yml` (see
  "Tests").
- Do not comment that a stored checksum file comes from an older commit or
  does not agree with a later change. The same CI step finds this.

## Pull requests

- Make one pull request for one work item. Do not combine an unrelated fix
  with a feature.
- Commit and push early. CI is the test bed for the compilers and the
  checksums that a local build does not cover.
- Say in the commit message and in the pull request when you expect the
  numerical results to change. Otherwise the checksums must stay identical.
- After a change of the results, regenerate the checksums yourself with
  `updatechecksums.yml` (see "Tests").
- If a pull request changes `docs/` or `artisoptions_doc.md`, start its text
  with this line and put the number of the pull request in both places. Read
  the Docs builds this preview for each pull request.

  ```text
  Preview the documentation: https://artis-mcrt--<number>.org.readthedocs.build/en/<number>/
  ```

## Before you commit

Do the text edits first. They can make a finished compile out of date.

1. Add a new compile-time option to every `artisoptions_*.h` preset and to
   `artisoptions_doc.md`. Put it under the same heading and at the same
   position in each file. Then run `scripts/make_options_docs.py`, which writes
   `docs/options.md` again. The pre-commit hook runs the script and stops when
   a preset holds an option that `artisoptions_doc.md` does not describe.
2. Search `tests/setup_*.sh`, `.github/workflows/ci.yml`, and `docs/` for the
   name of an option that you renamed or removed, or whose type or form you
   changed. The test files change options with `setoption` from
   `tests/setupfuncs.sh`, and the comment of `setoption` says when it stops the
   setup script. The pages of `docs/` name most of the options by hand, and
   `scripts/make_options_docs.py` rewrites none of them.
3. Run `prek run --all-files` and correct every message.
4. Run `make OPTIMIZE=OFF unittests && ./unittests` if `unittests.cc` calls a
   function that you changed.
5. Run clang-tidy on the files that you changed. CI stops on any diagnostic,
   and a gcc build does not find it.
6. Check that no `DEVICE_FUNC` calls a logger (see "Logs and assertions").
7. Read each new name in the diff again. Rename each name that does not explain
   itself (see "Names").

The default branch is `main`, and `release` is the production branch.
