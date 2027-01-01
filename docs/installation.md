# Installation

## What the build needs

- git and make.
- A C++ compiler: gcc 14 or a later version, clang, nvc++, or hipcc.
- An MPI library that supplies an `mpicxx` command, e.g. Open MPI.
- libzstd (optional). A build with the library reads and writes zstd compressed files (see
  [Input files](inputfiles.md)).
- The TBB library, but only for a build with `STDPAR=ON` and gcc. The package is `libtbb-dev` on Debian and Ubuntu.
- The OpenMP runtime library, but only for a build with `OPENMP=ON` and clang. The package is `libomp-dev` on Debian and
  Ubuntu. The homebrew package `llvm` includes the library (see [macOS](#macos)).

The [end-to-end tests](testing.md#the-end-to-end-tests) also need these programs and libraries.

- Open MPI. The script `tests/runtest.sh` uses `mpirun` options that only Open MPI accepts.
- libzstd. Install `libzstd-dev` on Debian and Ubuntu or `libzstd-devel` on Fedora.
- Python 3.11 or later as `python3`. The `exspec` step calls `scripts/mergeangleres.py` even for a 1D model.
- The commands `zstd`, `zstdcat`, `md5sum`, `curl`, `tar`, `xz`, `perl`, and `rsync`.

[uv](https://docs.astral.sh/uv/) is separate from the build. It gives artistools and runs the Python helper scripts of
`scripts/`. On an HPC cluster, a module or a spack command gives the compiler and the MPI library. For the clusters that
we use, the top of the Slurm script in `scripts/artis-*.sh` holds the commands that work.

With Open MPI, select the compiler with an environment variable:

```sh
export OMPI_CXX=g++
```

## macOS

Install the LLVM tools, Open MPI, and the other dependencies with homebrew:

```sh
brew install llvm lld open-mpi pkgconf zstd coreutils python prek
```

Homebrew keeps the LLVM tools and the GNU tools of coreutils out of the standard path, so put their two folders
first:

```sh
export PATH="$(brew --prefix llvm)/bin:$(brew --prefix coreutils)/libexec/gnubin:$PATH"
```

The homebrew LLVM gives clang, clang-format, clang-tidy, and the clangd language server. coreutils gives `nproc` and
`md5sum`.

For a build with `OPENMP=ON`, also give the linker the folder of the OpenMP runtime library:

```sh
export LDFLAGS="-L$(brew --prefix llvm)/lib"
```

## Linux

`pixi run make` builds with a gcc from conda-forge (see `pixi.toml`):

- The MPI library must come from the system, e.g. from a module on a cluster.
- To use the gcc of pixi for the commands below, start `pixi shell` first.
- If the link stops with undefined references from the MPI library, export `LDFLAGS` with `-Wl,-rpath-link`. Give it the
  folders of the libraries that the MPI library needs. The job scripts for Leonardo and Virgo show examples.
  [Build in a login shell on Virgo](clusters.md#build-in-a-login-shell-on-virgo) explains the lines for Virgo.

## Parallel builds

Add this line to your shell startup file:

```sh
export MAKEFLAGS="--jobs=$(nproc 2>/dev/null || sysctl -n hw.ncpu)"
```

## Select a preset and build

The build needs an `artisoptions.h` in the repository root. That file is gitignored. Symlink one of the
{term}`presets <preset>` to it:

```sh
ln -s artisoptions_classic.h artisoptions.h
make
```

[Option presets](presets.md) says what each preset is for and why it is a symlink, and
[Compile-time options](options.md) describes every option.

`make` builds `sn3d` and `exspec`, and it makes a symlink in the repository root to each program. Each set of make
options and each content of `artisoptions.h` has its own build folder (see [Make options](makeoptions.md)).

`make help` prints one line for each target and each option of `make`.
