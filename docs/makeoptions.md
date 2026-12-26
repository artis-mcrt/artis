# Make options

The Makefile is the authority for these options and for the way that they interact.

An unknown name on the command line, e.g. `TESTMOD=ON`, stops `make`. The command line can also set the compiler
command `CXX`, which is `mpicxx` by default. Export the variables of other programs, e.g. `OMPI_CXX` and
`PKG_CONFIG_PATH`, in the environment.

To add compiler flags or linker flags, export `CXXFLAGS` or `LDFLAGS` in the environment. The Makefile adds its flags
after these values, so a flag of the Makefile wins over a conflicting flag, e.g. `-O3` over `-O2`. The name of the build
folder does not show these values. Run `make clean` after you change them.

Do not set `CXXFLAGS` or `LDFLAGS` on the command line. A value on the command line replaces all the flags of the
Makefile, e.g. `-O3` and `-lzstd`.

To add preprocessor flags, e.g. `-I` or `-D`, set `CPPFLAGS` in the environment or on the command line. The Makefile
gives these flags to the probe for libzstd and to each compile command, before the flags of `CXXFLAGS`. The name of the
build folder then holds `_cppflags` and a checksum of the value, so a change of `CPPFLAGS` needs no `make clean`.

The compiler packages of conda can export `CPPFLAGS` with `-D_FORTIFY_SOURCE=2`. A build with `OPTIMIZE=OFF` can then
stop with the message "_FORTIFY_SOURCE requires compiling with optimization". Run `unset CPPFLAGS` before such a build.

| Option | Effect |
| --- | --- |
| `TESTMODE=ON` | Enable additional assertions and the address and undefined behaviour sanitizers. |
| `FASTMATH=OFF` | Do not enable compiler transformations that affect round-off-level results, e.g. a\*(b\*c) = (a\*b)\*c. |
| `MAX_NODE_SIZE=N` | Artificially limit the MPI node size to N ranks. This is useful for testing and prevents MPI shared memory windows from crossing CPU sockets. |
| `REPRODUCIBLE=ON` | Use stable sorts and disable `FASTMATH`. |
| `GPU=ON` | Compile for a GPU, together with `STDPAR=ON` or `OPENMP=ON`. hipcc needs `STDPAR=ON`. This option works around incompatible function calls and uses a Simpson-rule integrator in place of the Gauss-Kronrod integrator (see [RATECOEFF_INTEGRALS_USE_SIMPSON_RULE](options.md#ratecoeff_integrals_use_simpson_rule)). |
| `GCCTOOLCHAIN=path` | With nvc++, select the gcc toolchain at that path. The Makefile has fallbacks for some known hosts, so this option is not always necessary. |
| `GPUARCH=N` | With nvc++ and `GPU=ON`, compile for compute capability N, e.g. `GPUARCH=80`, in place of the GPU of the host. A host that has no GPU needs this option to get a defined target. |
| `OPENMP=ON` | Parallelise with OpenMP threads within each MPI rank. This cannot be combined with `STDPAR`. The Makefile gives the OpenMP flags to gcc, clang, and nvc++ only, so a build with hipcc gets no threads. |
| `STDPAR=ON` | Give the loops to the parallel algorithms of the standard library, on the CPU cores or, together with `GPU=ON`, on a GPU. gcc and nvc++ use the CPU cores, and gcc needs the TBB library (see [Installation](installation.md)). With clang or hipcc, the threads depend on the parallel backend of the standard library, which can run the algorithms in one thread. |
| `OPTIMIZE=OFF` | Compile without optimisation. This is the quickest way to check that everything still compiles. |
| `ZSTD=OFF` | Build without libzstd. |
| `PGO=GENERATE`, `PGO=USE` | Profile-guided optimisation with gcc or clang. Build with `GENERATE`, run a representative simulation to collect profile data, then build again with `USE`. |

The Makefile finds libzstd with pkg-config or with a link of `-lzstd`. A build with the library reads a zstd compressed
input file, e.g. `model.txt.zst`, when the plain file is absent, and it writes the output files compressed (see
[Input files](inputfiles.md)). `ZSTD=ON` stops the build if the library is absent.

## The build folders

`make` puts the objects in `build/<configuration>/`. Each option of the table above adds a suffix to the name of the
build folder, so different option sets coexist in `build/`. `GCCTOOLCHAIN` is the exception, so run `make clean` after
you change its value. `PGO=GENERATE` and `PGO=USE` share one build folder, and a change between them removes the objects
of that folder.

The name of the build folder holds `_options` and a checksum of the content of `artisoptions.h`, so the builds of
different {term}`presets <preset>` coexist too. A change of the preset or of an option value compiles every object in a
new build folder, and a change back to an earlier content compiles nothing again. Each edit of an option keeps the build
folder of the old value, so run `make clean` when `build/` becomes large.

`make` also makes a symlink in the repository root to each program that it builds. Each symlink points to the most
recent build of any configuration. Look at the symlink before you copy a binary, and copy it with `cp -L` from the
repository root.

## The targets

- `make` builds `sn3d` and `exspec`.
- `make unittests` builds the unit tests (see [Testing](testing.md)).
- `make check` runs clang-tidy over all three programs.
- `make compile_commands.json` writes the compilation database for the clang tools.
- `make sn3dwhole` builds `sn3d` with one compiler command over all the sources, in place of one object file for each
  source. The `sn3d` symlink then points at that binary.
- `make clean` removes all build folders and the three program symlinks.
- `make help` prints one line for each target and each option. It needs no `artisoptions.h` and no compiler.
