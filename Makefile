# it's recommended that you add the following to your startup script:
# export MAKEFLAGS="--jobs=$(nproc)"
.DEFAULT_GOAL := all

define HELP_TEXT
Usage: make [OPTION=value ...] [target ...]

Targets:
  all                    build sn3d and exspec (the default target)
  sn3d, exspec           build one program
  unittests              build the unit tests
  sn3dwhole              build sn3d with one compiler command for all sources
  check                  run clang-tidy on all sources
  compile_commands.json  write the compilation database for the clang tools
  clean                  remove all build folders and the program symlinks
  help                   show this text

Options:
  TESTMODE=ON            add the sanitizers and the extra assertions
  OPTIMIZE=OFF           compile without optimisation, which is the quickest compile test
  FASTMATH=OFF           keep the floating-point operations of the source
  REPRODUCIBLE=ON        use stable sorts and FASTMATH=OFF
  OPENMP=ON              add OpenMP threads in each MPI rank
  STDPAR=ON              use the parallel algorithms of the standard library
  GPU=ON                 compile for a GPU, together with STDPAR=ON or OPENMP=ON. hipcc needs STDPAR=ON
  GPUARCH=N              with nvc++ and GPU=ON, compile for the compute capability N
  GCCTOOLCHAIN=path      with nvc++, use the gcc toolchain at that path
  ZSTD=ON, ZSTD=OFF      stop without libzstd, or build without it. The default uses libzstd if make finds it
  MAX_NODE_SIZE=N        limit the ranks that share memory to N for each node
  PGO=GENERATE, PGO=USE  profile-guided optimisation with gcc or clang

docs/makeoptions.md describes each option. artisoptions.h holds the compile-time options of the physics.
endef

# this target needs no artisoptions.h and no compiler, so the rest of the file is for the other targets
.PHONY: help
help:
	$(info $(HELP_TEXT))
	@:

ifneq ($(MAKECMDGOALS),help)

# make ignores an unknown variable. Without this check, the incorrect name TESTMOD=ON gives a build without TESTMODE
MAKE_OPTION_NAMES := TESTMODE OPTIMIZE FASTMATH REPRODUCIBLE OPENMP STDPAR GPU GPUARCH GCCTOOLCHAIN ZSTD MAX_NODE_SIZE PGO
# a sub-make gets the command-line variables of its parent make, so only the top-level make checks the names.
# bash-completion sets __BASH_MAKE_COMPLETION__ when it reads the targets.
ifeq ($(MAKELEVEL),0)
  COMMAND_LINE_VARIABLES := $(foreach variable,$(.VARIABLES),$(if $(findstring command line,$(origin $(variable))),$(variable)))
  UNKNOWN_COMMAND_LINE_VARIABLES := $(filter-out $(MAKE_OPTION_NAMES) CXX CXXFLAGS LDFLAGS __BASH_MAKE_COMPLETION__,\
    $(COMMAND_LINE_VARIABLES))
  ifneq ($(UNKNOWN_COMMAND_LINE_VARIABLES),)
    $(error make has no option $(UNKNOWN_COMMAND_LINE_VARIABLES). 'make help' lists the options. Use 'export' for a variable of another program, e.g. OMPI_CXX)
  endif
endif

# artisoptions.h is gitignored and must be supplied (normally as a symlink to a preset). Check up front
# to give one actionable message rather than a compiler error per translation unit. 'make clean' and 'make help'
# are exempt
BUILD_GOALS := $(strip $(filter-out clean help,$(if $(MAKECMDGOALS),$(MAKECMDGOALS),all)))
ifneq ($(BUILD_GOALS),)
  ifeq ($(wildcard artisoptions.h),)
    $(error make cannot find artisoptions.h. Symlink a compile-time option preset to artisoptions.h, e.g. 'ln -s artisoptions_classic.h artisoptions.h'. The symlink follows the changes of the preset. artisoptions_doc.md documents the options)
  endif
endif

# each option is exactly ON, OFF, or empty. The strip removes the spaces around a value, because the ifeq tests
# below compare the exact text.
$(foreach option,TESTMODE REPRODUCIBLE GPU OPENMP STDPAR FASTMATH OPTIMIZE ZSTD,\
  $(eval override $(option) := $(strip $($(option))))\
  $(if $(or $(filter-out ON OFF,$($(option))),$(filter-out 0 1,$(words $($(option))))),\
    $(error The value '$($(option))' of $(option) is incorrect. Set $(option) to ON or OFF)))

CXX := mpicxx
$(info $(CXX) version: $(shell $(CXX) --showme:version 2> /dev/null))
COMPILER_VERSION := $(shell $(CXX) --version 2> /dev/null)
ifneq ($(BUILD_GOALS),)
  ifeq ($(strip $(COMPILER_VERSION)),)
    $(error make cannot run '$(CXX) --version'. Install an MPI library that supplies mpicxx, e.g. Open MPI. On a cluster, load the module of the MPI library. The job scripts in scripts/ show the modules of some clusters. With Open MPI, OMPI_CXX must name an installed compiler)
  endif
endif
COMPILER_VERSION_NUMBER := $(shell $(CXX) -dumpfullversion -dumpversion | head -n1)
$(info $(COMPILER_VERSION))
CXX_STD := c++26

ifeq ($(shell uname -m),arm64)
	ARCH_FLAGS = -mcpu=native -mtune=native
else
	ARCH_FLAGS = -march=native
endif

COMPILER_NAME := unknown
CPU_ARCH := unknown
ifneq '' '$(findstring HIP version,$(COMPILER_VERSION))'
	COMPILER_NAME := hipcc
	# the C++26 operator delete declarations of libstdc++ conflict with the HIP device overloads in cuda_wrappers/new
	CXX_STD := c++23
	CXXFLAGS += -Wno-macro-redefined -Wno-unused-command-line-argument
else ifneq '' '$(findstring clang,$(COMPILER_VERSION))'
	COMPILER_NAME := clang
	CXXFLAGS += -Wunsafe-buffer-usage -Wno-unsafe-buffer-usage-in-libc-call -fsafe-buffer-usage-suggestions -Wno-unneeded-internal-declaration
	LDFLAGS += -Wno-unused-command-line-argument

	ifeq '' '$(findstring Apple,$(COMPILER_VERSION))'
		# Use lld only when it can link a trivial program. An older lld does not know every target that a
		# new macOS SDK lists in its TAPI files, and the link then fails with "unknown target".
		ifeq ($(shell echo 'int main(){}' | $(CXX) -fuse-ld=lld -x c++ - -o /dev/null >/dev/null 2>&1 && echo true), true)
			LDFLAGS += -fuse-ld=lld
		endif
	endif

define GET_ARCH_CMD
	$(CXX) $(ARCH_FLAGS) -### -c -x c++ /dev/null 2>&1 \
	| tr ' ' '\n' \
	| awk '/-target-cpu/ {getline; gsub(/"/,""); print; exit}'
endef
	CPU_ARCH := $(shell $(GET_ARCH_CMD))

# a gcc with the command name c++ can report "c++ (Ubuntu ...)", but it always reports the Free Software Foundation
else ifneq (,$(or $(findstring g++,$(COMPILER_VERSION)),$(findstring gcc,$(COMPILER_VERSION)),$(findstring Free Software Foundation,$(COMPILER_VERSION))))
	COMPILER_NAME := gcc
	MIN_GCC_VERSION := 14
	ifeq ($(shell expr $(firstword $(subst ., ,$(COMPILER_VERSION_NUMBER))) \< $(MIN_GCC_VERSION)),1)
		ifneq ($(BUILD_GOALS),)
$(error gcc $(COMPILER_VERSION_NUMBER) is older than the minimum version $(MIN_GCC_VERSION). Load a newer gcc. With Open MPI, you can also export OMPI_CXX with the name of a newer g++)
		endif
	endif
	CXXFLAGS += -Wno-psabi -Wno-interference-size
# 	CXXFLAGS += -Wsuggest-attribute=pure -Wsuggest-attribute=const
	CPU_ARCH := $(shell $(CXX) $(ARCH_FLAGS) -Q --help=target  | grep -- '-mtune=  ' | cut -f3)

else ifneq '' '$(findstring nvc++,$(COMPILER_VERSION))'
	COMPILER_NAME := nvhpc
	CXXFLAGS += -Minfo=accel
	# to use the pixi installed libstdc++
# 	CXXFLAGS += --gcc-toolchain=$(PWD)/.pixi/envs/default -Wl,-rpath,$(PWD)/.pixi/envs/default/lib

	ifneq ($(GCCTOOLCHAIN),)
		CXXFLAGS += --gcc-toolchain=$(GCCTOOLCHAIN)
	else ifneq (,$(shell hostname -A | grep .cosma.))
		CXXFLAGS += --gcc-toolchain=/cosma/local/gcc/14.1.0/
	else ifneq (,$(shell hostname -A | grep heavymetalgb10.mp.qub.ac.uk))
		CXXFLAGS += --gcc-toolchain=$(shell which g++-14)
	endif
	CPU_ARCH := $(shell g++ -march=native -Q --help=target | grep -- '-march=  ' | cut -f3)
else
$(warning Unknown compiler)
	COMPILER_NAME := unknown
endif

# -Werror must not make these two warnings an error: ARTIS controls neither the gcc installations
# on the host nor a libstdc++ pragma that the optimizer cannot apply. The probe drops an option
# that the compiler does not know, and is simply expanded because CXXFLAGS is recursive.
CLANG_NOERROR_OPTIONS := -Wno-error=gcc-install-dir-libstdcxx -Wno-error=pass-failed
ifneq (,$(filter $(COMPILER_NAME),hipcc clang))
	CLANG_NOERROR_ACCEPTED := $(strip $(foreach opt,$(CLANG_NOERROR_OPTIONS),\
		$(if $(shell $(CXX) $(opt) -Werror=unknown-warning-option -fsyntax-only -x c++ /dev/null > /dev/null 2>&1 && echo accepted),$(opt))))
	CXXFLAGS += $(CLANG_NOERROR_ACCEPTED)
endif

$(info detected compiler is $(COMPILER_NAME) $(COMPILER_VERSION_NUMBER))
$(info detected CPU is $(CPU_ARCH))

# Use a custom build directory for each combination of compiler, CPU architecture, make options, and content of
# artisoptions.h to avoid conflicts and ensure that the correct binaries are used
BUILD_DIR = build/$(COMPILER_NAME)-$(COMPILER_VERSION_NUMBER)_$(CPU_ARCH)

# -UNDEBUG keeps assert_always() active when the environment CXXFLAGS holds -DNDEBUG
CXXFLAGS += -std=$(CXX_STD) -UNDEBUG $(ARCH_FLAGS) -Wall -Wextra -Wpedantic -Wredundant-decls -Wno-unused-parameter -Wsign-compare -Wshadow -isystem third_party

# generate and use .d header dependency files, so that header edits trigger recompilation of the
# objects that include them (every compiler, including nvc++, supports these GCC-style options)
CXXFLAGS += -MD -MP

ifneq ($(COMPILER_NAME),nvhpc)
	CXXFLAGS += -Wunused-macros -Werror -Wextra-semi -Wno-unknown-pragmas -Wno-error=cast-function-type -Wno-unused-function
endif

ifeq ($(REPRODUCIBLE),ON)
	CXXFLAGS += -DREPRODUCIBLE=true -ffp-contract=off -DEIGEN_DONT_VECTORIZE
	BUILD_DIR := $(BUILD_DIR)_reproducible
	override FASTMATH := OFF
endif

# CXXFLAGS += -DUSE_SIMPSON_INTEGRATOR

ifeq ($(GPU),ON)
	ifeq ($(filter ON,$(STDPAR) $(OPENMP)),)
    $(error GPU=ON needs STDPAR=ON or OPENMP=ON, because a build without them runs on the CPU)
	endif
	ifeq ($(COMPILER_NAME),hipcc)
		ifneq ($(STDPAR),ON)
      $(error GPU=ON with hipcc needs STDPAR=ON, because the Makefile gives hipcc no OpenMP flags)
		endif
	endif
	CXXFLAGS += -DGPU_ON -DUSE_SIMPSON_INTEGRATOR -U_GLIBCXX_ASSERTIONS
	BUILD_DIR := $(BUILD_DIR)_gpu
endif

ifeq ($(OPENMP),ON)
	ifeq ($(STDPAR),ON)
    $(error cannot combine OPENMP and STDPAR)
	endif
	BUILD_DIR := $(BUILD_DIR)_openmp

	ifeq ($(COMPILER_NAME),nvhpc)
		ifeq ($(GPU),ON)
			CXXFLAGS += -mp=gpu
		else
			CXXFLAGS += -mp
		endif
	else ifeq ($(COMPILER_NAME),clang)
		CXXFLAGS += -Xpreprocessor -fopenmp
		LDFLAGS += -lomp
	else ifeq ($(COMPILER_NAME),gcc)
		CXXFLAGS += -fopenmp
	endif
endif

ifeq ($(STDPAR),ON)
	CXXFLAGS += -DSTDPAR_ON=true
	BUILD_DIR := $(BUILD_DIR)_stdpar

	ifeq ($(COMPILER_NAME),nvhpc)
		ifeq ($(GPU),ON)
			CXXFLAGS += -stdpar=gpu
		else
			CXXFLAGS += -stdpar=multicore
		endif
	else ifeq ($(COMPILER_NAME),hipcc)
		CXXFLAGS += -fexperimental-library
		ifeq ($(GPU),ON)
			# MI300
			CXXFLAGS += --offload-arch=gfx942 -fgpu-rdc --hipstdpar
		endif
	else ifeq ($(COMPILER_NAME),clang)
		CXXFLAGS += -fexperimental-library
		# LDFLAGS += -ltbb
		# LDFLAGS += -Xlinker -debug_snapshot

	else ifeq ($(COMPILER_NAME),gcc)
		LDFLAGS += -ltbb
	endif
endif

ifeq ($(COMPILER_NAME),nvhpc)
	ifeq ($(GPU),ON)
			# ccnative selects the compute capability of the GPU of the host. A host that has no GPU
			# gives a warning and the default value, which changes with the SDK. GPUARCH selects a
			# compute capability, e.g. GPUARCH=80, and makes the result independent of the host.
			ifeq ($(GPUARCH),)
				CXXFLAGS += -gpu=mem:unified -gpu=ccnative
			else
				CXXFLAGS += -gpu=mem:unified -gpu=cc$(GPUARCH)
				BUILD_DIR := $(BUILD_DIR)_cc$(GPUARCH)
			endif
			CXXFLAGS += -Minfo=stdpar,accel
# 			CXXFLAGS += -gpu=debug -g
# 			CXXFLAGS += -gpu=maxregcount:64
$(info to debug, run mpirun -np 1 compute-sanitizer --tool memcheck ./artis/sn3d)
	endif
endif

ifeq ($(shell uname -s),Darwin)
# 	macOS
	CXXFLAGS += -fno-omit-frame-pointer -g
	# gcc
	# CXXFLAGS += -fopt-info-vec-missed
	# clang
	# CXXFLAGS += -Rpass=loop-vectorize
	# CXXFLAGS += -Rpass-missed=loop-vectorize
	# CXXFLAGS += -Rpass-analysis=loop-vectorize
endif

# libzstd is optional. With it, the programs read a compressed input file, e.g. model.txt.zst, when the
# plain file is absent, and write the .out files compressed. ZSTD=OFF ignores the library, ZSTD=ON
# needs it, and an empty value uses it when the probe finds it. pkg-config gives the flags of a
# library outside the default paths, e.g. from Homebrew, and a plain -lzstd is the fallback. The probe
# compiles and links a small program that calls the API of zstd 1.4.0, which the code needs. The
# octal escape \043 is the # of the include line, because make reads a # as a comment. The probe
# takes LDFLAGS, because some hosts need e.g. -rpath-link for the MPI library. The probe takes CXXFLAGS, so
# that it finds zstd.h only if the compile commands find it. It omits -MD, -MP, and -g, because they write more
# files. It omits -Werror, because a warning does not show that the library is absent.
ifneq ($(ZSTD),OFF)
	ZSTD_CXXFLAGS := $(patsubst -I%,-isystem%,$(shell pkg-config --cflags libzstd 2>/dev/null))
	ZSTD_LDFLAGS := $(shell pkg-config --libs libzstd 2>/dev/null)
	ifeq ($(ZSTD_LDFLAGS),)
		ZSTD_LDFLAGS := -lzstd
	endif
	# the process ID of make keeps the files of two makes at the same time apart
	ZSTD_PROBE_SRC := $(BUILD_DIR)/zstdprobe_$(shell echo $$PPID).cc
$(shell mkdir -p $(BUILD_DIR))
$(shell printf '\043include <zstd.h>\nint main() { ZSTD_CCtx* cctx = ZSTD_createCCtx(); ZSTD_CCtx_setParameter(cctx, ZSTD_c_compressionLevel, 3); ZSTD_inBuffer in = {nullptr, 0, 0}; ZSTD_outBuffer out = {nullptr, 0, 0}; return ZSTD_compressStream2(cctx, &out, &in, ZSTD_e_end) == 0; }\n' > $(ZSTD_PROBE_SRC))
	ZSTD_FOUND := $(shell $(CXX) $(filter-out -MD -MP -g -Werror,$(CXXFLAGS)) $(ZSTD_CXXFLAGS) $(ZSTD_PROBE_SRC) $(LDFLAGS) $(ZSTD_LDFLAGS) -o $(ZSTD_PROBE_SRC).out > /dev/null 2>&1 && echo true)
$(shell rm -f $(ZSTD_PROBE_SRC) $(ZSTD_PROBE_SRC).out)
	ifeq ($(ZSTD_FOUND),true)
		CXXFLAGS += -DUSE_ZSTD $(ZSTD_CXXFLAGS)
		LDFLAGS += $(ZSTD_LDFLAGS)
		BUILD_DIR := $(BUILD_DIR)_zstd
$(info libzstd found: the programs read .zst input files and write .zst output files)
	else ifeq ($(ZSTD),ON)
    $(error ZSTD=ON, but the probe does not find libzstd 1.4.0 or later. Install the development package of zstd, or export PKG_CONFIG_PATH)
	else
$(info libzstd not found: the programs read and write plain files only. Set ZSTD=OFF to skip the probe)
	endif
endif

ifneq ($(MAX_NODE_SIZE),)
	CXXFLAGS += -DMAX_NODE_SIZE=$(MAX_NODE_SIZE)
	# must be in the build directory name like every other option that changes CXXFLAGS
	BUILD_DIR := $(BUILD_DIR)_maxnodesize$(MAX_NODE_SIZE)
endif

# The flags of TESTMODE=ON. compile_commands.json always uses them, also when the build does
# not, so that clangd and clang-tidy examine the body of each assert_testmodeonly() macro.
TESTMODE_CXXFLAGS := -DTESTMODE=true

TESTMODE_CXXFLAGS += -fno-omit-frame-pointer -g

TESTMODE_CXXFLAGS += -D_GLIBCXX_ASSERTIONS
# TESTMODE_CXXFLAGS += -D_GLIBCXX_DEBUG
# TESTMODE_CXXFLAGS += -D_GLIBCXX_DEBUG_BACKTRACE

# TESTMODE_CXXFLAGS += -D_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_FAST
TESTMODE_CXXFLAGS += -D_LIBCPP_HARDENING_MODE=_LIBCPP_HARDENING_MODE_EXTENSIVE -DEIGEN_MAX_ALIGN_BYTES=0

TESTMODE_CXXFLAGS += -fsanitize=undefined,address

ifeq ($(TESTMODE),ON)
	CXXFLAGS += $(TESTMODE_CXXFLAGS)

	BUILD_DIR := $(BUILD_DIR)_testmode
endif

ifeq ($(OPTIMIZE),OFF)
	BUILD_DIR := $(BUILD_DIR)_optimizeoff
	CXXFLAGS += -O0 -DEIGEN_FAST_MATH=0
else
	CXXFLAGS += -O3

	ifeq ($(COMPILER_NAME),clang)
		CXXFLAGS += -flto=thin
	else ifeq ($(COMPILER_NAME),gcc)
		CXXFLAGS += -flto=auto -pipe
	endif

	ifeq ($(FASTMATH),OFF)
		BUILD_DIR := $(BUILD_DIR)_nofastmath
		CXXFLAGS += -DEIGEN_FAST_MATH=0
	else
		ifeq ($(COMPILER_NAME),nvhpc)
			CXXFLAGS += -fast
		else
			CXXFLAGS += -ffast-math -funsafe-math-optimizations -fno-finite-math-only
		endif
	endif
endif

# The checksum of the content of artisoptions.h, which cksum reads through a symlink. The builds of different
# presets then coexist, and a change of the preset or of an option value compiles all objects in a new folder.
ARTISOPTIONS_CHECKSUM := $(firstword $(shell cksum artisoptions.h 2> /dev/null))
BUILD_DIR := $(BUILD_DIR)_options$(ARTISOPTIONS_CHECKSUM)

# profile-guided optimisation (gcc and clang):
#   1. build with 'make PGO=GENERATE', then run a representative simulation to collect profile data
#      (written into the build directory)
#   2. clang only: merge the raw profiles with
#      llvm-profdata merge -output=<build dir>/default.profdata <build dir>/*.profraw
#   3. rebuild with 'make PGO=USE' (switching phase automatically discards the instrumented objects)
ifneq ($(PGO),)
  ifeq ($(filter $(PGO),GENERATE USE),)
    $(error bad value for PGO option. Should be GENERATE or USE)
  endif
  ifeq ($(filter $(COMPILER_NAME),gcc clang),)
    $(error PGO is only supported for gcc and clang)
  endif

  BUILD_DIR := $(BUILD_DIR)_pgo

  # the profile output path is embedded in the binary and resolved against the runtime working
  # directory, so it must be absolute for profiles to land in the build directory
  PGO_PROFDIR := $(abspath $(BUILD_DIR))

  ifeq ($(PGO),GENERATE)
      CXXFLAGS += -fprofile-generate="$(PGO_PROFDIR)" -fprofile-update=prefer-atomic
  else
    ifeq ($(COMPILER_NAME),clang)
      $(shell llvm-profdata merge -output="$(PGO_PROFDIR)/default.profdata" "$(PGO_PROFDIR)/"*.profraw)
      CXXFLAGS += -fprofile-use="$(PGO_PROFDIR)/default.profdata"
#       CXXFLAGS += -Wno-profile-instr-unprofiled -Wno-profile-instr-out-of-date
    else
      CXXFLAGS += -fprofile-use="$(PGO_PROFDIR)" -fprofile-correction
    endif
  endif

  # instrumented and optimised objects cannot be mixed, so start clean when the phase changes
  ifneq ($(shell cat $(BUILD_DIR)/pgo_phase 2>/dev/null),$(PGO))
    $(shell mkdir -p $(BUILD_DIR))
    $(shell rm -f $(BUILD_DIR)/*.o $(BUILD_DIR)/*.d $(BUILD_DIR)/sn3d $(BUILD_DIR)/sn3dwhole $(BUILD_DIR)/exspec)
    $(shell echo $(PGO) > $(BUILD_DIR)/pgo_phase)
  endif
endif

.ONESHELL:
# the shell command and the C++ string literal must not see a quote, a backslash, a dollar, or a backtick
text_without_quotes_and_escapes = $(subst ",,$(subst \,,$(subst `,,$(subst $$,,$(1)))))
define version_cc
extern const char* const GIT_VERSION = \"$(call text_without_quotes_and_escapes,$(shell git describe --dirty --always --tags))\";
extern const char* const GIT_BRANCH = \"$(call text_without_quotes_and_escapes,$(shell git symbolic-ref --short HEAD 2>/dev/null || git rev-parse --short HEAD ))\";
extern const char* const GIT_STATUS = \"$(call text_without_quotes_and_escapes,$(shell git status --short))\";
extern const char* const ARTISOPTIONS_SYMLINK_TARGET = \"$(call text_without_quotes_and_escapes,$(or $(shell readlink artisoptions.h 2> /dev/null),unknown because artisoptions.h is not a symlink))\";
extern const char* const COMPILER_VERSION_LINE = \"$(call text_without_quotes_and_escapes,$(shell $(CXX) --version 2> /dev/null | awk 'NF { print; exit }'))\";
extern const char* const COMPILE_FLAGS = \"$(call text_without_quotes_and_escapes,$(CXXFLAGS))\";
endef

# the lines of artisoptions.h without the comment lines, the preprocessor lines, the blank lines, and the carriage
# returns. A raw string literal holds them, so no character needs an escape. With LC_ALL=C, BSD tr and sed accept
# every byte.
ARTISOPTIONS_LINES_CMD := LC_ALL=C tr -d '\r' < artisoptions.h | LC_ALL=C sed -e '/^[[:space:]]*\/\//d' -e '/^[[:space:]]*\#/d' -e '/^[[:space:]]*$$/d'

# the lines of the preset that differ from the git commit HEAD, without the diff headers. diff reads the file, because
# an index flag of git can hide an edit from git diff. A change of only the line ends gives the text none. If git does
# not track the file, a symlink artisoptions_base.h next to it can name the committed preset of the comparison. The
# copypreset function of tests/setupfuncs.sh makes this symlink for the options of each test.
UNCOMMITTED_PRESET_EDITS_CMD := preset=$$(readlink -f artisoptions.h || readlink artisoptions.h || echo artisoptions.h); \
  preset_shown=$${preset\#"$$(pwd -P)/"}; \
  preset_without_carriage_returns="$(BUILD_DIR)/preset_without_carriage_returns_$$$$.h"; \
  committed_name=$$(git -c core.quotePath=false ls-tree --full-name --name-only HEAD -- "$$preset"); \
  base_link="$$(dirname "$$preset")/artisoptions_base.h"; \
  if ! git rev-parse --verify --quiet HEAD > /dev/null; then \
    echo 'unknown, because git cannot read a commit of the source folder'; \
  elif ! preset_text=$$(LC_ALL=C tr -d '\r' < "$$preset"); then \
    echo 'unknown, because make cannot read artisoptions.h'; \
  else \
    if [ -n "$$committed_name" ] && [ "$$(readlink artisoptions.h | sed 's|^\./||')" != "$$committed_name" ]; then \
      printf 'the lines compare the committed version of %s\n' "$$committed_name"; \
    elif [ -z "$$committed_name" ] && [ -L "$$base_link" ] && base_preset=$$(readlink -f "$$base_link") && \
        [ -f "$$base_preset" ]; then \
      committed_name=$$(git -c core.quotePath=false ls-tree --full-name --name-only HEAD -- "$$base_preset"); \
      if [ -n "$$committed_name" ]; then \
        printf 'git has no committed version of %s, so the lines compare it with its base preset %s\n' \
          "$$preset_shown" "$$committed_name"; \
      fi; \
    fi; \
    if [ -z "$$committed_name" ] && [ -L "$$base_link" ]; then \
      printf 'unknown, because git has no committed version of %s or of the target of artisoptions_base.h\n' \
        "$$preset_shown"; \
    elif [ -z "$$committed_name" ]; then \
      printf 'unknown, because git has no committed version of %s\n' "$$preset_shown"; \
    elif ! committed_text=$$(git cat-file blob "HEAD:$$committed_name"); then \
      echo 'unknown, because git cannot read the committed version of the preset'; \
    elif [ "$$preset_text" = "$$committed_text" ]; then \
      echo none; \
    else \
      printf '%s\n' "$$preset_text" > "$$preset_without_carriage_returns"; \
      edits=$$(printf '%s\n' "$$committed_text" | LC_ALL=C diff -U0 - "$$preset_without_carriage_returns"); \
      if [ $$? -eq 1 ]; then \
        printf '%s\n' "$$edits" | LC_ALL=C sed -e 1,2d -e '/^@@/d'; \
      else \
        echo 'unknown, because diff cannot compare the preset with its committed version'; \
      fi; \
    fi; \
  fi; \
  rm -f "$$preset_without_carriage_returns"

$(shell mkdir -p $(BUILD_DIR))
$(info build directory: $(BUILD_DIR))

# the git metadata changes at almost every git operation. version.h declares the strings and stays
# the same, and this generated file holds the definitions. Only this small file compiles again,
# and not sn3d.cc and exspec.cc. The file is in the build folder, because it holds the options of that folder.
VERSION_CC := $(BUILD_DIR)/version.cc
# the process ID of make keeps the files of two makes at the same time apart
VERSION_CC_TMP := $(VERSION_CC).$(shell echo $$PPID).tmp
$(shell { printf '\043include <string_view>\n'; \
  echo "$(version_cc)"; \
  printf 'extern const std::string_view ARTISOPTIONS_LINES = R"artisoptions\050\n'; \
  { $(ARTISOPTIONS_LINES_CMD); } 2> /dev/null; \
  printf '\051artisoptions";\n'; \
  printf 'extern const std::string_view UNCOMMITTED_PRESET_EDITS = R"artisoptions\050'; \
  { $(UNCOMMITTED_PRESET_EDITS_CMD); } 2> /dev/null; \
  printf '\051artisoptions";\n'; } > $(VERSION_CC_TMP))

ifneq ($(shell cmp -s $(VERSION_CC) $(VERSION_CC_TMP) || echo differ),)
  $(info updating $(VERSION_CC))
  $(shell mv $(VERSION_CC_TMP) $(VERSION_CC))
else
  $(shell rm $(VERSION_CC_TMP))
endif

# the sources of all three programs, without the generated version.cc. sn3d.cc, exspec.cc, and unittests.cc
# have main() defined, so they are not here. Add a new source file to this list.
common_files := \
	chargetransfer.cc \
	decay.cc \
	gammapkt.cc \
	grid.cc \
	grid_geometry.cc \
	grid_modelinput.cc \
	input.cc \
	kpkt.cc \
	ltepop.cc \
	macroatom.cc \
	mpi_logging.cc \
	nltepop.cc \
	nonthermal.cc \
	packet.cc \
	radfield.cc \
	ratecoeff.cc \
	rpkt.cc \
	spectrum_lightcurve.cc \
	stats.cc \
	thermalbalance.cc \
	update_grid.cc \
	update_packets.cc \
	vpkt.cc

sn3d_files = $(common_files) sn3d.cc
sn3d_objects = $(addprefix $(BUILD_DIR)/,$(sn3d_files:.cc=.o) version.o)
sn3d_dep = $(sn3d_objects:%.o=%.d)

exspec_files = $(common_files) exspec.cc
exspec_objects = $(addprefix $(BUILD_DIR)/,$(exspec_files:.cc=.o) version.o)
exspec_dep = $(exspec_objects:%.o=%.d)

unittests_files = $(common_files) unittests.cc
unittests_objects = $(addprefix $(BUILD_DIR)/,$(unittests_files:.cc=.o) version.o)
unittests_dep = $(unittests_objects:%.o=%.d)

all: sn3d exspec

# The name of the build folder holds the checksum of artisoptions.h, so an object needs no comparison with the
# timestamp of that file. The sed command removes the file from the prerequisites that the compiler wrote.
# An object from a different content of artisoptions.h must not stay in this folder, so the recipe compares the
# checksum again after the compile.
$(BUILD_DIR)/%.o: %.cc Makefile
	$(CXX) $(CXXFLAGS) -c $< -o $@ || exit 1
	@set -- $$(cksum artisoptions.h); [ "$$1" = "$(ARTISOPTIONS_CHECKSUM)" ] || { rm -f $@; echo "error: artisoptions.h changed during the build. Run make again" >&2; exit 1; }
	if [ -f $(@:.o=.d) ]; then sed -i.bak -e 's| artisoptions\.h | |' -e 's| artisoptions\.h$$||' $(@:.o=.d) && rm -f $(@:.o=.d).bak; fi

$(BUILD_DIR)/version.o: $(VERSION_CC) Makefile
	$(CXX) $(CXXFLAGS) -c $< -o $@

# runs the same check as CI, over sn3d, exspec, and unittests
check: compile_commands.json
	@test -f compile_commands.json || { echo 'error: no compile_commands.json. python3 makes it'; exit 1; }
	run-clang-tidy

# clangd and clang-tidy read compile_commands.json. Each entry must name the compiler that
# $(CXX) calls, because clang-tidy finds its resource directory from that name. See
# "Linting and formatting" in AGENTS.md. Open MPI and MPICH both print the full command
# with -show. Every build reads these variables, so ':=' keeps the probe to one call.
CDB_PYTHON := $(shell command -v python3)
CDB_SHOW := $(shell $(CXX) -show 2>/dev/null)
CDB_CXX := $(shell command -v $(firstword $(CDB_SHOW)))
CDB_INCFLAGS := $(patsubst -I%,-isystem%,$(filter -I%,$(CDB_SHOW)))
CDB_SRC = $(sort $(sn3d_files) $(exspec_files) $(unittests_files))
# the database always uses TESTMODE=ON, so add those flags when the build does not have them
CDB_CXXFLAGS = $(CXXFLAGS) $(if $(filter ON,$(TESTMODE)),,$(TESTMODE_CXXFLAGS))

# Each build writes the database. The content comes from the make options and not from a file
# that make can examine, so the target is .PHONY. The recipe replaces the file only when the
# content changes.
# clangd therefore reads the files again only after a real change.
# make clean keeps the database, because clangd reads it and compiles nothing.
# The build needs only a compiler and MPI, so an absent python3 gives a message and no error.
# The clang tools need python3, and the check target stops if the database is absent.
.PHONY: compile_commands.json
compile_commands.json:
ifeq ($(CDB_PYTHON),)
	@echo '$@: python3 is absent, so make writes no compilation database'
else ifeq ($(CDB_CXX),)
	@echo '$@: "$(CXX) -show" does not name the compiler, so make writes no compilation database'
else
	@CDB_CXX='$(CDB_CXX)' CDB_FLAGS='$(CDB_INCFLAGS) $(CDB_CXXFLAGS)' CDB_SRC='$(CDB_SRC)' \
		$(CDB_PYTHON) -c 'import json,os,shlex,sys; args=[os.environ["CDB_CXX"],*shlex.split(os.environ["CDB_FLAGS"])]; json.dump([{"directory":os.getcwd(),"arguments":[*args,"-c",src],"file":src} for src in os.environ["CDB_SRC"].split()],sys.stdout,indent=1)' > $@.tmp || exit 1
	@if cmp -s $@.tmp $@; then rm -f $@.tmp; else mv $@.tmp $@; echo '$@: $(words $(CDB_SRC)) entries for $(CDB_CXX)'; fi
endif

$(BUILD_DIR)/sn3d: $(sn3d_objects)
	$(CXX) $(CXXFLAGS) $(sn3d_objects) $(LDFLAGS) -o $(BUILD_DIR)/sn3d
-include $(sn3d_dep)

# "ln -sf" gives "Invalid cross-device link" on an NFS folder, so remove first.
sn3d: $(BUILD_DIR)/sn3d compile_commands.json
	rm -f sn3d && ln -s $(BUILD_DIR)/sn3d sn3d

$(BUILD_DIR)/sn3dwhole: $(sn3d_files) $(VERSION_CC) $(wildcard $(filter %.h,$(wildcard *.h))) Makefile
	$(CXX) $(CXXFLAGS) $(sn3d_files) $(VERSION_CC) $(LDFLAGS) -o $(BUILD_DIR)/sn3dwhole

sn3dwhole: $(BUILD_DIR)/sn3dwhole compile_commands.json
	rm -f sn3d && ln -s $(BUILD_DIR)/sn3dwhole sn3d

$(BUILD_DIR)/exspec: $(exspec_objects)
	$(CXX) $(CXXFLAGS) $(exspec_objects) $(LDFLAGS) -o $(BUILD_DIR)/exspec
-include $(exspec_dep)

exspec: $(BUILD_DIR)/exspec compile_commands.json
	rm -f exspec && ln -s $(BUILD_DIR)/exspec exspec

$(BUILD_DIR)/unittests: $(unittests_objects)
	$(CXX) $(CXXFLAGS) $(unittests_objects) $(LDFLAGS) -o $(BUILD_DIR)/unittests
-include $(unittests_dep)

unittests: $(BUILD_DIR)/unittests compile_commands.json
	rm -f unittests && ln -s $(BUILD_DIR)/unittests unittests

.PHONY: clean sn3d sn3dwhole exspec unittests check

clean:
	rm -rf sn3d exspec unittests build

endif
