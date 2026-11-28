#!/usr/bin/env bash
#
# compile.sh -- build the MCMD executable.
#
# Can be run from anywhere (it locates the source tree itself). The binary is
# written to <repo>/mcmd and, by default, linked onto your PATH.
#
# USAGE
#   bash compile.sh [TYPE] [VARIANT] [OPTIONS]
#
# TYPE (default: cpu)
#   cpu      serial build with g++ (or $CXX)
#   omp      OpenMP build (use `omp N` in mcmd.inp to set threads)
#   gpu      CUDA build with nvcc
#   icpu     serial build with the Intel compiler (icpx, falls back to icpc)
#   cmake    serial build through CMake (out-of-source, in <repo>/build)
#   mpi      not implemented in MCMD
#
# VARIANT (optional, depends on TYPE)
#   native   -march=native and aggressive inlining (alias: linux)
#   O3       plain -O3 instead of -Ofast (IEEE-compliant floating point)
#   debug    -O0 -g with warnings
#   asan     -O1 -g with AddressSanitizer + UBSan (for hunting memory bugs)
#   windows  defines WINDOWS (cpu/gpu; needs gcc via MSYS2/Cygwin or nvcc)
#   circe | bridges   legacy HPC cluster profiles (load modules first)
#
# OPTIONS
#   --no-path         do not add mcmd to PATH after building
#   --path-only       skip compilation; only (re)do the PATH setup
#   --unpath          remove the PATH symlink / shell-rc entry and exit
#   --bindir DIR      where to place the mcmd symlink (default: ~/.local/bin)
#   --test [ARGS]     run the test suite after building (remaining args go to
#                     tests/run_tests.py, e.g. --test --tier full -j 4)
#   -j N              parallel jobs for the cmake build (default: nproc)
#   -h, --help        show this help
#
# ENVIRONMENT
#   CXX, NVCC         compiler overrides (defaults: g++, nvcc)
#   EXTRA_CXXFLAGS    extra flags appended to every compile command
#
# EXAMPLES
#   bash compile.sh                    # serial, -Ofast, add to PATH
#   bash compile.sh cpu native         # tuned for this machine
#   bash compile.sh omp native --test  # OpenMP build, then run quick tests
#   bash compile.sh cpu asan --no-path # sanitizer build for debugging
#   bash compile.sh --path-only        # just put an existing build on PATH
#
# Windows (MSVC, from a Developer Command Prompt):
#   cl /EHsc /O2 src\main.cpp /D "WINDOWS" /Fe mcmd.exe
#
set -eo pipefail   # (no -u: macOS ships bash 3.2, where empty arrays trip it)

# ---------------------------------------------------------------- locations
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
SRC_DIR="$REPO_DIR/src"
OUT="$REPO_DIR/mcmd"

# ---------------------------------------------------------------- helpers
if [[ -t 1 ]]; then
    C_RED=$'\e[31m'; C_GRN=$'\e[32m'; C_YLW=$'\e[33m'; C_BLD=$'\e[1m'; C_RST=$'\e[0m'
else
    C_RED=""; C_GRN=""; C_YLW=""; C_BLD=""; C_RST=""
fi
info() { printf '%s==>%s %s\n' "$C_BLD" "$C_RST" "$*"; }
warn() { printf '%sWARNING:%s %s\n' "$C_YLW" "$C_RST" "$*" >&2; }
die()  { printf '%sERROR:%s %s\n' "$C_RED" "$C_RST" "$*" >&2; exit 1; }
usage() { sed -n '2,/^set -eo/p' "${BASH_SOURCE[0]}" | sed '$d' | sed 's/^# \{0,1\}//'; }
have() { command -v "$1" >/dev/null 2>&1; }
ncpu() { nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 2; }

# ---------------------------------------------------------------- arguments
TYPE=""; VARIANT=""; DO_PATH=1; DO_BUILD=1; DO_TEST=0; UNPATH=0
BIN_DIR="${MCMD_BIN_DIR:-$HOME/.local/bin}"
JOBS="$(ncpu)"; TEST_ARGS=()

while [[ $# -gt 0 ]]; do
    case "$1" in
        -h|--help)   usage; exit 0 ;;
        --no-path)   DO_PATH=0 ;;
        --path-only) DO_BUILD=0 ;;
        --unpath)    UNPATH=1 ;;
        --bindir)    [[ $# -ge 2 ]] || die "--bindir needs a directory"; BIN_DIR="$2"; shift ;;
        -j)          [[ $# -ge 2 ]] || die "-j needs a number"; JOBS="$2"; shift ;;
        -j*)         JOBS="${1#-j}" ;;
        --test)      DO_TEST=1; shift; TEST_ARGS=("$@"); break ;;
        -*)          die "unknown option '$1' (see --help)" ;;
        *)
            if   [[ -z "$TYPE"    ]]; then TYPE="$1"
            elif [[ -z "$VARIANT" ]]; then VARIANT="$1"
            else die "unexpected argument '$1' (see --help)"; fi ;;
    esac
    shift
done
TYPE="${TYPE:-cpu}"
[[ "$VARIANT" == "linux" ]] && VARIANT="native"   # backward compatibility

case "$TYPE" in
    cpu|omp|gpu|icpu|cmake|mpi) ;;
    *) die "invalid build type '$TYPE'. Valid: cpu omp gpu icpu cmake mpi (see --help)" ;;
esac

OS="$(uname -s)"

# ---------------------------------------------------------------- PATH setup
RC_BEGIN="# >>> mcmd PATH (added by mcmd/src/compile.sh) >>>"
RC_END="# <<< mcmd PATH <<<"

shell_rc_files() {
    # The rc file(s) for the user's login shell. Both bash files on macOS,
    # where Terminal starts login shells that read ~/.bash_profile.
    case "$(basename "${SHELL:-bash}")" in
        zsh)  echo "$HOME/.zshrc" ;;
        fish) echo "$HOME/.config/fish/config.fish" ;;
        bash) if [[ "$OS" == "Darwin" ]]; then echo "$HOME/.bash_profile"; else echo "$HOME/.bashrc"; fi ;;
        *)    echo "$HOME/.profile" ;;
    esac
}

on_path() {  # is directory $1 in $PATH?
    case ":$PATH:" in *":$1:"*) return 0 ;; *) return 1 ;; esac
}

resolve() {  # portable realpath
    if have realpath; then realpath "$1" 2>/dev/null || echo "$1"
    else (cd "$(dirname "$1")" && echo "$(pwd -P)/$(basename "$1")"); fi
}

add_to_path() {
    [[ -x "$OUT" ]] || die "no executable at $OUT -- build first"
    if [[ "$OS" == MINGW* || "$OS" == CYGWIN* || "$OS" == MSYS* ]]; then
        warn "Windows shell detected; skipping PATH setup. Add $REPO_DIR to PATH via System Settings."
        return 0
    fi

    # 1. Already resolvable to this very binary? Nothing to do.
    local current
    current="$(command -v mcmd 2>/dev/null || true)"
    if [[ -n "$current" && "$(resolve "$current")" == "$(resolve "$OUT")" ]]; then
        info "mcmd is already on PATH ($current)"
        return 0
    fi

    # 2. Symlink into BIN_DIR (never clobber a real file someone else put there).
    mkdir -p "$BIN_DIR"
    local link="$BIN_DIR/mcmd"
    if [[ -e "$link" && ! -L "$link" ]]; then
        warn "$link exists and is not a symlink; leaving it alone. Remove it or use --bindir."
        return 0
    fi
    ln -sfn "$OUT" "$link"
    info "linked $link -> $OUT"

    # 3. Make sure BIN_DIR itself is on PATH (idempotent rc-file block).
    if ! on_path "$BIN_DIR"; then
        local rc; rc="$(shell_rc_files)"
        mkdir -p "$(dirname "$rc")"; touch "$rc"
        if grep -qF "$RC_BEGIN" "$rc"; then
            info "$rc already has the mcmd PATH block"
        else
            # Write $HOME literally when possible so the rc file stays portable.
            local shown="$BIN_DIR"
            [[ "$BIN_DIR" == "$HOME"/* ]] && shown="\$HOME${BIN_DIR#"$HOME"}"
            {
                echo ""
                echo "$RC_BEGIN"
                if [[ "$rc" == *config.fish ]]; then
                    echo "fish_add_path -g \"$shown\""
                else
                    echo "case \":\$PATH:\" in *\":$shown:\"*) ;; *) export PATH=\"$shown:\$PATH\" ;; esac"
                fi
                echo "$RC_END"
            } >> "$rc"
            info "added $BIN_DIR to PATH in $rc"
        fi
        echo "    Open a new terminal, or run:  source $rc"
    elif [[ -n "$current" ]]; then
        # BIN_DIR is on PATH but another mcmd earlier on PATH would win.
        local first; first="$(command -v mcmd)"
        [[ "$(resolve "$first")" != "$(resolve "$OUT")" ]] && \
            warn "another mcmd shadows this one: $first (earlier on PATH than $BIN_DIR)"
    fi
    hash -r 2>/dev/null || true
}

remove_from_path() {
    local link="$BIN_DIR/mcmd"
    if [[ -L "$link" && "$(resolve "$link")" == "$(resolve "$OUT")" ]]; then
        rm -f "$link"; info "removed $link"
    fi
    local rc; rc="$(shell_rc_files)"
    if [[ -f "$rc" ]] && grep -qF "$RC_BEGIN" "$rc"; then
        local tmp; tmp="$(mktemp)"
        awk -v b="$RC_BEGIN" -v e="$RC_END" '$0==b{skip=1;next} $0==e{skip=0;next} !skip' "$rc" > "$tmp"
        cat "$tmp" > "$rc"; rm -f "$tmp"
        info "removed mcmd PATH block from $rc"
    fi
}

if [[ $UNPATH -eq 1 ]]; then remove_from_path; exit 0; fi

# ---------------------------------------------------------------- build
CXX="${CXX:-g++}"
NVCC="${NVCC:-nvcc}"
read -r -a EXTRA <<< "${EXTRA_CXXFLAGS:-}"
BASE=(-std=c++11 -I"$SRC_DIR")
FAST=(-Ofast)
TUNED=(-Ofast -march=native -funroll-loops -finline-limit=10000 -fexpensive-optimizations -frename-registers)
GITREV="$(git -C "$REPO_DIR" rev-parse --short HEAD 2>/dev/null || echo unknown)"

flags_for_variant() {  # sets FLAGS for cpu/omp builds
    case "$VARIANT" in
        ""|default) FLAGS=("${FAST[@]}") ;;
        native)     FLAGS=("${TUNED[@]}") ;;
        O3)         FLAGS=(-O3) ;;
        debug)      FLAGS=(-O0 -g -Wall -Wextra) ;;
        asan)       FLAGS=(-O1 -g -fno-omit-frame-pointer "-fsanitize=address,undefined") ;;
        windows)    FLAGS=("${FAST[@]}" -DWINDOWS) ;;
        circe|bridges)
            load_cluster_modules
            # circe has heterogeneous nodes, so don't tune for the login node
            if [[ "$VARIANT" == "circe" ]]; then FLAGS=(-Ofast -funroll-loops -finline-limit=10000)
            else FLAGS=("${TUNED[@]}"); fi ;;
        *) die "variant '$VARIANT' is not valid for type '$TYPE' (see --help)" ;;
    esac
}

load_cluster_modules() {
    if ! type module >/dev/null 2>&1; then
        warn "'module' command not available; load your compiler modules before running this script."
        return 0
    fi
    module purge
    case "$TYPE:$VARIANT" in
        cpu:circe|omp:circe) module load compilers/gcc/6.2.0 ;;
        cpu:bridges)         module load gcc/6.3.0 ;;
        gpu:circe)           module load compilers/gcc/4.9.4 apps/cuda/7.5 ;;
        icpu:bridges)        module load icc/16.0.3 ;;
    esac
}

openmp_flags() {  # sets OMPFLAGS; Apple clang needs libomp from Homebrew
    if [[ "$OS" == "Darwin" ]] && "$CXX" --version 2>/dev/null | grep -qi clang; then
        local prefix; prefix="$(brew --prefix libomp 2>/dev/null || true)"
        [[ -n "$prefix" && -d "$prefix" ]] || die "Apple clang needs libomp for OpenMP: brew install libomp (or CXX=g++-14)"
        OMPFLAGS=(-Xpreprocessor -fopenmp -I"$prefix/include" -L"$prefix/lib" -lomp -DOMP)
    else
        OMPFLAGS=(-fopenmp -DOMP)
    fi
}

run() { echo "    $*"; "$@"; }

build() {
    have "$CXX" || [[ "$TYPE" == gpu || "$TYPE" == icpu ]] || die "compiler '$CXX' not found (set CXX=...)"
    local start=$SECONDS FLAGS=() OMPFLAGS=()
    rm -f "$OUT.tmp"

    case "$TYPE" in
        cpu)
            flags_for_variant
            info "Serial build ($CXX, ${VARIANT:-default}) @ $GITREV"
            run "$CXX" "$SRC_DIR/main.cpp" "${BASE[@]}" "${FLAGS[@]}" "${EXTRA[@]}" -o "$OUT.tmp" -lm ;;
        omp)
            flags_for_variant; openmp_flags
            info "OpenMP build ($CXX, ${VARIANT:-default}) @ $GITREV"
            run "$CXX" "$SRC_DIR/main.cpp" "${BASE[@]}" "${FLAGS[@]}" "${OMPFLAGS[@]}" "${EXTRA[@]}" -o "$OUT.tmp" -lm ;;
        gpu)
            have "$NVCC" || die "nvcc not found (install the CUDA toolkit or set NVCC=...)"
            local G=(-x cu -std=c++11 -D_MWAITXINTRIN_H_INCLUDED -D_FORCE_INLINES -D__STRICT_ANSI__ -DCUDA -O3)
            case "$VARIANT" in
                ""|native) ;;
                debug)   G+=(-G -g) ;;
                windows) G+=(-DWINDOWS) ;;
                circe)   load_cluster_modules ;;
                *) die "variant '$VARIANT' is not valid for type gpu" ;;
            esac
            info "CUDA build ($NVCC, ${VARIANT:-default}) @ $GITREV"
            run "$NVCC" "$SRC_DIR/main.cpp" -I"$SRC_DIR" "${G[@]}" "${EXTRA[@]}" -o "$OUT.tmp" ;;
        icpu)
            [[ "$VARIANT" == bridges ]] && load_cluster_modules
            local ICX; if have icpx; then ICX=icpx; elif have icpc; then ICX=icpc; else die "Intel compiler (icpx/icpc) not found"; fi
            info "Intel build ($ICX) @ $GITREV"
            run "$ICX" "$SRC_DIR/main.cpp" "${BASE[@]}" -O3 -xHost -funroll-loops "${EXTRA[@]}" -o "$OUT.tmp" ;;
        cmake)
            have cmake || die "cmake not found"
            info "CMake build in $REPO_DIR/build (-j$JOBS) @ $GITREV"
            run cmake -S "$REPO_DIR" -B "$REPO_DIR/build" -DCMAKE_BUILD_TYPE=Release
            run cmake --build "$REPO_DIR/build" -j "$JOBS"
            cp "$REPO_DIR/build/mcmd" "$OUT.tmp" ;;
        mpi)
            die "MPI is not implemented in MCMD." ;;
    esac

    # Only replace the old binary once the new one built successfully.
    [[ -x "$OUT.tmp" ]] || die "compilation did not produce an executable"
    mv -f "$OUT.tmp" "$OUT"
    printf '%sBuilt%s %s in %ds\n' "$C_GRN" "$C_RST" "$OUT" $((SECONDS - start))
}

trap 'rm -f "$OUT.tmp"' EXIT

if [[ $DO_BUILD -eq 1 ]]; then
    build || die "build failed -- see the compiler output above.
       Report problems at https://github.com/khavernathy/mcmd/issues"
fi

# Smoke test: the binary runs and can read a trivial input.
if [[ $DO_BUILD -eq 1 && "$TYPE" != gpu ]]; then
    if smoke="$(cd "$REPO_DIR/examples/single_point/h2o" 2>/dev/null && tmp="$(mktemp -d)" && \
                sed "s#\.\./\.\./\.\./atomfiles#$REPO_DIR/atomfiles#" mcmd.inp > "$tmp/mcmd.inp" && \
                cd "$tmp" && "$OUT" mcmd.inp 2>&1; rc=$?; rm -rf "$tmp"; exit $rc)"; then
        grep -q "Total Energy" <<<"$smoke" && info "smoke test passed (single-point H2O)" \
            || warn "smoke test ran but produced unexpected output"
    else
        warn "smoke test failed: the new binary could not run a single-point calculation"
    fi
fi

[[ $DO_PATH -eq 1 ]] && add_to_path

if [[ $DO_TEST -eq 1 ]]; then
    have python3 || die "python3 is required for the test suite"
    info "Running test suite"
    python3 "$REPO_DIR/tests/run_tests.py" --mcmd "$OUT" "${TEST_ARGS[@]}"
fi
