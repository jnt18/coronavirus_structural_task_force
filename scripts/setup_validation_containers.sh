#!/usr/bin/env bash
# Build the Docker images for the optional AUSPEX and Haruspex validation steps.
#
# Nothing is built unless you name what to build:
#
#   scripts/setup_validation_containers.sh --auspex
#   scripts/setup_validation_containers.sh --haruspex cpu
#   scripts/setup_validation_containers.sh --haruspex gpu
#   scripts/setup_validation_containers.sh --auspex --haruspex cpu
#
# Options:
#   --auspex             Build auspex:amd64 (X-ray data diagnostics).
#   --haruspex cpu|gpu   Build haruspex:cpu or haruspex:gpu (cryo-EM map annotation).
#   --tools-dir DIR      Where the tool sources are cloned (default .validation-tools).
#   --yes                Build without asking for confirmation.
#
# Sizes (measured November 2026) and what each image is for:
#
#   auspex:amd64    ~2.9 GB on disk; ~0.9 GB of conda packages plus a small
#                   base image are downloaded. Used by the "auspex" step
#                   (X-ray entries). About 3 minutes to build on Apple Silicon
#                   (under emulation). See docker/auspex-environment.yml.
#   haruspex:cpu    ~1.6 GB on disk; ~0.4 GB downloaded (TensorFlow, SciPy,
#                   Python base image). Used by the "haruspex" step (cryo-EM
#                   entries). A few minutes to build.
#   haruspex:gpu    ~7 GB on disk; ~2.8 GB TensorFlow GPU base image
#                   downloaded. Same step, much faster prediction, but needs
#                   Linux with an NVIDIA GPU and the NVIDIA Container Toolkit
#                   (not available in Docker on macOS). Use it by setting
#                   HARUSPEX_GPU=1 before running the pipeline.
#
# The other validation steps do not need Docker. Without these images the
# auspex/haruspex steps fail and everything else still runs.
set -Eeuo pipefail

die() { echo "ERROR: $*" >&2; exit 1; }
usage() { sed -n '2,33p' "$0" | sed 's/^# \{0,1\}//'; }

BUILD_AUSPEX=0
HARUSPEX_VARIANT=""
TOOLS_DIR=".validation-tools"
ASSUME_YES=0
while [[ $# -gt 0 ]]; do
    case "$1" in
        --auspex) BUILD_AUSPEX=1 ;;
        --haruspex)
            [[ $# -ge 2 && ( "$2" == "cpu" || "$2" == "gpu" ) ]] || die "--haruspex needs 'cpu' or 'gpu'"
            HARUSPEX_VARIANT="$2"; shift ;;
        --tools-dir) [[ $# -ge 2 ]] || die "--tools-dir needs a directory"; TOOLS_DIR="$2"; shift ;;
        --yes) ASSUME_YES=1 ;;
        -h|--help) usage; exit 0 ;;
        *) usage; die "Unknown option: $1" ;;
    esac
    shift
done
if [[ $BUILD_AUSPEX -eq 0 && -z "$HARUSPEX_VARIANT" ]]; then
    usage
    die "Choose what to build: --auspex and/or --haruspex cpu|gpu"
fi

command -v git >/dev/null 2>&1 || die "Git is required."
command -v docker >/dev/null 2>&1 || die "Docker is required."
docker info >/dev/null 2>&1 || die "Start Docker (Docker Desktop on macOS) and retry."
REPO_ROOT="$(git rev-parse --show-toplevel 2>/dev/null)" || die "Run this script from inside the repository."
mkdir -p "$TOOLS_DIR"
TOOLS_DIR="$(cd "$TOOLS_DIR" && pwd)"

# Ask before a large download; returns 1 if the user declines.
confirm() {
    echo
    echo "$1"
    [[ $ASSUME_YES -eq 1 ]] && return 0
    local answer
    read -r -p "Build it now? [y/N] " answer || answer=""
    [[ "$answer" =~ ^[Yy]$ ]] || { echo "Skipped."; return 1; }
}

clone_if_missing() {
    local repo="$1" dir="$2" ref="$3"
    if [[ -d "$dir/.git" ]]; then
        echo "Reusing checkout: $dir ($(git -C "$dir" rev-parse --short HEAD))"
    else
        [[ ! -e "$dir" ]] || die "$dir exists but is not a Git checkout; leaving it untouched."
        git clone --depth 1 --branch "$ref" "$repo" "$dir"
    fi
}

native_platform() {
    case "$(uname -m)" in arm64|aarch64) echo "linux/arm64" ;; *) echo "linux/amd64" ;; esac
}

build_haruspex() {
    local variant="$1" platform dockerfile message
    if [[ "$variant" == "gpu" ]]; then
        platform="linux/amd64"
        dockerfile="$REPO_ROOT/docker/Dockerfile.haruspex-gpu"
        message="Haruspex (GPU): annotates cryo-EM maps for the 'haruspex' step.
  Downloads ~2.8 GB (TensorFlow GPU base image); ~7 GB on disk.
  Needs Linux with an NVIDIA GPU and the NVIDIA Container Toolkit."
        [[ "$(uname -s)" == "Linux" ]] || echo "WARNING: Docker on $(uname -s) cannot use an NVIDIA GPU."
    else
        platform="$(native_platform)"
        dockerfile="$REPO_ROOT/docker/Dockerfile.haruspex"
        message="Haruspex (CPU, $platform): annotates cryo-EM maps for the 'haruspex' step.
  Downloads ~0.4 GB; ~1.6 GB on disk; a few minutes to build."
    fi
    confirm "$message" || return 0
    local dir="$TOOLS_DIR/haruspex"
    clone_if_missing "https://github.com/thorn-lab/haruspex.git" "$dir" "${HARUSPEX_REF:-master}"
    mkdir -p "$dir/docker"
    cp "$dockerfile" "$dir/docker/$(basename "$dockerfile")"
    cp "$REPO_ROOT/docker/haruspex_compat.py" "$dir/docker/haruspex_compat.py"
    docker build --platform "$platform" -f "$dir/docker/$(basename "$dockerfile")" -t "haruspex:$variant" "$dir"
    docker run --rm --platform "$platform" "haruspex:$variant" --help >/dev/null && echo "haruspex:$variant CLI OK."
}

build_auspex() {
    confirm "AUSPEX: X-ray data diagnostics for the 'auspex' step (linux/amd64).
  Downloads ~0.9 GB of conda packages; ~2.9 GB on disk.
  About 3 minutes to build on Apple Silicon (under emulation)." || return 0
    local dir="$TOOLS_DIR/auspex"
    clone_if_missing "https://github.com/YunyunGao/AUSPEX.git" "$dir" "${AUSPEX_REF:-main}"
    cp "$REPO_ROOT/docker/auspex-environment.yml" "$dir/auspex-environment.yml"
    printf '.git\n__pycache__\n*.pyc\n' > "$dir/.dockerignore"
    docker build --platform linux/amd64 -f "$REPO_ROOT/docker/Dockerfile.auspex" -t auspex:amd64 "$dir"
    docker run --rm --platform linux/amd64 auspex:amd64 --help >/dev/null && echo "auspex:amd64 CLI OK."
}

if [[ -n "$HARUSPEX_VARIANT" ]]; then build_haruspex "$HARUSPEX_VARIANT"; fi
if [[ $BUILD_AUSPEX -eq 1 ]]; then build_auspex; fi

echo
docker images --format 'table {{.Repository}}\t{{.Tag}}\t{{.Size}}' |
    awk 'NR == 1 || $1 == "haruspex" || $1 == "auspex"'
