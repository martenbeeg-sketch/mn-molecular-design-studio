#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
upstream="${1:-$script_dir/../../../tools-to-implement/acceleration/FreeBindCraft}"
image="${2:-mn-freebindcraft:v2.3.0-0c48b4a-cu12-pae-v1}"
base_image="${image}-upstream"
revision=0c48b4a402730afa8e2e115f6cb4ad027568a25c

if ! git -C "$upstream" cat-file -e "$revision^{commit}" 2>/dev/null; then
    printf 'Expected a FreeBindCraft checkout containing %s at %s\n' "$revision" "$upstream" >&2
    exit 1
fi

build_dir="$(mktemp -d)"
trap 'rm -rf -- "$build_dir"' EXIT
mkdir "$build_dir/upstream" "$build_dir/studio"
git -C "$upstream" archive "$revision" | tar -xf - -C "$build_dir/upstream"
git -C "$build_dir/upstream" apply "$script_dir/weights-at-runtime.patch"

docker buildx build --load --platform linux/amd64 \
    --build-arg WITH_PYROSETTA=false --build-arg WITH_TMOL=true \
    --label "org.opencontainers.image.revision=$revision" \
    --tag "$base_image" "$build_dir/upstream"

cp "$script_dir/Dockerfile" "$script_dir/freebindcraft-pae.patch" "$build_dir/studio/"
cp "$script_dir/../../mn_molecular_design_studio/freebindcraft_pae.py" "$build_dir/studio/"
docker build --build-arg "BASE_IMAGE=$base_image" --tag "$image" "$build_dir/studio"
