#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
upstream="${1:-$script_dir/../../../tools-to-implement/acceleration/TurboCraft2}"
image="${2:-mn-turbocraft2:v1.0.3-70f375f-cu13-pae-v1}"
base_image="${image}-upstream"
revision=70f375f6edd5368d97cf6f13de84a7d4ece393dd

if ! git -C "$upstream" cat-file -e "$revision^{commit}" 2>/dev/null; then
    printf 'Expected a TurboCraft2 checkout containing %s at %s\n' "$revision" "$upstream" >&2
    exit 1
fi

source_dir="$(mktemp -d)"
trap 'rm -rf -- "$source_dir"' EXIT
git -C "$upstream" archive "$revision" | tar -xf - -C "$source_dir"

docker buildx build --load --platform linux/amd64 \
    --file "$source_dir/containers/Dockerfile" \
    --label org.opencontainers.image.source=https://github.com/cytokineking/TurboCraft2 \
    --label "org.opencontainers.image.revision=$revision" \
    --tag "$base_image" "$source_dir"

docker build --build-arg "BASE_IMAGE=$base_image" \
    --tag "$image" "$script_dir"
