#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
upstream="${1:-$script_dir/../../../tools-to-implement/acceleration/colabfold-cuda}"
image="${2:-mn-rfd4-cuda:1063c96-cu128}"
revision=1063c96361a3f01bae8139e7cb04099545cca011
cpp_revision=730ffa12d8270bb41a34c6e72b1372c5a0a81663

if ! git -C "$upstream" cat-file -e "$revision^{commit}" 2>/dev/null; then
    printf 'Expected a colabfold-cuda checkout containing %s at %s\n' "$revision" "$upstream" >&2
    exit 1
fi

build_dir="$(mktemp -d)"
trap 'rm -rf -- "$build_dir"' EXIT
source_dir="$build_dir/source"
mkdir -p "$source_dir/cpp"
git -C "$upstream" archive "$revision" | tar -xf - -C "$source_dir"

cpp_source="$upstream/cpp"
if ! git -C "$cpp_source" cat-file -e "$cpp_revision^{commit}" 2>/dev/null; then
    cpp_source="$build_dir/colabfold-cpp"
    git init --quiet "$cpp_source"
    git -C "$cpp_source" fetch --quiet --depth 1 https://github.com/sokrypton/colabfold-cpp.git "$cpp_revision"
fi
git -C "$cpp_source" archive "$cpp_revision" | tar -xf - -C "$source_dir/cpp"
printf '%s %s\n' "$revision" "$cpp_revision" > "$source_dir/.source-revisions"

docker buildx build --load \
    --build-context "localfold_source=$source_dir" \
    --tag "$image" "$script_dir"
