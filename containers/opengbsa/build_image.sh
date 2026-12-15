#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
upstream=${1:-$script_dir/../../../tools-to-implement/acceleration/opengbsa}
revision=8398342fb9a7962deb52bbfa3052319a9e200174
build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT

mkdir "$build_dir/source"
git -C "$upstream" archive "$revision" pyproject.toml MANIFEST.in README.md LICENSE THIRD_PARTY_LICENSES.md mmgbsa pandamap \
    | tar -xf - -C "$build_dir/source"
cp "$script_dir/Dockerfile" "$build_dir/"

docker build -t mn-opengbsa:v0.0.26-8398342-cu128 "$build_dir"
