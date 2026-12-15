#!/usr/bin/env bash
set -euo pipefail

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
upstream=${1:-$script_dir/../../../tools-to-implement/acceleration/colabfold-cuda}
revision=1063c96361a3f01bae8139e7cb04099545cca011
build_dir=$(mktemp -d)
trap 'rm -rf -- "$build_dir"' EXIT

mkdir "$build_dir/source"
git -C "$upstream" archive "$revision" omm LICENSE | tar -xf - -C "$build_dir/source"
cp "$script_dir/Dockerfile" "$build_dir/"

docker build --target stock -t mn-md:openmm-8.6.1-cu128 "$build_dir"
docker build --target omm-cuda -t mn-md:openmm-8.6.1-omm-1063c96-cu128 "$build_dir"
