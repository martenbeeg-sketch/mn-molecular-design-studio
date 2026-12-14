# RFD4-Proteina CUDA

The image packages the native `cf-rfd4p` executable from LocalFold's CUDA port. It uses CUDA 12.8.1 and builds for the RTX 4090 (SM 8.9) and RTX 5090 (SM 12.0). GPU runs require a compatible NVIDIA driver and NVIDIA Container Toolkit.

## Build

From the Studio repository, run:

```bash
bash containers/rfd4-cuda/build_image.sh
```

The script uses the sibling `tools-to-implement/acceleration/colabfold-cuda` checkout. You can pass another checkout path as the first argument and a custom image tag as the second. It packages the pinned Git revisions and fetches the pinned C++ submodule into a temporary directory if needed. The image records both source revisions in `/usr/share/doc/rfd4-cuda/source-revisions`.

## Verify

```bash
docker run --rm mn-rfd4-cuda:1063c96-cu128 --help
docker run --rm --gpus all --entrypoint nvidia-smi mn-rfd4-cuda:1063c96-cu128 -L
```

Mount inputs and outputs under `/workspace`. Keep the model cache on the host. A mount at `/root/.cache/localfold` uses the CLI's default cache path. For a different mount path, set `--weights-dir` and `--ccd-dir` to the corresponding container paths.

## Studio

- **RFD4-Proteina (CUDA)** runs native generation, then uses Studio's OpenFold3 oracle to refold retained candidates. Results include the OpenFold3 CIF, token identifiers, and full PAE for each refold.
- **RFD4-Proteina Engine (CUDA)** returns the generated CIFs, sequences, and native metrics. Add an independent prediction node downstream when needed.

Both use this image for generation and Studio's original RFD4 image for CPU condition preparation. The CUDA bundle is stored under `<reference_files>/localfold-cuda/1063c96/rfd4p/model-rfd4p-int8`. The refolding workflow also uses Studio's existing OpenFold3 oracle image and weights.
