# LocalFold CUDA

The `af2`, `af3`, and `bioemu2` Docker targets share the CUDA runtime layers. They package native AlphaFold 2, the shared AF3-family structure predictor, and BioEmu2 ensemble sampling. Each target builds CUDA code for the RTX 4090 and RTX 5090. Keep model parameters in a separately mounted cache.

## Build from the downloaded checkout

From the Studio repository, set `upstream` to the downloaded `colabfold-cuda` directory. The revisions below identify the source and its C++ submodule independently.

```bash
upstream=/path/to/colabfold-cuda
revision=1063c96361a3f01bae8139e7cb04099545cca011
cpp_revision=730ffa12d8270bb41a34c6e72b1372c5a0a81663
git -C "$upstream" submodule update --init cpp
source_dir=$(mktemp -d)
git -C "$upstream" archive "$revision" | tar -xf - -C "$source_dir"
git -C "$upstream/cpp" archive "$cpp_revision" | tar -xf - -C "$source_dir/cpp"
printf '%s %s\n' "$revision" "$cpp_revision" > "$source_dir/.source-revisions"
for target in af2 af3 bioemu2; do
    docker buildx build --load --target "$target" \
        --build-context "localfold_source=$source_dir" \
        --tag "mn-localfold-cuda:$target-1063c96-cu128" containers/localfold-cuda
done
```

## Verification

Use the upstream `fixtures/af3-jobs/ubiquitin_monomer.json` fixture with the `model_1_ptm` checkpoint for AF2 or `boltz2` for the AF3-family executable. Mount a writable weight cache for the initial fetch. With the cache populated, the same test can run with `--network none`. Verify the structure, PAE dimensions and confidence summary before enabling the new runtime in Studio.

The AF3-family executable can keep one model loaded for a batch. Preserve its model name, checkpoint identity, source revision, image digest, and PAE alongside the Studio result. Each checkpoint keeps its own terms.

Use the native executable's `--exact` option for an FP32 comparison on the same GPU. Use the existing model's container for a separate upstream-runtime comparison.

## BioEmu2 references

Studio mounts `localfold-cuda/1063c96/bioemu2` as the weight cache. Place `bioemu2.int8.bin.zst` in `af3am-bioemu2` under that directory. Its SHA-256 is `b44df9e7ed27be2f9d59cfb96d2d9aef66ff36e203c666f7e41459465c4f432d`. The loader expects the sibling `.source` file to contain the pinned download URL as a single string without a trailing newline. The shared CCD comes from `localfold-cuda/1063c96/af3/ccd/components.cif`. Steered samplers read the pinned `stereo_chemistry.7846769.yaml` under `.cache/alphafold3/bioemu2` inside the BioEmu2 weight cache. [Pinned weight file](https://huggingface.co/sokrypton/af3-any-model/resolve/cd1c01aa9a963a5e4e45782f456680b299c63fcb/bioemu2/bioemu2.int8.bin.zst) [Steering geometry](https://raw.githubusercontent.com/microsoft/bioemu2/7846769/src/bioemu2/assets/stereo_chemistry.yaml)

Both Studio BioEmu-2 tiles and pipeline nodes accept protein–ligand PDB or mmCIF coordinates in **Propagate Structure**. Use CCD residue and atom names in the starting structure. **Ligand CCD overrides** maps custom residue labels such as `LIG=T3`. The CUDA adapter defines each ligand explicitly in the native AF3-format system and supplies its starting atom coordinates. [Microsoft system inputs](https://github.com/microsoft/bioemu2/blob/main/docs/system.md) [Native CUDA input formats](https://github.com/sokrypton/colabfold-cuda/tree/1063c96361a3f01bae8139e7cb04099545cca011/bioemu2)

Upstream system definitions also accept SMILES for ligand chemistry. The Studio propagation form uses the coordinates and CCD atom names already present in the starting structure.
