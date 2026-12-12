# syntax=docker/dockerfile:1
FROM nvidia/cuda:12.8.1-cudnn-devel-ubuntu22.04@sha256:ad6d59a3bbf3e82c1c849c9ac09cfc2a3e0bbb8655042fd899be6681b3fe2a85 AS source
WORKDIR /src
COPY --from=localfold_source . .
RUN test "$(cat .source-revisions)" = "1063c96361a3f01bae8139e7cb04099545cca011 730ffa12d8270bb41a34c6e72b1372c5a0a81663"

FROM source AS af2-build
RUN bash build.sh --archs="89 120" af2

FROM source AS af3-build
RUN bash build.sh --archs="89 120" af3

FROM source AS bioemu2-build
RUN bash build.sh --archs="89 120" bioemu2

FROM nvidia/cuda:12.8.1-runtime-ubuntu22.04@sha256:4a801ef9232d2b05e69df4eb8aa054dbbe2824e5499e1e6e857320bb01ac41a9 AS runtime
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl gzip libzstd1 \
    && rm -rf /var/lib/apt/lists/*
COPY --from=source /src/LICENSE /usr/share/doc/localfold-cuda/LICENSE
LABEL org.opencontainers.image.source="https://github.com/sokrypton/colabfold-cuda" \
      org.opencontainers.image.revision="1063c96361a3f01bae8139e7cb04099545cca011"
WORKDIR /work

FROM runtime AS af3
COPY --from=af3-build /src/cf-af3 /usr/local/bin/cf-af3
LABEL org.opencontainers.image.title="LocalFold CUDA AF3-family structure prediction"
ENTRYPOINT ["/usr/local/bin/cf-af3"]
CMD ["--help"]

FROM runtime AS af2
COPY --from=af2-build /src/cf-af2 /usr/local/bin/cf-af2
LABEL org.opencontainers.image.title="LocalFold CUDA AlphaFold 2"
ENTRYPOINT ["/usr/local/bin/cf-af2"]
CMD ["--help"]

FROM runtime AS bioemu2
COPY --from=bioemu2-build /src/cf-bioemu2 /usr/local/bin/cf-bioemu2
COPY --from=bioemu2-build /src/cpp/featurise/featurise /usr/local/bin/bioemu2-featurise
LABEL org.opencontainers.image.title="LocalFold CUDA BioEmu2"
ENTRYPOINT ["/usr/local/bin/cf-bioemu2"]
CMD ["--help"]
