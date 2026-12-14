# syntax=docker/dockerfile:1
FROM nvidia/cuda:12.8.1-cudnn-devel-ubuntu22.04@sha256:ad6d59a3bbf3e82c1c849c9ac09cfc2a3e0bbb8655042fd899be6681b3fe2a85 AS source
WORKDIR /src
COPY --from=localfold_source . .
RUN test "$(cat .source-revisions)" = "1063c96361a3f01bae8139e7cb04099545cca011 730ffa12d8270bb41a34c6e72b1372c5a0a81663"

FROM source AS build
RUN bash build.sh --archs="89 120" rfd4p

FROM nvidia/cuda:12.8.1-runtime-ubuntu22.04@sha256:4a801ef9232d2b05e69df4eb8aa054dbbe2824e5499e1e6e857320bb01ac41a9
RUN apt-get update \
    && apt-get install -y --no-install-recommends ca-certificates curl gzip libzstd1 \
    && rm -rf /var/lib/apt/lists/*
COPY --from=source /src/LICENSE /usr/share/doc/rfd4-cuda/LICENSE.colabfold-cuda
COPY --from=source /src/cpp/LICENSE /usr/share/doc/rfd4-cuda/LICENSE.colabfold-cpp
COPY --from=source /src/.source-revisions /usr/share/doc/rfd4-cuda/source-revisions
COPY --from=build /src/cf-rfd4p /usr/local/bin/cf-rfd4p
LABEL org.opencontainers.image.title="RFD4-Proteina CUDA" \
      org.opencontainers.image.source="https://github.com/sokrypton/colabfold-cuda" \
      org.opencontainers.image.revision="1063c96361a3f01bae8139e7cb04099545cca011"
RUN cf-rfd4p --help >/dev/null

WORKDIR /workspace
ENTRYPOINT ["/usr/local/bin/cf-rfd4p"]
CMD ["--help"]
