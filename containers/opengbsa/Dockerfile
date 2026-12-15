FROM mn-md:openmm-8.6.1-cu128

LABEL org.opencontainers.image.title="OpenGBSA for Molecular Design Studio" \
      org.opencontainers.image.version="0.0.26" \
      org.opencontainers.image.revision="8398342fb9a7962deb52bbfa3052319a9e200174"

COPY source /tmp/opengbsa
RUN python -m pip install --no-cache-dir '/tmp/opengbsa[tpr]' \
    && python -c 'from importlib.metadata import version; assert version("opengbsa") == "0.0.26"; assert version("openmm") == "8.6.1"' \
    && rm -rf /tmp/opengbsa
