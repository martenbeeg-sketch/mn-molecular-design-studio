ARG BASE_IMAGE=mn-freebindcraft:v2.3.0-0c48b4a-cu12-pae-v1-upstream
FROM ${BASE_IMAGE}

LABEL org.opencontainers.image.title="FreeBindCraft for Molecular Design Studio" \
      org.opencontainers.image.version="v2.3.0-pae-v1" \
      org.opencontainers.image.description="FreeBindCraft with AF2 PAE export and external AlphaFold parameters"

COPY freebindcraft-pae.patch /tmp/freebindcraft-pae.patch
COPY freebindcraft_pae.py /app/functions/studio_pae.py
RUN git -C /app apply /tmp/freebindcraft-pae.patch \
    && python -m py_compile /app/functions/studio_pae.py /app/functions/colabdesign_utils.py \
    && rm /tmp/freebindcraft-pae.patch
