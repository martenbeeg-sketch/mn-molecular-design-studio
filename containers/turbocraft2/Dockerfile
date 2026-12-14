ARG BASE_IMAGE=mn-turbocraft2:v1.0.3-70f375f-cu13-pae-v1-upstream
FROM ${BASE_IMAGE}

LABEL org.opencontainers.image.title="TurboCraft2 with pairwise PAE export" \
      org.opencontainers.image.version="v1.0.3-pae-v1"

COPY turbocraft2-pae.patch /tmp/turbocraft2-pae.patch
RUN git -C /opt/bindcraft apply /tmp/turbocraft2-pae.patch \
    && python3 -m compileall -q /opt/bindcraft/bindcraft/af2.py /opt/bindcraft/bindcraft/MPNN_stage.py /opt/bindcraft/bindcraft/campaign.py \
    && rm /tmp/turbocraft2-pae.patch
