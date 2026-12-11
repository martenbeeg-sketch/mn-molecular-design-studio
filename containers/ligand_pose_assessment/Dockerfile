FROM mn-openvs:local
RUN apt-get update \
    && apt-get install -y --no-install-recommends gfortran libgmp-dev \
    && rm -rf /var/lib/apt/lists/* \
    && make -C /rosetta/source/external/DAlpahBall -j2
