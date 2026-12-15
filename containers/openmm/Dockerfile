ARG BASE_IMAGE=mn-md:cu128
FROM ${BASE_IMAGE} AS stock

RUN python -m pip install --no-cache-dir 'OpenMM[cuda12]==8.6.1' \
    && python -c 'import openmm; assert openmm.__version__ == "8.6.1"'

FROM stock AS omm-cuda

COPY source/omm /opt/studio-omm/omm
COPY source/LICENSE /opt/studio-omm/LICENSE
RUN set -eux; \
    openmm_libs=$(python -c 'from pathlib import Path; import openmm; print(Path(openmm.__file__).resolve().parents[1] / "OpenMM.libs")'); \
    mkdir -p /opt/studio-omm/omm/openmm/lib; \
    cd /opt/studio-omm/omm/openmm; \
    nvcc --threads=4 -O3 -std=c++17 -DOMM_BAROSTAT_SHEARS \
        -gencode arch=compute_89,code=sm_89 \
        -gencode arch=compute_120,code=sm_120 \
        -gencode arch=compute_120,code=compute_120 \
        -shared -Xcompiler -fPIC -I"${openmm_libs}/include" \
        OmmForce.cu -o lib/libOmmPlugin.so \
        -L"${openmm_libs}/lib" -L"${openmm_libs}/lib/plugins" \
        -lOpenMM -lOpenMMCUDA -L/usr/local/cuda/lib64 -lcufft \
        -Xlinker -rpath -Xlinker "${openmm_libs}/lib" \
        -Xlinker -rpath -Xlinker "${openmm_libs}/lib/plugins"; \
    case $(python -c 'import site; print(site.getsitepackages()[0])') in \
        /*) python -c 'import pathlib, site; pathlib.Path(site.getsitepackages()[0], "studio-omm.pth").write_text("/opt/studio-omm/omm/openmm\n")';; \
    esac
