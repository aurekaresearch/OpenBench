# Reproducible Evaluation Image for OpenBench (Polymer + Protein-Ligand)
#
# Uses a unified OpenStructure 2.11.1 (`/usr/local/bin/ost`) runtime for both Polymer
# tasks and Runs N' Poses Protein-Ligand evaluation, and installs RDKit, PoseBusters,
# and Gemmi into an isolated `/opt/eval-venv` so OpenStructure's system Python/C++ ABI
# remains untouched.
#
# Build (from OpenBench/ root):
#   docker build -t openbench-eval -f evaluation/Dockerfile evaluation/

FROM registry.scicore.unibas.ch/schwede/openstructure@sha256:36494f2351959c6f464ddb5d6a4655913c75e5a550ad7278040b7060fa2e3b86

ENV DEBIAN_FRONTEND=noninteractive \
    PYTHONDONTWRITEBYTECODE=1 \
    PIP_NO_CACHE_DIR=1 \
    UV_NO_CACHE=1 \
    OMP_NUM_THREADS=1 \
    OPENBLAS_NUM_THREADS=1 \
    MKL_NUM_THREADS=1

ENTRYPOINT []
SHELL ["/bin/bash", "-o", "pipefail", "-c"]

RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ca-certificates curl procps \
    && curl -LsSf https://astral.sh/uv/install.sh -o /tmp/uv-install.sh \
    && sh /tmp/uv-install.sh \
    && install -m 0755 /root/.local/bin/uv /usr/local/bin/uv \
    && uv venv /opt/eval-venv --python /usr/bin/python3 \
    && uv pip install --python /opt/eval-venv/bin/python --no-cache \
        rdkit \
        gemmi \
        posebusters \
        pandas \
        numpy \
        scipy \
        biopython \
        tqdm \
    && apt-get purge -y --auto-remove curl \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/* /tmp/uv-install.sh /root/.local /root/.cache

ENV PATH=/opt/eval-venv/bin:/usr/local/bin:$PATH

COPY . /opt/openbench/evaluation

# Smoke test unified OpenStructure (`ost`) and Python evaluation dependencies
RUN ost --version \
    && ost compare-structures --help >/dev/null \
    && ost compare-ligand-structures --help >/dev/null \
    && python3 -c "import rdkit, gemmi, pandas, numpy, scipy, posebusters; print('OpenBench unified eval environment ready')"

WORKDIR /workspace
CMD ["/bin/bash"]
