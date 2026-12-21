# syntax=docker/dockerfile:1
# =============================================================================
# The pipeline's software environment, and nothing else. The image holds no
# code from this repository: mount your clone at run time.
#
#   R and its packages   rocker/r-ver (Ubuntu), packages installed by
#                        envs/install_r_packages.R. CRAN binaries come from a
#                        dated Posit Public Package Manager snapshot
#                        (CRAN_DATE), Bioconductor pinned to BIOC_VERSION
#                        (3.24). The R stages run on this R directly.
#   Tools                conda (copied from the official condaforge/miniforge3
#                        image), with the five environments in envs/*.yml:
#                        env_qc_align, env_feelnc, env_mirge, env_intarna,
#                        env_circrna. The bash stages activate them through
#                        scripts/bash/_activate_env.sh, which needs the `conda`
#                        binary. Most of these tools exist only on bioconda.
#
# env_r (envs/environment_r.yml) is not built here: it is the conda route to
# the same R packages for hosts without Docker.
#
# Three stages:
#   env     everything that is installed. The final image is this stage.
#   check   env + a copy of the repository, to run the repository's checks
#           against the installed software. Only a marker file leaves it.
#   final   env + /opt/suz-env/CHECKS_PASSED. Built by default.
# What the image carries besides the software: envs/*.yml, the lock files
# (envs/*.lock.yml, R_packages.lock.tsv) and the marker, all in /opt/suz-env/.
#
# Build (always target linux/amd64 - bioconda publishes linux-64, so an ARM
# host such as an Apple-silicon Mac must emulate). Tags name the environment
# version, not a commit, since the image holds no code:
#
#     docker build --platform linux/amd64 \
#       -t itsiaguara/suz-nrvm:env-2026.12 -t itsiaguara/suz-nrvm:latest .
#
# Expect a long first build (Bioconductor packages compile from source) and an
# image of several GB. To build a subset of the conda environments:
#
#     docker build --platform linux/amd64 --build-arg ENVS="qc_align" -t suz-nrvm:qc .
#
# Run from the root of your clone, which is mounted at /work:
#
#     docker run --rm -it --platform linux/amd64 \
#       --user "$(id -u):$(id -g)" \
#       -v "$PWD:/work" \
#       -v /path/to/fastq:/data/fastq:ro \
#       -v /path/to/references:/data/references:ro \
#       itsiaguara/suz-nrvm:latest bash
#
# Then inside the container, exactly as on a host:
#
#     bash scripts/commands/create_envs.sh --verify-only --only qc_align,feelnc,mirge,intarna,circrna
#     ./suz_pipeline.bash --fastq-dir /data/fastq ...
#     bash scripts/bash/_run_r_analysis.sh --results results
#
# NOT IN THIS IMAGE. CIRI2 (CIRI2.pl) and CIRI-AS (CIRI_AS_v1.2.pl) are
# standalone Perl scripts that are not redistributable through conda; mount them
# and pass --ciri2-path / --ciri-as-path to stage 15. The references, the FASTQs
# and the other external inputs in metadata/external_inputs.tsv are mounted too
# - see docs/OPEN_ISSUES.md section 7.4.
# =============================================================================

ARG R_IMAGE=rocker/r-ver:4.6.2
ARG CONDA_IMAGE=condaforge/miniforge3:26.9.4-2

FROM ${CONDA_IMAGE} AS conda

FROM ${R_IMAGE} AS env

LABEL org.opencontainers.image.title="suz-nrvm-hypertrophy2026" \
      org.opencontainers.image.description="Reproducibility pipeline for the NE-NRVM manuscript: mRNA, lncRNA, miRNA and circRNA integration in neonatal rat ventricular myocytes" \
      org.opencontainers.image.source="https://github.com/borgessbarbara/suz-nrvm-hypertrophy2026-v2" \
      org.opencontainers.image.licenses="NOASSERTION" \
      org.opencontainers.image.version="env-2026.12"

SHELL ["/bin/bash", "-o", "pipefail", "-c"]

ENV DEBIAN_FRONTEND=noninteractive \
    LANG=C.UTF-8 \
    LC_ALL=C.UTF-8

# System libraries: the -dev packages let Bioconductor packages compile from
# source and also pull in the runtime libraries the CRAN binaries link to
# (curl/ssl/xml2 for biomaRt and rtracklayer; bz2/lzma/zlib for Rhtslib;
# cairo/Xt/fonts for Cairo and the figure devices; glpk for igraph, which
# clusterProfiler needs; libuv for the fs package, which treeio and GOSemSim
# load; Tcl/Tk 8.6 for R's tcltk, which Mfuzz loads through widgetTools). git
# builds CLEAR; the rest is what the stages expect on a normal Linux box.
RUN apt-get update && apt-get install -y --no-install-recommends \
        ca-certificates git procps less unzip bzip2 xz-utils curl wget \
        pkg-config \
        libcurl4-openssl-dev libssl-dev libxml2-dev \
        zlib1g-dev libbz2-dev liblzma-dev libdeflate-dev \
        libpng-dev libjpeg-dev libtiff-dev \
        libcairo2-dev libxt-dev libfontconfig1-dev libfreetype-dev \
        libharfbuzz-dev libfribidi-dev \
        libglpk-dev libuv1-dev libtcl8.6 libtk8.6 \
    && rm -rf /var/lib/apt/lists/*

# --- R packages --------------------------------------------------------------
# Pin CRAN to a dated snapshot so a rebuild resolves the same versions; the
# rocker tag of the current R release points at "latest". The line is appended
# to Rprofile.site, so it overrides rocker's own repos setting. Bioconductor is
# pinned to the release for R 4.6 that resolved on that date.
ARG CRAN_DATE=2026-12-18
ARG BIOC_VERSION=3.24
ENV BIOC_VERSION=${BIOC_VERSION}
RUN echo "options(repos = c(CRAN = 'https://p3m.dev/cran/__linux__/resolute/${CRAN_DATE}'))" \
        >> "$(R RHOME)/etc/Rprofile.site"

# One step per layer, so a failure in a later step does not redo the earlier
# ones. The package lists live in envs/install_r_packages.R.
WORKDIR /opt/suz-env
COPY envs/install_r_packages.R /opt/suz-env/envs/install_r_packages.R
RUN Rscript envs/install_r_packages.R biocmanager
RUN Rscript envs/install_r_packages.R cran && rm -rf /tmp/Rtmp* /tmp/downloaded_packages
RUN Rscript envs/install_r_packages.R bioc && rm -rf /tmp/Rtmp* /tmp/downloaded_packages
RUN R_LOCK_FILE=/opt/suz-env/R_packages.lock.tsv Rscript envs/install_r_packages.R check

# --- conda -------------------------------------------------------------------
# Copied from the official miniforge image rather than installed by script.
# conda goes at the END of PATH so the image's R stays first; the bash stages
# put each environment in front when they activate it.
COPY --from=conda /opt/conda /opt/conda
ENV PATH="${PATH}:/opt/conda/bin"

# Make `conda activate` work in non-interactive shells. BASH_ENV covers
# `bash -c` and anything the stages invoke; bash.bashrc covers `docker run -it`.
ENV BASH_ENV=/opt/conda/etc/profile.d/conda.sh
RUN echo ". /opt/conda/etc/profile.d/conda.sh" >> /etc/bash.bashrc

# bioconda requires strict channel priority, which a YAML file cannot express.
RUN conda config --system --set channel_priority strict \
    && conda config --system --set always_yes true

# Only the environment files are copied, so editing a stage script never
# invalidates the (very expensive) environment layers.
COPY envs/*.yml /opt/suz-env/envs/

# env_feelnc only solves with flexible channel priority (envs/environment_feelnc.yml).
ARG ENVS="qc_align feelnc mirge intarna circrna"
RUN for e in ${ENVS}; do \
        echo "=== creating env_${e} ===" && \
        prio=() && { [ "$e" = feelnc ] && prio=(--channel-priority flexible) || true; } && \
        mamba env create -f "envs/environment_${e}.yml" "${prio[@]}" || exit 1; \
    done \
    && mamba clean -afy \
    && find /opt/conda -follow -type f -name '*.a'    -delete \
    && find /opt/conda -follow -type f -name '*.pyc'  -delete

# --- CLEAR -------------------------------------------------------------------
# No bioconda package exists, so it is built from source into env_circrna. The
# commit is recorded because nothing else pins it (docs/OPEN_ISSUES.md 15.6).
#
# pip --no-deps: pysam, pybedtools, CIRCexplorer2, HISAT2 and StringTie all come
# from conda, and letting pip resolve them would build them a second time.
# pip is tried before `setup.py install`, which current setuptools has removed.
ARG CLEAR_REPO=https://github.com/YangLab/CLEAR
ARG CLEAR_REF=master
RUN if echo " ${ENVS} " | grep -q ' circrna '; then \
        . /opt/conda/etc/profile.d/conda.sh && conda activate env_circrna && \
        git clone "${CLEAR_REPO}" /opt/CLEAR && \
        cd /opt/CLEAR && git checkout --quiet "${CLEAR_REF}" && \
        git rev-parse HEAD > /opt/CLEAR/INSTALLED_COMMIT && \
        { pip install --no-deps --no-build-isolation . \
          || python ./setup.py install ; } && \
        echo "CLEAR installed at commit $(cat /opt/CLEAR/INSTALLED_COMMIT)"; \
    else \
        echo "env_circrna not built; skipping CLEAR"; \
    fi
ENV CLEAR_SRC=/opt/CLEAR

# Record what actually resolved, so the image carries its own version manifest.
RUN . /opt/conda/etc/profile.d/conda.sh \
    && for e in ${ENVS}; do \
           conda env export --no-builds -n "env_${e}" \
             > "/opt/suz-env/envs/environment_${e}.lock.yml"; \
       done \
    && echo "lock files written to /opt/suz-env/ (envs/*.lock.yml, R_packages.lock.tsv)"

# /work is where the clone is mounted. World-writable so `docker run --user
# $(id -u)` works even without a mount.
RUN mkdir -p /work && chmod 0777 /work

# =============================================================================
# check: run the repository's checks against the installed software. The
# repository copy stays in this stage; only the marker file reaches the image.
# =============================================================================
FROM env AS check
ARG ENVS="qc_align feelnc mirge intarna circrna"
COPY . /opt/suz-check
WORKDIR /opt/suz-check

# Fail the build rather than ship a broken image: the repository's own checks,
# a binary-presence check inside every conda environment that was built, and
# every R stage's --help (which loads its packages).
RUN for f in scripts/bash/*.sh scripts/checks/*.sh scripts/commands/*.sh suz_pipeline.bash; do \
           bash -n "$f" || exit 1; \
       done \
    && bash scripts/checks/check_biomart_pinning.sh \
    && bash scripts/checks/check_hardcoded_paths.sh \
    && bash scripts/commands/create_envs.sh --verify-only --no-lock \
         --only "$(echo ${ENVS} | tr ' ' ',')" \
    && Rscript scripts/checks/check_io_graph.R \
    && for f in scripts/R/[0-9]*.R; do \
           Rscript "$f" --help > /dev/null || { echo "FAIL $f --help"; exit 1; }; \
       done \
    && { echo "checks passed $(date -u +%Y-%m-%dT%H:%M:%SZ)"; echo "environments: ${ENVS}"; } \
         > /tmp/CHECKS_PASSED

# =============================================================================
# final: the environment, plus proof that the checks ran.
# =============================================================================
FROM env AS final
COPY --from=check /tmp/CHECKS_PASSED /opt/suz-env/CHECKS_PASSED
WORKDIR /work
CMD ["bash"]
