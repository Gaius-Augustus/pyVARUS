# pyVARUS: online sampling of complementary RNA-seq reads from NCBI SRA
# (and Logan contigs) for genome annotation.
#
# Includes: pyVARUS [align], HISAT2, rustar-aligner 0.2.0, minimap2, samtools,
# sra-tools, zstd, StringTie 3.0.3, procps (ps)
#
# The image is built from the checked-out source tree, not from a git clone,
# so it contains exactly the commit you build from. Build context is the
# repository root:
#
#   docker/build_push.sh                      # build + push, tag from pyproject
#   docker build -f docker/Dockerfile -t gaiusaugustus/pyvarus:<tag> .
#
# Convert to Singularity:
#   singularity pull pyvarus.sif docker://gaiusaugustus/pyvarus:latest
#
# Usage:
#   varus runlist "Genus species" --outdir /out --email user@host
#   varus index genome.fa --outdir /out --threads 8
#   varus run "Genus species" genome.fa --runlist /out/runlist.tsv \
#       --index /out/genome_index --outdir /out --threads 8

# rustar-aligner (`varus run --aligner rustar`): upstream publishes no
# versioned release or bioconda package, so the binary comes from the image
# BRAKER4 builds at a pinned commit (BRAKER4 containers/rustar/: Debian
# bookworm, baseline x86-64, glibc only). A new rustar version means a new
# tag here and a new version in the smoke test below.
ARG RUSTAR_IMAGE=gaiusaugustus/rustar:0.2.0-32fbbc1
FROM ${RUSTAR_IMAGE} AS rustar

FROM mambaorg/micromamba:1.5.8

USER root

# Bioconda tools. samtools>=1.17 for CSI index support (-c flag).
# zstd is the fallback decompressor for Logan contigs if the zstandard
# Python package fails to import.
# procps-ng provides `ps`: Nextflow runs it inside the container to collect
# task metrics (trace, report, timeline) and fails the task without it
# ("Command 'ps' required by nextflow to collect task metrics cannot be found").
RUN micromamba install -y -n base \
        -c conda-forge -c bioconda \
        python=3.11 \
        hisat2 \
        minimap2 \
        "samtools>=1.17" \
        sra-tools \
        zstd \
        procps-ng \
        pip && \
    micromamba clean -afy && \
    /opt/conda/bin/ps --version

ENV PATH="/opt/conda/bin:$PATH"

# StringTie: the release binary that Paludamentum uses, so stringtie.gtf is the
# assembly Paludamentum would make from VARUS.bam.
ARG STRINGTIE_VERSION=3.0.3
RUN python -c "import urllib.request as u; u.urlretrieve('https://github.com/gpertea/stringtie/releases/download/v${STRINGTIE_VERSION}/stringtie-${STRINGTIE_VERSION}.Linux_x86_64.tar.gz', '/tmp/stringtie.tgz')" && \
    tar xzf /tmp/stringtie.tgz -C /opt && \
    ln -s /opt/stringtie-${STRINGTIE_VERSION}.Linux_x86_64/stringtie /usr/local/bin/stringtie && \
    rm /tmp/stringtie.tgz

# rustar-aligner with the licence files a binary distribution has to carry
# (MIT licence, ported code, linked crates).
COPY --from=rustar /usr/local/bin/rustar-aligner /usr/local/bin/rustar-aligner
COPY --from=rustar /usr/share/doc/rustar-aligner /usr/share/doc/rustar-aligner
ARG RUSTAR_COMMIT=32fbbc1
RUN rustar-aligner --version && rustar-aligner --version | grep -q "${RUSTAR_COMMIT}"

# pyVARUS with the [align] extra (pysam for intron extraction from BAM).
COPY pyproject.toml README.md LICENSE /tmp/pyvarus/
COPY varus /tmp/pyvarus/varus
RUN pip install --no-cache-dir "/tmp/pyvarus[align]" && \
    rm -rf /tmp/pyvarus

ARG VARUS_GIT_COMMIT=unknown
LABEL org.opencontainers.image.source="https://github.com/Gaius-Augustus/pyVARUS" \
      org.opencontainers.image.revision="${VARUS_GIT_COMMIT}"

# Smoke test: entry point and every external binary pyVARUS calls.
RUN varus --help > /dev/null && \
    python -c "import pysam, zstandard, pyfaidx, Bio, numpy" && \
    for b in hisat2 hisat2-build rustar-aligner minimap2 samtools fastq-dump zstd stringtie; do \
        command -v "$b" > /dev/null || { echo "missing: $b"; exit 1; }; \
    done && \
    [ "$(stringtie --version)" = "${STRINGTIE_VERSION}" ]

ENTRYPOINT ["varus"]
CMD ["--help"]
