"""Build a HISAT2, rustar or minimap2 index for a genome FASTA.

Replaces the index-building branch of ``legacy/runVARUS.pl``.

For short reads we invoke ``hisat2-build`` directly. The output prefix matches
what the legacy aligner expected (``<outdir>/hisatidx``), so a ``varus run``
task can point at ``--index <outdir>`` and HISAT2 will resolve
``<outdir>/hisatidx.*.ht2``.

With ``--aligner rustar`` we invoke ``rustar-aligner --runMode genomeGenerate``
(the STAR index format); the index is the directory ``<outdir>/rustaridx``.

For long reads (``--longreads``) we invoke ``minimap2 -d`` with the ``splice``
preset. minimap2 can index on the fly, but pre-building a ``.mmi`` saves the
seed-table construction cost on every batch. The ``splice`` index works for
both PacBio Iso-Seq and ONT direct-RNA; only the alignment-time flags differ.
"""

from __future__ import annotations

import glob
import logging
import math
import re
import shutil
import subprocess
from pathlib import Path

from varus.align import RUSTAR_EXE, minimap2_index_parts, rustar_index_ok

log = logging.getLogger(__name__)

# BAM stores positions as int32, and minimap2 (2.31) cannot parse a longer
# FASTA record: it logs "failed to parse the first FASTA/FASTQ record" and
# leaves the sequence out of the index, so its reads silently go unmapped.
MAX_SEQUENCE_LENGTH = 2**31 - 1


def _fai_lengths(genome: Path) -> list[tuple[str, int]] | None:
    """(name, length) of every sequence, from ``<genome>.fai`` (built with
    pyfaidx if missing or older than the FASTA); None if that fails."""
    fai = Path(str(genome) + ".fai")
    try:
        if not fai.is_file() or fai.stat().st_mtime < Path(genome).stat().st_mtime:
            from pyfaidx import Faidx
            Faidx(str(genome)).close()
        out = []
        for line in fai.read_text().splitlines():
            name, length = line.split("\t")[:2]
            out.append((name, int(length)))
        return out
    except Exception as e:  # pyfaidx missing, gzip without bgzf, read-only dir
        log.warning("Could not index %s to check its sequence lengths (%s)", genome, e)
        return None


def check_sequence_lengths(genome: Path) -> None:
    """Raise ``ValueError`` if a sequence of ``genome`` is longer than
    2^31 - 1 bp, which neither BAM nor minimap2 can handle (axolotl and
    lungfish chromosomes are). Uses and, if needed, writes ``<genome>.fai``."""
    lengths = _fai_lengths(Path(genome))
    if not lengths:
        return
    too_long = [(n, ln) for n, ln in lengths if ln > MAX_SEQUENCE_LENGTH]
    if too_long:
        shown = ", ".join(f"{n} ({ln / 1e9:.2f} Gbp)" for n, ln in too_long[:5])
        raise ValueError(
            f"{genome}: {len(too_long)} sequence(s) longer than {MAX_SEQUENCE_LENGTH} bp: "
            f"{shown}. BAM cannot store these positions and minimap2 drops such "
            f"sequences; split them into pieces below 2^31 bp first.")


def build_hisat2_index(
    genome: Path,
    outdir: Path,
    threads: int = 4,
    prefix: str = "hisatidx",
) -> Path:
    """Build a HISAT2 index. Returns the index *prefix* path."""
    if not genome.is_file():
        raise FileNotFoundError(f"genome FASTA not found: {genome}")
    if shutil.which("hisat2-build") is None:
        raise RuntimeError("hisat2-build not found on PATH")

    outdir.mkdir(parents=True, exist_ok=True)
    idx_prefix = outdir / prefix
    # Build under a temporary prefix and rename only once hisat2-build has
    # exited 0: a build killed by a job time limit leaves all eight files, the
    # last ones truncated, and hisat2-align segfaults on such an index.
    tmp_prefix = outdir / f"{prefix}.partial"
    for f in _hisat2_index_files(tmp_prefix):
        f.unlink()

    cmd = [
        "hisat2-build",
        "-p", str(threads),
        str(genome),
        str(tmp_prefix),
    ]
    log.info("Running: %s", " ".join(cmd))
    subprocess.run(cmd, check=True)
    built = _hisat2_index_files(tmp_prefix)
    if not built:
        raise RuntimeError(f"hisat2-build wrote no {tmp_prefix}.*.ht2 files")
    for f in _hisat2_index_files(idx_prefix):    # an older index (.ht2 vs .ht2l)
        f.unlink()
    for f in built:
        f.replace(outdir / (prefix + f.name[len(tmp_prefix.name):]))
    log.info("HISAT2 index written with prefix %s", idx_prefix)
    return idx_prefix


def _hisat2_index_files(prefix: Path) -> list[Path]:
    """The ``<prefix>.<n>.ht2`` (or ``.ht2l``, genomes > 4 Gbp) files."""
    return sorted(f for f in prefix.parent.glob(f"{glob.escape(prefix.name)}.*.ht2*")
                  if re.fullmatch(r"\d+\.ht2l?", f.name[len(prefix.name) + 1:]))


# rustar keeps the genome and its suffix array in memory: 815 MB peak to
# index and 1.0 GB to align on an 80 Mbp genome, 2.4 GB while junctions are
# inserted (rustar-aligner 0.2.0, measured 2026-12-02). Larger genomes were
# not measured; STAR needs about 10 bytes per base there too.
RUSTAR_BYTES_PER_BASE = 10
RUSTAR_INSERT_BYTES_PER_BASE = 30


def rustar_index_params(lengths: list[int]) -> tuple[int, int]:
    """``(--genomeSAindexNbases, --genomeChrBinNbits)`` for a genome.

    As the STAR manual advises: ``min(14, log2(genome length) / 2 - 1)``,
    because the default 14 fails or wastes memory on small genomes, and
    ``min(18, log2(max(genome length / number of sequences, 100)))`` for
    assemblies with many scaffolds.
    """
    total = sum(lengths)
    if total <= 0 or not lengths:
        raise ValueError("rustar_index_params: empty genome")
    sa = max(1, min(14, int(math.log2(total) / 2 - 1)))
    chr_bits = min(18, int(math.log2(max(total / len(lengths), 100))))
    return sa, chr_bits


def build_rustar_index(
    genome: Path,
    outdir: Path,
    threads: int = 4,
    prefix: str = "rustaridx",
) -> Path:
    """Build a rustar (STAR-format) index. Returns the index *directory*.

    The index is written to ``<outdir>/<prefix>.partial`` and renamed once
    rustar has exited 0, so a build killed by a time limit is never used.
    """
    if not genome.is_file():
        raise FileNotFoundError(f"genome FASTA not found: {genome}")
    if shutil.which(RUSTAR_EXE) is None:
        raise RuntimeError(f"{RUSTAR_EXE} not found on PATH")
    lengths = _fai_lengths(genome)
    if not lengths:
        raise RuntimeError(f"could not read the sequence lengths of {genome} "
                           "(needed for the rustar index parameters)")
    sa, chr_bits = rustar_index_params([ln for _, ln in lengths])
    total = sum(ln for _, ln in lengths)
    _warn_rustar_memory(total)

    outdir.mkdir(parents=True, exist_ok=True)
    idx_dir = outdir / prefix
    tmp_dir = outdir / f"{prefix}.partial"
    shutil.rmtree(tmp_dir, ignore_errors=True)
    tmp_dir.mkdir()
    cmd = [
        RUSTAR_EXE,
        "--runMode", "genomeGenerate",
        "--runThreadN", str(threads),
        "--genomeDir", str(tmp_dir),
        "--genomeFastaFiles", str(genome),
        "--genomeSAindexNbases", str(sa),
        "--genomeChrBinNbits", str(chr_bits),
        "--outFileNamePrefix", str(tmp_dir) + "/genomeGenerate_",
    ]
    log.info("Running: %s", " ".join(cmd))
    try:
        subprocess.run(cmd, check=True)
    except subprocess.CalledProcessError as e:
        raise RuntimeError(
            f"{RUSTAR_EXE} genomeGenerate exited with status {e.returncode}. Without an "
            f"error message above it probably ran out of memory (about "
            f"{_rustar_gb(total, RUSTAR_BYTES_PER_BASE):.1f} GB needed).") from e
    if not rustar_index_ok(tmp_dir):
        raise RuntimeError(f"{RUSTAR_EXE} wrote no complete index in {tmp_dir}")
    shutil.rmtree(idx_dir, ignore_errors=True)
    tmp_dir.replace(idx_dir)
    log.info("rustar index written to %s", idx_dir)
    return idx_dir


def _rustar_gb(genome_bases: int, bytes_per_base: int) -> float:
    """Memory estimate in GB: the index in memory plus 1 GB for the rest."""
    return genome_bases * bytes_per_base / 2**30 + 1.0


def _warn_rustar_memory(genome_bases: int) -> None:
    """Log what rustar will need for this genome and warn if it is not there."""
    from varus.logan import available_memory_bytes

    need = _rustar_gb(genome_bases, RUSTAR_BYTES_PER_BASE)
    insert = _rustar_gb(genome_bases, RUSTAR_INSERT_BYTES_PER_BASE)
    log.info("rustar needs about %.1f GB of memory for this genome (%.2f Gbp) to index "
             "and to align, and about %.1f GB while `varus run` inserts junctions "
             "into the index", need, genome_bases / 1e9, insert)
    avail = available_memory_bytes()
    if avail is not None and avail / 2**30 < need:
        log.warning("Only %.1f GB of memory is available; rustar may be killed. HISAT2 "
                    "(the default aligner) needs far less.", avail / 2**30)


def build_minimap2_index(
    genome: Path,
    outdir: Path,
    threads: int = 4,
    prefix: str = "mm2idx",
    part_bases: int | None = None,
) -> Path:
    """Build a minimap2 splice index. Returns the ``.mmi`` *file* path.

    Unlike HISAT2, minimap2 produces a single index file rather than a 6-file
    set, so the returned path is the ``.mmi`` itself rather than a stem.
    ``part_bases`` sets minimap2's ``-I`` (genome bases per index part;
    minimap2's default is 8 Gbp).
    """
    if not genome.is_file():
        raise FileNotFoundError(f"genome FASTA not found: {genome}")
    if shutil.which("minimap2") is None:
        raise RuntimeError("minimap2 not found on PATH")

    outdir.mkdir(parents=True, exist_ok=True)
    idx_path = outdir / f"{prefix}.mmi"
    tmp_path = outdir / f"{prefix}.mmi.partial"  # renamed once minimap2 exits 0

    cmd = [
        "minimap2",
        "-t", str(threads),
        "-x", "splice",
        *(["-I", str(int(part_bases))] if part_bases else []),
        "-d", str(tmp_path),
        str(genome),
    ]
    log.info("Running: %s", " ".join(cmd))
    subprocess.run(cmd, check=True)
    tmp_path.replace(idx_path)
    log.info("minimap2 index written to %s", idx_path)
    parts = minimap2_index_parts(idx_path)
    if parts and len(parts) > 1:
        log.info("The index has %d parts (genome > ~8 Gbp); minimap2 loads one at a time "
                 "and VARUS aligns with --split-prefix.", len(parts))
    return idx_path
