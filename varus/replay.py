"""``varus replay``: rebuild VARUS.bam from its manifest.

Reads ``VARUS.manifest.tsv`` and ``VARUS.splicedb.log.gz`` (see
:mod:`varus.provenance`), downloads the same spot ranges from SRA again,
aligns each batch against the splice-site DB version it was aligned with in
the original run, with the aligner (HISAT2, rustar or minimap2), the
``--min-intron-len``, the ``--max-intron-len`` and the aligner thread count of
the original run (HISAT2 2.2 places some reads differently with a different
``-p``), and merges the batch BAMs into ``VARUS.bam``.

No sampling happens: the batches are fixed by the manifest. The result
holds the same alignments as the original BAM as long as SRA still serves
the runs and the same aligner version is used; the order of records with
equal coordinates may differ.

Batches of runs sampled from local FASTQ files (``varus run --fastq``) are
extracted from those files again; the manifest header records their paths
(``local_fastq.<name>``), ``--fastq-dir`` points to them if they moved.
"""

from __future__ import annotations

import logging
import shutil
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional

from varus import __version__
from varus.assemble import EXIT_ASSEMBLY_FAILED, assemble_bam
from varus.citations import write_citations
from varus.align import (
    SHORT_READ_ALIGNERS,
    align_batch_hisat2,
    align_batch_minimap2,
    align_batch_rustar,
    count_minimap2_quality,
    parse_hisat2_log,
    parse_star_log,
    prune_sjdb_indexes,
    rustar_index_ok,
    sjdb_index_dir,
)
from varus.download import download_batch
from varus.localreads import (
    LocalReadsError, extract_local_batch, index_local_runs,
)
from varus.merge import merge_bams
from varus.provenance import (
    SPLICE_LOG_NAME,
    SpliceDBSnapshots,
    aligner_version,
    file_md5,
    read_manifest,
    tool_version,
)

log = logging.getLogger(__name__)

EXIT_INCOMPLETE = 2      # some batches could not be downloaded or aligned
MERGE_EVERY = 100        # batch BAMs per intermediate merge

# uniq_pct is written with 4 decimals; anything beyond rounding is a real
# difference (other reads, other aligner version, other DB).
_UNIQ_TOL = 0.01


@dataclass
class ReplayConfig:
    manifest: Path
    genome: Path
    index: Path
    outdir: Path
    threads: int = 4
    parallel_downloads: int = 4
    splice_db_log: Optional[Path] = None
    skip_genome_check: bool = False
    keep_batches: bool = False
    fastq_dir: Optional[Path] = None


def _local_runs(cfg: ReplayConfig, header: dict, rows: List[dict]) -> dict:
    """Index the local FASTQ files of the ``--fastq`` runs in the manifest.

    Returns ``{accession: LocalRun}`` for the runs that have batches in
    ``rows``. A file is looked for at its recorded path, then under
    ``--fastq-dir`` by its base name.
    """
    needed = {r["accession"] for r in rows}
    specs, names = [], []
    for key, val in header.items():
        if not key.startswith("local_fastq."):
            continue
        acc = key[len("local_fastq."):]
        if acc not in needed:
            continue
        paths = []
        for p in val.split(","):
            p = Path(p)
            if not p.is_file() and cfg.fastq_dir is not None:
                alt = cfg.fastq_dir / p.name
                if alt.is_file():
                    p = alt
            if not p.is_file():
                raise SystemExit(
                    f"{p}: local FASTQ file of run {acc} not found; pass --fastq-dir "
                    "with the directory it is in now")
            paths.append(p)
        specs.append((paths[0], paths[1] if len(paths) > 1 else None))
        names.append(acc)
    if not specs:
        return {}
    log.info("Indexing the local FASTQ files of %d run(s)", len(specs))
    try:
        runs = index_local_runs(specs, threads=cfg.threads, names=names)
    except LocalReadsError as e:
        raise SystemExit(str(e))
    return {r.name: r for r in runs}


def _check_genome(cfg: ReplayConfig, header: dict) -> None:
    want = header.get("genome_md5", "")
    if not want or cfg.skip_genome_check:
        if not want:
            log.warning("Manifest has no genome checksum; cannot verify %s", cfg.genome)
        return
    log.info("Checking the genome's MD5 (%s)", cfg.genome)
    got = file_md5(cfg.genome)
    if got != want:
        raise SystemExit(
            f"{cfg.genome}: MD5 {got or '(unreadable)'} differs from the genome the BAM "
            f"was built on ({header.get('genome', '?')}, MD5 {want}). Use the same "
            "assembly file; if it only differs in formatting (line width, compression "
            "removed), pass --skip-genome-check."
        )


def _check_versions(header: dict) -> None:
    if header.get("varus_version") and header["varus_version"] != __version__:
        log.warning("Manifest written by varus %s, replaying with %s",
                    header["varus_version"], __version__)
    aligner = header.get("aligner", "hisat2")
    for key, exe, have in (("aligner_version", aligner, aligner_version(aligner)),
                           ("samtools_version", "samtools", tool_version("samtools"))):
        want = header.get(key)
        if want and have != want:
            log.warning("%s version differs: manifest '%s', here '%s'; alignments may "
                        "differ slightly", exe, want, have)


def _short_read_setup(cfg: ReplayConfig, header: dict) -> str:
    """The aligner of a short-read run, from the manifest.

    Manifests written before pyVARUS could align with rustar have no
    ``aligner`` key: HISAT2.
    """
    aligner = header.get("aligner") or "hisat2"
    if aligner not in SHORT_READ_ALIGNERS:
        raise SystemExit(f"{cfg.manifest}: unknown aligner '{aligner}' (this varus "
                         f"knows {', '.join(SHORT_READ_ALIGNERS)})")
    if aligner == "rustar" and not rustar_index_ok(cfg.index):
        raise SystemExit(
            f"{cfg.index} is not a rustar index directory. The original run aligned "
            "with rustar; build the index with `varus index --aligner rustar` and "
            "pass its directory (.../rustaridx) as --index.")
    return aligner


def _intron_len(header: dict, key: str) -> Optional[int]:
    """``min_intron_len`` or ``max_intron_len`` of the run; None if the run
    did not set it or its manifest has no such key (the aligner's default)."""
    val = header.get(key, "")
    try:
        return int(val) if val != "" else None
    except ValueError:
        return None


def replay(cfg: ReplayConfig) -> int:
    """Rebuild VARUS.bam; returns 0, or EXIT_INCOMPLETE if batches are missing."""
    header, rows = read_manifest(cfg.manifest)
    if not rows:
        raise SystemExit(f"{cfg.manifest}: no batches; the original run wrote no BAM")
    longreads = header.get("mode") == "longreads"
    log_path = cfg.splice_db_log or (cfg.manifest.parent / header.get(
        "splice_db_log", SPLICE_LOG_NAME))
    need_db = any(r["db_version"] > 0 for r in rows)
    if need_db and not log_path.is_file():
        raise SystemExit(
            f"{log_path} not found. Batches were aligned with a splice-site DB whose "
            f"versions are recorded only there; pass it with --splice-db-log."
        )
    snaps = SpliceDBSnapshots(log_path) if need_db else None

    _check_genome(cfg, header)
    _check_versions(header)
    aligner = "minimap2" if longreads else _short_read_setup(cfg, header)
    min_intron_len = _intron_len(header, "min_intron_len")
    max_intron_len = _intron_len(header, "max_intron_len")
    rustar = aligner == "rustar"
    db_name = ("intronDB.junc.bed" if longreads
               else "intronDB.sjdb.tsv" if rustar else "intronDB.splice_sites")
    batch_size = int(header.get("batch_size") or 0)
    min_mapq = int(header.get("min_mapq") or (1 if longreads else 60))

    outdir = cfg.outdir
    outdir.mkdir(parents=True, exist_ok=True)
    work = outdir / "replay"
    work.mkdir(exist_ok=True)
    sjdb_root = work / "rustar_sjdb"   # rustar index with the DB version inserted
    K = max(1, int(cfg.parallel_downloads))
    log.info("Replaying %d downloads (%s batches) from %s", len(rows),
             header.get("batches", "?"), cfg.manifest)

    local = _local_runs(cfg, header, rows)

    def fetch(r):
        lr = local.get(r["accession"])
        if lr is not None:
            return extract_local_batch(lr, r["n"], r["x"], work)
        return download_batch(r["accession"], r["n"], r["x"], r["paired"], work)

    bams: List[Path] = []
    parts: List[Path] = []
    missing: List[dict] = []
    n_diff = 0
    with ThreadPoolExecutor(max_workers=K, thread_name_prefix="replay-dl") as ex:
        pending: deque = deque()
        it = iter(rows)
        for r in it:
            pending.append((r, ex.submit(fetch, r)))
            if len(pending) >= K:
                break
        while pending:
            r, fut = pending.popleft()
            nxt = next(it, None)
            if nxt is not None:
                pending.append((nxt, ex.submit(fetch, nxt)))
            try:
                paths = fut.result()
            except Exception as e:
                log.error("batch %d (%s %d-%d): download failed: %s",
                          r["batch"], r["accession"], r["n"], r["x"], e)
                missing.append({**r, "reason": "download failed"})
                continue
            db = None
            if snaps is not None and r["db_version"] > 0:
                db = snaps.write(r["db_version"], paths.batch_dir / db_name)
            try:
                if longreads:
                    res = align_batch_minimap2(
                        reads=paths.r1, index=cfg.index, batch_dir=paths.batch_dir,
                        threads=r["align_threads"], preset=r["preset"] or "pacbio",
                        junc_bed=db, sort_threads=_sort_threads(cfg.threads),
                        max_intron_len=max_intron_len,
                    )
                    uniq = count_minimap2_quality(res.bam, min_mapq=min_mapq)["uniq_pct"]
                else:
                    spots = batch_size if r["n_batches"] == 1 and batch_size else (
                        r["x"] - r["n"] + 1)
                    if rustar:
                        # one junction insertion per DB version, as in the run
                        sjdb_index = (sjdb_index_dir(sjdb_root, r["db_version"])
                                      if db is not None else None)
                        res = align_batch_rustar(
                            r1=paths.r1, r2=paths.r2, index_dir=cfg.index,
                            batch_dir=paths.batch_dir, threads=r["align_threads"],
                            sjdb=db, sjdb_index=sjdb_index, min_intron_len=min_intron_len,
                            max_intron_len=max_intron_len,
                        )
                        prune_sjdb_indexes(sjdb_root, keep=sjdb_index)
                        uniq = parse_star_log(res.log, batch_size=spots)["uniq_pct"]
                    else:
                        res = align_batch_hisat2(
                            r1=paths.r1, r2=paths.r2, index_prefix=cfg.index,
                            batch_dir=paths.batch_dir, threads=r["align_threads"],
                            intron_db=db, sort_threads=_sort_threads(cfg.threads),
                            min_intron_len=min_intron_len, max_intron_len=max_intron_len,
                        )
                        uniq = parse_hisat2_log(res.log, batch_size=spots)["uniq_pct"]
            except RuntimeError as e:
                log.error("batch %d (%s %d-%d): alignment failed: %s",
                          r["batch"], r["accession"], r["n"], r["x"], e)
                missing.append({**r, "reason": "alignment failed"})
                continue
            if abs(uniq - r["uniq_pct"]) > _UNIQ_TOL:
                n_diff += 1
                log.warning("batch %d (%s %d-%d): uniquely mapped %.4f%%, original %.4f%%",
                            r["batch"], r["accession"], r["n"], r["x"], uniq, r["uniq_pct"])
            if not cfg.keep_batches:
                for p in paths.as_list() + ([db] if db else []):
                    Path(p).unlink(missing_ok=True)
            bams.append(res.bam)
            log.info("Replayed %d/%d: %s %d-%d", r["batch"], len(rows),
                     r["accession"], r["n"], r["x"])
            if len(bams) >= MERGE_EVERY:
                parts.append(merge_bams(bams, work / f"part_{len(parts):04d}.bam",
                                        threads=cfg.threads, compression=1))
                _remove(bams, cfg.keep_batches)
                bams = []

    prune_sjdb_indexes(sjdb_root)
    inputs = parts + bams
    complete = not missing
    name = "VARUS.bam" if complete else "VARUS.incomplete.bam"
    if inputs:
        out = merge_bams(inputs, outdir / name, threads=cfg.threads)
        log.info("Replayed BAM: %s", out)
        _remove(inputs, cfg.keep_batches)
    if not cfg.keep_batches:
        shutil.rmtree(work / "batches", ignore_errors=True)
        _prune(work)
    if n_diff:
        log.warning("%d batch(es) differ in their uniquely-mapped share from the "
                    "original run (see warnings above)", n_diff)
    if not complete:
        miss = outdir / "replay_missing.tsv"
        with open(miss, "w", encoding="utf-8") as f:
            f.write("batch\taccession\tn\tx\treason\n")
            for r in missing:
                f.write(f"{r['batch']}\t{r['accession']}\t{r['n']}\t{r['x']}\t{r['reason']}\n")
        log.error("%d of %d downloads could not be replayed (listed in %s); the BAM "
                  "is incomplete and was written as %s", len(missing), len(rows), miss, name)
        return EXIT_INCOMPLETE
    return _assemble(cfg, header, outdir / name, longreads)


def _assemble(cfg: ReplayConfig, header: dict, bam: Path, longreads: bool) -> int:
    """stringtie.gtf and hints.gff of the rebuilt BAM, compared with the original."""
    threads = int(header.get("stringtie_threads") or cfg.threads)
    try:
        got = assemble_bam(bam, cfg.genome, cfg.outdir, longreads=longreads, threads=threads,
                           min_intron_len=_intron_len(header, "min_intron_len"),
                           max_intron_len=_intron_len(header, "max_intron_len"))
    except (RuntimeError, OSError, ValueError) as e:
        log.error("Assembly of %s failed: %s", bam, e)
        return EXIT_ASSEMBLY_FAILED
    if header.get("stringtie_version") and header["stringtie_version"] != got["stringtie_version"]:
        log.warning("stringtie version differs: manifest '%s', here '%s'",
                    header["stringtie_version"], got["stringtie_version"])
    for key, name in (("assembly_md5", got["assembly"]), ("hints_md5", got["hints"])):
        if header.get(key) and header[key] != got[key]:
            log.warning("%s differs from the original run's (fingerprint %s, original "
                        "%s)", name, got[key], header[key])
    write_citations(cfg.outdir, mode="longreads" if longreads else "shortreads",
                    logan=header.get("logan") == "1", subcommand="replay",
                    aligner=header.get("aligner") or "hisat2")
    return 0


def _sort_threads(threads: int) -> int:
    return max(1, min(4, threads - 1))


def _remove(paths: List[Path], keep: bool) -> None:
    if keep:
        return
    for p in paths:
        Path(p).unlink(missing_ok=True)


def _prune(d: Path) -> None:
    try:
        if d.is_dir() and not any(d.iterdir()):
            d.rmdir()
    except OSError:
        pass
