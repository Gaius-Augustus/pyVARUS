"""The rustar backend (``--aligner rustar``) and ``--min-intron-len``.

rustar-aligner itself runs only in :func:`test_real_rustar_aligns_short_introns`
(skipped when it is not on PATH); everything else mocks the subprocess and
checks the command lines, the splice-DB schedule and the manifest.
"""

from __future__ import annotations

import random
import shutil
import subprocess
from pathlib import Path

import pytest

from varus import align, cli, index
from varus.assemble import _alignment_introns, bam2hints_introns, hint_gap_limits
from varus.introns import IntronCounts
from varus.strand import write_star_sjdb

from tests.conftest import requires_pysam
from tests.test_assemble import _bam, _c

RUSTAR = shutil.which(align.RUSTAR_EXE)

STAR_LOG = (
    "                                 Started job on |\tDec 02 17:00:20\n"
    "                          Number of input reads |\t50000\n"
    "                      Average input read length |\t200\n"
    "                                    UNIQUE READS:\n"
    "                   Uniquely mapped reads number |\t43210\n"
    "                        Uniquely mapped reads % |\t86.42%\n"
    "        Number of reads mapped to multiple loci |\t197\n"
)


# ---------------------------------------------------------------------------
# Small pieces
# ---------------------------------------------------------------------------

def test_parse_star_log(tmp_path: Path):
    log = tmp_path / "Log.final.out"
    log.write_text(STAR_LOG)
    stats = align.parse_star_log(log, batch_size=50_000)
    assert stats["num_uniq"] == 43210 and abs(stats["uniq_pct"] - 86.42) < 1e-9
    log.write_text("nothing useful\n")
    assert align.parse_star_log(log, batch_size=10) == {"num_uniq": 0, "uniq_pct": 0.0}
    with pytest.raises(FileNotFoundError):
        align.parse_star_log(tmp_path / "nope", batch_size=10)


def test_fasta_to_fastq(tmp_path: Path):
    fa = tmp_path / "r.fasta"
    # wrapped sequence (fastq-dump --fasta 120), a record without sequence,
    # no newline at the end
    fa.write_text(">SRR1.1 1 length=6\nACG\nTAC\n>SRR1.2 2 length=0\n>SRR1.3 3 length=2\nGG")
    fq = tmp_path / "r.fastq"
    assert align.fasta_to_fastq(fa, fq) == 3
    assert fq.read_text() == ("@SRR1.1 1 length=6\nACGTAC\n+\nIIIIII\n"
                              "@SRR1.2 2 length=0\nN\n+\nI\n"
                              "@SRR1.3 3 length=2\nGG\n+\nII\n")


def test_check_min_intron_len():
    align.check_min_intron_len("hisat2", None)
    align.check_min_intron_len("hisat2", 20)
    align.check_min_intron_len("rustar", 15)
    with pytest.raises(ValueError, match="--aligner rustar"):
        align.check_min_intron_len("hisat2", 19)
    with pytest.raises(ValueError, match="at least 4"):
        align.check_min_intron_len("rustar", 3)


def test_write_star_sjdb(tmp_path: Path):
    introns = IntronCounts({
        ("chr2", 5, 19, "-"): 3,
        ("chr1", 101, 115, "+"): 7,
        ("chr1", 20, 40, "."): 1,      # no strand: skipped
        ("chr1", 1, 30, "+"): 1,       # no base before the intron: skipped
    })
    out = tmp_path / "db.tsv"
    assert write_star_sjdb(introns, out) == 2
    # 1-based first and last intron base, as --sjdbFileChrStartEnd expects
    assert out.read_text() == "chr1\t101\t115\t+\nchr2\t5\t19\t-\n"


def test_prune_sjdb_indexes(tmp_path: Path):
    root = tmp_path / "rustar_sjdb"
    for v in (1, 2, 3):
        d = align.sjdb_index_dir(root, v)
        d.mkdir(parents=True)
        (d / "SA").write_text("x")
    align.prune_sjdb_indexes(root, keep=align.sjdb_index_dir(root, 3))
    assert [p.name for p in root.iterdir()] == ["v3"]
    align.prune_sjdb_indexes(root)
    assert not root.exists()
    align.prune_sjdb_indexes(root)          # nothing there: no error


# ---------------------------------------------------------------------------
# Command lines
# ---------------------------------------------------------------------------

def test_hisat2_gets_min_intronlen(tmp_path: Path, monkeypatch):
    monkeypatch.setattr(align.shutil, "which", lambda t: f"/fake/{t}")
    captured = []

    class FakeProc:
        def __init__(self, cmd, **kwargs):
            import io
            captured.append(cmd)
            self.stdout = io.BytesIO() if kwargs.get("stdout") is align.subprocess.PIPE else None

        def wait(self):
            return 0

    monkeypatch.setattr(align.subprocess, "Popen", FakeProc)
    kw = dict(r1=tmp_path / "r.fa", r2=None, index_prefix=tmp_path / "idx",
              batch_dir=tmp_path / "b")
    align.align_batch_hisat2(**kw)
    assert "--min-intronlen" not in captured[0]
    align.align_batch_hisat2(min_intron_len=25, **kw)
    i = captured[2].index("--min-intronlen")
    assert captured[2][i + 1] == "25"
    with pytest.raises(ValueError, match="HISAT2 cannot align introns shorter than 20"):
        align.align_batch_hisat2(min_intron_len=15, **kw)


def _fake_index(d: Path) -> Path:
    d.mkdir(parents=True, exist_ok=True)
    for f in align.RUSTAR_INDEX_FILES:
        (d / f).write_text("x")
    return d


def _fake_rustar(monkeypatch, rc=0, write_bam=True):
    """Replace subprocess.run in varus.align by a rustar that writes its files."""
    monkeypatch.setattr(align.shutil, "which", lambda t: f"/fake/{t}")
    cmds = []

    def run(cmd, **kw):
        cmds.append(list(cmd))
        prefix = Path(cmd[cmd.index("--outFileNamePrefix") + 1])
        # the converted reads exist while rustar runs
        reads = cmd[cmd.index("--readFilesIn") + 1:cmd.index("--outSAMtype")]
        assert all(Path(r).read_text().startswith("@") for r in reads)
        if rc == 0:
            if write_bam:
                (prefix / "Aligned.sortedByCoord.out.bam").write_bytes(b"BAM")
            (prefix / "Log.final.out").write_text(STAR_LOG)
            if "--sjdbInsertSave" in cmd:
                _fake_index(prefix / "_STARgenome")
        return subprocess.CompletedProcess(cmd, rc)

    monkeypatch.setattr(align.subprocess, "run", run)
    return cmds


def _reads(tmp_path: Path):
    r1, r2 = tmp_path / "A_1.fasta", tmp_path / "A_2.fasta"
    r1.write_text(">A.1 1\nACGT\n")
    r2.write_text(">A.1 1\nTTGA\n")
    return r1, r2


def _opt(cmd, name):
    return cmd[cmd.index(name) + 1]


def test_align_batch_rustar_command(tmp_path: Path, monkeypatch):
    cmds = _fake_rustar(monkeypatch)
    r1, r2 = _reads(tmp_path)
    idx = _fake_index(tmp_path / "rustaridx")
    bdir = tmp_path / "b"
    res = align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=bdir, threads=6,
                                   min_intron_len=15)
    cmd = cmds[0]
    assert cmd[0] == "rustar-aligner" and _opt(cmd, "--runThreadN") == "6"
    assert _opt(cmd, "--genomeDir") == str(idx)
    assert _opt(cmd, "--alignIntronMin") == "15"
    assert _opt(cmd, "--outSAMstrandField") == "intronMotif"   # XS for StringTie
    assert _opt(cmd, "--outSAMmode") == "NoQS" and _opt(cmd, "--outBAMcompression") == "1"
    i = cmd.index("--readFilesIn")
    assert [Path(p).name for p in cmd[i + 1:i + 3]] == ["reads_1.fastq", "reads_2.fastq"]
    assert "--sjdbFileChrStartEnd" not in cmd and "--twopassMode" not in cmd
    assert res.bam == bdir / "Aligned.out.bam" and res.bam.read_bytes() == b"BAM"
    assert align.parse_star_log(res.log, 50_000)["num_uniq"] == 43210
    # rustar's working files (FASTQ copies, Log.out, ...) are gone
    assert sorted(p.name for p in bdir.iterdir()) == [
        "Aligned.out.bam", "Log.final.out", "Log.rustar.err"]

    # single-end, rustar's own default intron length
    align.align_batch_rustar(r1, None, index_dir=idx, batch_dir=bdir)
    assert "--alignIntronMin" not in cmds[1]
    i = cmds[1].index("--readFilesIn")
    assert cmds[1][i + 2] == "--outSAMtype"


def test_align_batch_rustar_inserts_junctions_once(tmp_path: Path, monkeypatch):
    cmds = _fake_rustar(monkeypatch)
    r1, r2 = _reads(tmp_path)
    idx = _fake_index(tmp_path / "rustaridx")
    db = tmp_path / "intronDB.sjdb.tsv"
    db.write_text("chr1\t101\t115\t+\n")
    sj = align.sjdb_index_dir(tmp_path / "rustar_sjdb", 4)
    kw = dict(index_dir=idx, batch_dir=tmp_path / "b", sjdb=db, sjdb_index=sj)

    align.align_batch_rustar(r1, r2, **kw)
    assert _opt(cmds[0], "--sjdbFileChrStartEnd") == str(db)
    assert _opt(cmds[0], "--sjdbInsertSave") == "All"
    assert _opt(cmds[0], "--genomeDir") == str(idx)
    assert align.rustar_index_ok(sj) and not (sj.parent / "v4.partial").exists()

    # the next batch with the same DB version aligns against the saved index
    align.align_batch_rustar(r1, r2, **kw)
    assert _opt(cmds[1], "--genomeDir") == str(sj)
    assert "--sjdbFileChrStartEnd" not in cmds[1] and "--sjdbInsertSave" not in cmds[1]

    # no place to save: insert every time; an empty DB is not passed at all
    align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=tmp_path / "b", sjdb=db)
    assert "--sjdbFileChrStartEnd" in cmds[2] and "--sjdbInsertSave" not in cmds[2]
    db.write_text("")
    align.align_batch_rustar(r1, r2, **kw)
    assert "--sjdbFileChrStartEnd" not in cmds[3] and _opt(cmds[3], "--genomeDir") == str(idx)


def test_align_batch_rustar_failures(tmp_path: Path, monkeypatch):
    r1, r2 = _reads(tmp_path)
    idx = _fake_index(tmp_path / "rustaridx")
    bdir = tmp_path / "b"
    _fake_rustar(monkeypatch, rc=1)
    with pytest.raises(RuntimeError, match="status 1: no error message; probably out of memory"):
        align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=bdir)
    assert not (bdir / "rustar").exists()
    # rustar's own error line goes into the message (the log is deleted later)
    (bdir / "Log.rustar.err").write_text(
        "[2026-12-02T15:59:51Z INFO  rustar_aligner] Aligning paired-end reads...\n"
        "Error: I/O error: invalid name prefix (<unknown>)\n\nCaused by:\n"
        "    invalid name prefix\n")
    assert align._last_error_line(bdir / "Log.rustar.err") == (
        "Error: I/O error: invalid name prefix (<unknown>)")
    assert align._last_error_line(bdir / "missing") == ""
    _fake_rustar(monkeypatch, write_bam=False)
    with pytest.raises(RuntimeError, match="wrote no BAM"):
        align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=bdir)
    monkeypatch.setattr(align.shutil, "which", lambda t: None)
    with pytest.raises(RuntimeError, match="rustar-aligner not found"):
        align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=bdir)


# ---------------------------------------------------------------------------
# Index
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("lengths,expect", [
    ([4_000_000], (9, 18)),                 # log2(4e6)/2 - 1 = 9.97
    ([200_000] * 400, (12, 17)),            # 80 Mbp in 400 contigs
    ([3_100_000_000], (14, 18)),            # capped at STAR's defaults
    ([150] * 20_000, (9, 7)),               # many short scaffolds
    ([10], (1, 6)),
])
def test_rustar_index_params(lengths, expect):
    assert index.rustar_index_params(lengths) == expect


def test_build_rustar_index(tmp_path: Path, monkeypatch):
    genome = tmp_path / "g.fa"
    genome.write_text(">chr1\n" + "ACGT" * 2500 + "\n>chr2\n" + "TTGA" * 2500 + "\n")
    outdir = tmp_path / "idx"
    with pytest.raises(FileNotFoundError):
        index.build_rustar_index(tmp_path / "nope.fa", outdir)
    monkeypatch.setattr(index.shutil, "which", lambda _: None)
    with pytest.raises(RuntimeError, match="rustar-aligner not found"):
        index.build_rustar_index(genome, outdir)

    monkeypatch.setattr(index.shutil, "which", lambda t: f"/fake/{t}")
    captured = {}

    def fake_run(cmd, check):
        captured["cmd"] = cmd
        _fake_index(Path(cmd[cmd.index("--genomeDir") + 1]))
        return subprocess.CompletedProcess(cmd, 0)

    monkeypatch.setattr(index.subprocess, "run", fake_run)
    # an older index is replaced
    (outdir / "rustaridx").mkdir(parents=True)
    (outdir / "rustaridx" / "stale").write_text("x")
    out = index.build_rustar_index(genome, outdir, threads=8)
    assert out == outdir / "rustaridx" and align.rustar_index_ok(out)
    assert not (out / "stale").exists() and not (outdir / "rustaridx.partial").exists()
    cmd = captured["cmd"]
    assert cmd[:3] == ["rustar-aligner", "--runMode", "genomeGenerate"]
    assert _opt(cmd, "--runThreadN") == "8" and _opt(cmd, "--genomeFastaFiles") == str(genome)
    # 20 kbp in 2 sequences: min(14, log2(20000)/2 - 1) = 6, log2(10000) = 13
    assert _opt(cmd, "--genomeSAindexNbases") == "6" and _opt(cmd, "--genomeChrBinNbits") == "13"

    # a build that fails leaves the previous index in place
    def failing(cmd, check):
        raise subprocess.CalledProcessError(137, cmd)

    monkeypatch.setattr(index.subprocess, "run", failing)
    with pytest.raises(RuntimeError, match="status 137"):
        index.build_rustar_index(genome, outdir)
    assert align.rustar_index_ok(outdir / "rustaridx")


# ---------------------------------------------------------------------------
# Hints: the intron length window
# ---------------------------------------------------------------------------

def test_hint_gap_limits():
    assert hint_gap_limits(None) == (14, 32)        # bam2hints' defaults
    assert hint_gap_limits(15) == (14, 15)          # Stentor
    assert hint_gap_limits(25) == (14, 25)          # gaps of 15..24 still drop the read
    assert hint_gap_limits(10) == (9, 10)           # closed gaps end below the intron
    with pytest.raises(ValueError):
        hint_gap_limits(0)


@pytest.mark.parametrize("cigar,min_intron,expect", [
    ("20M15N20M", None, []),                        # default: 15..31 drops the alignment
    ("20M15N20M", 15, [(121, 135)]),
    ("20M16N20M", 15, [(121, 136)]),
    ("20M14N20M", 15, []),                          # below it: a deletion, closed
    ("20M15D20M", 15, [(121, 135)]),                # D or N, as in bam2hints
    ("20M15N20M100N20M", 15, [(121, 135), (156, 255)]),
    ("20M20N20M100N20M", 25, []),                   # 15..24 drops it with N = 25
    ("20M10N20M", 10, [(121, 130)]),
    ("20M9N20M30N20M", 10, [(150, 179)]),           # 9 closed, blocks joined
    ("20M12N20M30N20M", 30, [(153, 182)]),          # 12 closed, 30 is an intron
    ("20M12N20M30N20M", None, []),                  # default: a 30 bp gap drops it
])
def test_alignment_introns_min_intron_len(cigar, min_intron, expect):
    max_gap, mi = hint_gap_limits(min_intron)
    assert _alignment_introns(100, _c(cigar), mi, max_gap) == expect


@requires_pysam
def test_bam2hints_introns_min_intron_len(tmp_path: Path):
    bam = _bam(tmp_path / "x.bam", [("chr1", 10_000)], [
        (0, 100, "20M15N20M", 0),
        (0, 100, "20M15N20M", 0),
        (0, 400, "20M16N20M", 16),
        (0, 700, "20M100N20M", 0),
    ])
    assert bam2hints_introns(bam) == {"chr1": {(721, 820): 1}}
    assert bam2hints_introns(bam, min_intron_len=15) == {
        "chr1": {(121, 135): 2, (421, 436): 1, (721, 820): 1}}
    assert bam2hints_introns(bam, min_intron_len=16) == {
        "chr1": {(421, 436): 1, (721, 820): 1}}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def _run_args(tmp_path, *extra):
    return cli.build_parser().parse_args(
        ["run", "Stentor coeruleus", "g.fa", "--runlist", str(tmp_path / "R.tsv"),
         "--index", str(tmp_path / "idx"), *extra])


def test_cli_aligner_and_min_intron_len(tmp_path, capsys):
    a = _run_args(tmp_path)
    assert a.aligner == "hisat2" and a.min_intron_len is None
    a = _run_args(tmp_path, "--aligner", "rustar", "--min-intron-len", "15")
    assert a.aligner == "rustar" and a.min_intron_len == 15
    for bad in (["--aligner", "star"], ["--min-intron-len", "3"], ["--min-intron-len", "x"]):
        with pytest.raises(SystemExit):
            _run_args(tmp_path, *bad)
    capsys.readouterr()
    a = cli.build_parser().parse_args(["index", "g.fa", "--aligner", "rustar"])
    assert a.aligner == "rustar" and a.prefix is None
    a = cli.build_parser().parse_args(["assemble", "g.fa", "--short", "x.bam",
                                       "--min-intron-len", "15"])
    assert a.min_intron_len == 15
    # both are everyday options of `varus run`
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["run", "--help"])
    out = capsys.readouterr().out
    assert "--aligner {hisat2,rustar}" in out and "--min-intron-len N" in out


def test_cli_checks_aligner_combinations(tmp_path):
    cli.check_aligner_args("hisat2", False, None)
    cli.check_aligner_args("hisat2", False, 25)
    cli.check_aligner_args("rustar", False, 15)
    cli.check_aligner_args("hisat2", True, 15)      # long reads: hints only
    with pytest.raises(SystemExit, match="HISAT2 cannot align introns shorter than 20"):
        cli.check_aligner_args("hisat2", False, 15)
    with pytest.raises(SystemExit, match="--longreads always aligns with minimap2"):
        cli.check_aligner_args("rustar", True, None)

    ridx = _fake_index(tmp_path / "rustaridx")
    cli.check_index("rustar", False, ridx)
    cli.check_index("hisat2", False, tmp_path / "hisatidx")
    cli.check_index("hisat2", True, tmp_path / "mm2idx.mmi")
    with pytest.raises(SystemExit, match="not a rustar index directory"):
        cli.check_index("rustar", False, tmp_path / "hisatidx")
    with pytest.raises(SystemExit, match="is a rustar index; add --aligner rustar"):
        cli.check_index("hisat2", False, ridx)


def test_cli_index_dispatches_to_rustar(tmp_path, monkeypatch, capsys):
    genome = tmp_path / "g.fa"
    genome.write_text(">chr1\nACGT\n")
    got = {}

    def fake_build(genome, outdir, threads, prefix):
        got.update(genome=genome, prefix=prefix, threads=threads)
        return outdir / prefix

    monkeypatch.setattr("varus.index.build_rustar_index", fake_build)
    assert cli.main(["index", str(genome), "--outdir", str(tmp_path / "idx"),
                     "--aligner", "rustar", "--threads", "3"]) == 0
    assert got == {"genome": genome, "prefix": "rustaridx", "threads": 3}
    assert capsys.readouterr().out.strip() == str(tmp_path / "idx" / "rustaridx")
    with pytest.raises(SystemExit, match="--longreads always aligns with minimap2"):
        cli.main(["index", str(genome), "--aligner", "rustar", "--longreads"])


def test_cli_run_refuses_short_introns_with_hisat2(tmp_path, monkeypatch):
    genome = tmp_path / "g.fa"
    genome.write_text(">chr1\nACGT\n")
    argv = ["run", "Stentor coeruleus", str(genome), "--runlist", str(tmp_path / "R.tsv"),
            "--index", str(tmp_path / "hisatidx"), "--outdir", str(tmp_path / "o")]
    with pytest.raises(SystemExit, match="use --aligner rustar"):
        cli.main(argv + ["--min-intron-len", "15"])
    with pytest.raises(SystemExit, match="not a rustar index directory"):
        cli.main(argv + ["--aligner", "rustar", "--min-intron-len", "15"])


# ---------------------------------------------------------------------------
# Controller and replay
# ---------------------------------------------------------------------------

# chr1 with a donor at 11 and acceptors ending at each of ACCEPTOR_ENDS
ACCEPTOR_ENDS = list(range(30, 150, 3))


def _genome_with_introns(path: Path) -> None:
    seq = list("a" * 200)
    seq[10:12] = "gt"
    for end in ACCEPTOR_ENDS:
        seq[end - 1] = "g"              # 'ag' at end-1..end (1-based)
    path.write_text(">chr1\n" + "".join(seq) + "\n")


def _mock_rustar_run(monkeypatch, first=10):
    """Mock stack of a rustar run: the first batch finds ``first`` junctions,
    every later batch one more."""
    import varus.controller as vc
    from varus import download
    from varus.download import BatchPaths
    from varus.tiles import BAMStats

    calls = {"align": [], "hisat2": 0}
    seen = []

    def fake_download(accession, n, x, paired, outdir, **kw):
        bdir = download.batch_dir_for(outdir, accession, n, x)
        bdir.mkdir(parents=True, exist_ok=True)
        r1 = bdir / f"{accession}.fasta"
        r1.write_text(">r\nACGT\n")
        return BatchPaths(r1=r1, r2=None, batch_dir=bdir)

    def fake_rustar(r1, r2, *, index_dir, batch_dir, threads, sjdb=None, sjdb_index=None,
                    min_intron_len=None, **kw):
        calls["align"].append({
            "db": sjdb.read_text() if sjdb is not None else None,
            "sjdb_index": sjdb_index, "min_intron_len": min_intron_len,
            "index_dir": index_dir})
        if sjdb_index is not None:
            _fake_index(sjdb_index)
        bam = batch_dir / "Aligned.out.bam"
        bam.write_bytes(b"BAM")
        logp = batch_dir / "Log.final.out"
        logp.write_text(STAR_LOG)
        return align.AlignmentResult(bam=bam, log=logp)

    def fake_hisat2(*a, **k):
        calls["hisat2"] += 1
        raise AssertionError("HISAT2 must not run with --aligner rustar")

    def fake_scan(bam, tile_size):
        seen.append(bam)
        n = first + len(seen) - 1
        stats = BAMStats(umr_counts={("chr1", 0): 100}, n_reads=100, n_spliced=50)
        return stats, IntronCounts({("chr1", 11, e, "."): 1 for e in ACCEPTOR_ENDS[:n]})

    def fake_merge(bams, out, threads=4, compression=None, **kw):
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_bytes(b"MERGED")
        return out

    monkeypatch.setattr(vc, "download_batch", fake_download)
    monkeypatch.setattr(vc, "align_batch_rustar", fake_rustar)
    monkeypatch.setattr(vc, "align_batch_hisat2", fake_hisat2)
    monkeypatch.setattr(vc, "scan_batch_bam", fake_scan)
    monkeypatch.setattr(vc, "merge_bams", fake_merge)
    return calls


@requires_pysam
def test_controller_rustar_run(tmp_path: Path, monkeypatch):
    from varus.controller import RUSTAR_DB_GROWTH, Controller, RunState
    from varus.provenance import (MANIFEST_NAME, SPLICE_LOG_NAME, SpliceDBSnapshots,
                                  read_manifest)
    from tests.test_speedups import _cfg, _rec

    cfg = _cfg(tmp_path, max_batches=12, aligner="rustar", min_intron_len=15,
               index_prefix=_fake_index(tmp_path / "rustaridx"))
    _genome_with_introns(cfg.genome)
    runs = [RunState.from_record(_rec("R0", spots=5_000_000), cfg.batch_size, random.Random(0))]
    calls = _mock_rustar_run(monkeypatch)
    monkeypatch.setattr("varus.controller.aligner_version",
                        lambda a: "rustar-aligner 0.2.0 (32fbbc1)" if a == "rustar" else a)
    ctrl = Controller(cfg, runs)
    assert ctrl.run() == 0
    assert calls["hisat2"] == 0 and len(calls["align"]) == 12

    header, rows = read_manifest(cfg.outdir / MANIFEST_NAME)
    assert header["aligner"] == "rustar" and header["min_intron_len"] == "15"
    assert header["aligner_version"] == "rustar-aligner 0.2.0 (32fbbc1)"
    assert all(c["min_intron_len"] == 15 for c in calls["align"])
    assert all(c["index_dir"] == cfg.index_prefix for c in calls["align"])

    # The DB holds 10, 11, 12, ... junctions after batch 1, 2, 3, ...; a new
    # version is written only when it has grown by RUSTAR_DB_GROWTH.
    snaps = SpliceDBSnapshots(cfg.outdir / SPLICE_LOG_NAME)
    assert snaps.fmt == "sjdb"
    sizes = [len(snaps.lines(v)) for v in range(1, snaps.max_version + 1)]
    want, last = [], 0
    for n in range(10, 10 + 12):
        if not last or n >= RUSTAR_DB_GROWTH * last:
            want.append(n)
            last = n
    assert sizes == want == [10, 12, 15, 18]
    assert snaps.lines(1)[0] == "chr1\t11\t30\t+"

    # every batch got the DB version of its manifest row, and the index
    # directory of exactly that version
    versions = [r["db_version"] for r in rows]
    assert versions[0] == 0 and versions == sorted(versions) and versions[-1] == 4
    for r, c in zip(rows, calls["align"]):
        if r["db_version"] == 0:
            assert c["db"] is None and c["sjdb_index"] is None
        else:
            assert c["db"] == "".join(ln + "\n" for ln in snaps.lines(r["db_version"]))
            assert c["sjdb_index"] == cfg.outdir / "rustar_sjdb" / f"v{r['db_version']}"
    # the saved indexes are deleted at the end
    assert not (cfg.outdir / "rustar_sjdb").exists()
    text = (cfg.outdir / "CITATIONS.md").read_text()
    assert "rustar-aligner" in text and "10.1093/bioinformatics/bts635" in text
    assert "10.1038/s41587-019-0201-4" not in text       # HISAT2 was not used


@requires_pysam
def test_replay_rustar_run(tmp_path: Path, monkeypatch):
    from varus.controller import Controller, RunState
    from varus.provenance import MANIFEST_NAME, SPLICE_LOG_NAME, SpliceDBSnapshots, read_manifest
    from varus.replay import ReplayConfig, replay
    from tests.test_speedups import _cfg, _rec

    ridx = _fake_index(tmp_path / "rustaridx")
    cfg = _cfg(tmp_path / "orig", max_batches=6, aligner="rustar", min_intron_len=15,
               index_prefix=ridx)
    cfg.outdir.parent.mkdir(parents=True)
    _genome_with_introns(cfg.genome)
    runs = [RunState.from_record(_rec("R0", spots=5_000_000), cfg.batch_size, random.Random(0))]
    orig = _mock_rustar_run(monkeypatch)
    assert Controller(cfg, runs).run() == 0
    manifest = cfg.outdir / MANIFEST_NAME

    got = []
    assembled = {}

    def fake_rustar(r1, r2, *, index_dir, batch_dir, threads, sjdb=None, sjdb_index=None,
                    min_intron_len=None, **kw):
        got.append({"db": sjdb.read_text() if sjdb is not None else None,
                    "sjdb_index": sjdb_index, "min_intron_len": min_intron_len,
                    "index_dir": index_dir})
        bam = batch_dir / "Aligned.out.bam"
        bam.write_bytes(b"BAM")
        logp = batch_dir / "Log.final.out"
        logp.write_text(STAR_LOG)
        return align.AlignmentResult(bam=bam, log=logp)

    def fake_download(accession, n, x, paired, outdir, **kw):
        from varus import download
        from varus.download import BatchPaths
        bdir = download.batch_dir_for(outdir, accession, n, x)
        bdir.mkdir(parents=True, exist_ok=True)
        r1 = bdir / f"{accession}.fasta"
        r1.write_text(">r\nACGT\n")
        return BatchPaths(r1=r1, r2=None, batch_dir=bdir)

    def fake_merge(bams, out, threads=4, compression=None, **kw):
        out.write_bytes(b"MERGED")
        return out

    def fake_assemble(bam, genome, outdir, *, longreads, threads=1, min_intron_len=None, **kw):
        assembled["min_intron_len"] = min_intron_len
        return {"stringtie_version": "fake", "assembly": "stringtie.gtf",
                "assembly_md5": "0", "hints": "hints.gff", "hints_md5": "0"}

    monkeypatch.setattr("varus.replay.download_batch", fake_download)
    monkeypatch.setattr("varus.replay.align_batch_rustar", fake_rustar)
    monkeypatch.setattr("varus.replay.merge_bams", fake_merge)
    monkeypatch.setattr("varus.replay.assemble_bam", fake_assemble)
    out = tmp_path / "replayed"
    rc = replay(ReplayConfig(manifest=manifest, genome=cfg.genome, index=ridx, outdir=out))
    assert rc == 0
    # same DB content and --min-intron-len per batch as in the original run
    assert [(c["db"], c["min_intron_len"]) for c in got] == [
        (c["db"], c["min_intron_len"]) for c in orig["align"]]
    _, rows = read_manifest(manifest)
    for r, c in zip(rows, got):
        want = (out / "replay" / "rustar_sjdb" / f"v{r['db_version']}"
                if r["db_version"] else None)
        assert c["sjdb_index"] == want and c["index_dir"] == ridx
    assert assembled["min_intron_len"] == 15
    assert SpliceDBSnapshots(cfg.outdir / SPLICE_LOG_NAME).fmt == "sjdb"

    # the wrong kind of index is refused before anything is downloaded
    with pytest.raises(SystemExit, match="not a rustar index directory"):
        replay(ReplayConfig(manifest=manifest, genome=cfg.genome,
                            index=tmp_path / "hisatidx", outdir=tmp_path / "r2"))


# ---------------------------------------------------------------------------
# The real aligner
# ---------------------------------------------------------------------------

def _short_intron_genome(rng: random.Random, n_genes=30, intron_lens=(15, 16)):
    """One contig of genes whose introns are 15 or 16 bp long (GT..AG, + strand).

    Returns (sequence, introns as 1-based (start, end), mRNAs).
    """
    def rand(n):
        return "".join(rng.choices("ACGT", weights=[33, 17, 17, 33], k=n))

    parts, introns, mrnas, pos = [], [], [], 0
    for _ in range(n_genes):
        spacer = rand(300)
        parts.append(spacer)
        pos += len(spacer)
        mrna = []
        n_exons = rng.randint(3, 5)
        for e in range(n_exons):
            exon = rand(rng.randint(150, 300))
            parts.append(exon)
            mrna.append(exon)
            pos += len(exon)
            if e < n_exons - 1:
                il = rng.choice(intron_lens)
                parts.append("GT" + rand(il - 4) + "AG")
                introns.append((pos + 1, pos + il))
                pos += il
        mrnas.append("".join(mrna))
    parts.append(rand(300))
    return "".join(parts), introns, mrnas


@requires_pysam
@pytest.mark.skipif(RUSTAR is None, reason="rustar-aligner not on PATH")
def test_real_rustar_aligns_short_introns(tmp_path: Path):
    """rustar finds 15/16 bp introns with --min-intron-len 15 and none without;
    the hints follow the same limit; a saved junction index gives the same BAM."""
    import pysam

    from varus.assemble import write_hints

    rng = random.Random(11)
    seq, introns, mrnas = _short_intron_genome(rng)
    genome = tmp_path / "genome.fa"
    genome.write_text(">contig1\n" + "\n".join(
        seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    comp = str.maketrans("ACGT", "TGCA")
    r1, r2 = tmp_path / "S_1.fasta", tmp_path / "S_2.fasta"
    with open(r1, "w") as f1, open(r2, "w") as f2:
        for i in range(1, 3001):
            m = rng.choice(mrnas)
            frag = min(len(m), rng.randint(180, 300))
            st = rng.randint(0, len(m) - frag)
            fr = m[st:st + frag]
            f1.write(f">S.{i} {i} length=100\n{fr[:100]}\n")
            f2.write(f">S.{i} {i} length=100\n{fr.translate(comp)[::-1][:100]}\n")

    idx = index.build_rustar_index(genome, tmp_path / "idx", threads=2)

    def found(bam):
        got = set()
        with pysam.AlignmentFile(str(bam)) as f:
            for read in f:
                pos = read.reference_start
                for op, ln in read.cigartuples:
                    if op == 3:
                        got.add((pos + 1, pos + ln))
                    if op in (0, 2, 3, 7, 8):
                        pos += ln
        return got

    truth = set(introns)
    # rustar's default (21 bp): the introns come out as deletions
    res = align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=tmp_path / "default",
                                   threads=2)
    assert not found(res.bam) & truth

    res = align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=tmp_path / "min15",
                                   threads=2, min_intron_len=15)
    got = found(res.bam)
    assert len(got & truth) >= 0.9 * len(truth)
    assert align.parse_star_log(res.log, 3000)["uniq_pct"] > 90
    with pysam.AlignmentFile(str(res.bam)) as f:
        assert f.header["HD"]["SO"] == "coordinate"
        spliced = [r for r in f if "N" in r.cigarstring]
    assert spliced and all(r.has_tag("XS") and r.get_tag("XS") == "+" and r.has_tag("NH")
                           for r in spliced)

    # hints.gff: nothing with bam2hints' 32 bp, the introns with 15
    hints = tmp_path / "hints.gff"
    assert write_hints(res.bam, genome, hints) < 0.1 * len(truth)
    n = write_hints(res.bam, genome, hints, min_intron_len=15)
    rows = [ln.split("\t") for ln in hints.read_text().splitlines()]
    assert n == len(rows) >= 0.9 * len(truth)
    hinted = {(int(c[3]), int(c[4])) for c in rows}
    assert len(hinted & truth) >= 0.9 * len(truth)
    assert all(c[6] == "+" for c in rows if (int(c[3]), int(c[4])) in truth)

    # known junctions: inserted and saved once, then reused with the same result
    db = tmp_path / "intronDB.sjdb.tsv"
    write_star_sjdb(IntronCounts({("contig1", s, e, "+"): 1 for s, e in sorted(truth)}), db)
    sj = align.sjdb_index_dir(tmp_path / "rustar_sjdb", 1)
    kw = dict(index_dir=idx, batch_dir=tmp_path / "sjdb", threads=2, min_intron_len=15,
              sjdb=db, sjdb_index=sj)

    def records(bam):
        with pysam.AlignmentFile(str(bam)) as f:
            return [(r.query_name, r.flag, r.reference_start, r.cigarstring) for r in f]

    first = records(align.align_batch_rustar(r1, r2, **kw).bam)
    assert align.rustar_index_ok(sj)
    assert records(align.align_batch_rustar(r1, r2, **kw).bam) == first
    assert len(found(tmp_path / "sjdb" / "Aligned.out.bam") & truth) >= len(got & truth)
