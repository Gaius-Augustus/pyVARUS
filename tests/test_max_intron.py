"""``--max-intron-len``: the longest intron for every aligner and for ``hints.gff``.

The aligners themselves run only in the ``test_real_*`` tests at the end
(each skipped when its aligner is not on PATH); everything else mocks the
subprocess and checks the command lines, the checks and the manifest.
"""

from __future__ import annotations

import random
import shutil
from pathlib import Path
from unittest.mock import MagicMock, patch

import pytest

from varus import align, cli, index
from varus.assemble import _alignment_introns, bam2hints_introns, hint_gap_limits

from tests.conftest import requires_pysam
from tests.test_assemble import _bam, _c
from tests.test_rustar import (
    STAR_LOG, _fake_index, _fake_rustar, _genome_with_introns, _mock_rustar_run, _opt,
    _reads, _run_args, _short_intron_genome,
)

HISAT2 = shutil.which("hisat2")
HISAT2_BUILD = shutil.which("hisat2-build")
MINIMAP2 = shutil.which("minimap2")
RUSTAR = shutil.which(align.RUSTAR_EXE)
SAMTOOLS = shutil.which("samtools")


# ---------------------------------------------------------------------------
# The check
# ---------------------------------------------------------------------------

def test_check_max_intron_len():
    align.check_max_intron_len(None)
    align.check_max_intron_len(None, 15)
    align.check_max_intron_len(20)
    align.check_max_intron_len(20_000, 15)
    with pytest.raises(ValueError, match="at least 20"):
        align.check_max_intron_len(19)
    with pytest.raises(ValueError, match="at least 20"):
        align.check_max_intron_len(16, 15)
    with pytest.raises(ValueError, match="--max-intron-len 25 must be greater than "
                                         "--min-intron-len 25"):
        align.check_max_intron_len(25, 25)
    with pytest.raises(ValueError, match="greater than --min-intron-len 30"):
        align.check_max_intron_len(20, 30)


# ---------------------------------------------------------------------------
# Command lines
# ---------------------------------------------------------------------------

class _FakePopen:
    captured: list = []

    def __init__(self, cmd, **kwargs):
        import io
        _FakePopen.captured.append(list(cmd))
        self.stdout = io.BytesIO() if kwargs.get("stdout") is align.subprocess.PIPE else None

    def wait(self):
        return 0


def _capture_popen(monkeypatch):
    monkeypatch.setattr(align.shutil, "which", lambda t: f"/fake/{t}")
    _FakePopen.captured = []
    monkeypatch.setattr(align.subprocess, "Popen", _FakePopen)
    return _FakePopen.captured


def test_hisat2_gets_max_intronlen(tmp_path: Path, monkeypatch):
    captured = _capture_popen(monkeypatch)
    kw = dict(r1=tmp_path / "r.fa", r2=None, index_prefix=tmp_path / "idx",
              batch_dir=tmp_path / "b")
    align.align_batch_hisat2(**kw)
    assert "--max-intronlen" not in captured[0]          # HISAT2's own 500,000
    align.align_batch_hisat2(max_intron_len=20_000, **kw)
    assert _opt(captured[2], "--max-intronlen") == "20000"
    assert "--min-intronlen" not in captured[2]
    align.align_batch_hisat2(min_intron_len=25, max_intron_len=5_000, **kw)
    assert _opt(captured[4], "--min-intronlen") == "25"
    assert _opt(captured[4], "--max-intronlen") == "5000"
    with pytest.raises(ValueError, match="greater than --min-intron-len 25"):
        align.align_batch_hisat2(min_intron_len=25, max_intron_len=25, **kw)
    with pytest.raises(ValueError, match="at least 20"):
        align.align_batch_hisat2(max_intron_len=19, **kw)


def test_align_batch_rustar_max_intron_len(tmp_path: Path, monkeypatch):
    cmds = _fake_rustar(monkeypatch)
    r1, r2 = _reads(tmp_path)
    idx = _fake_index(tmp_path / "rustaridx")
    bdir = tmp_path / "b"
    align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=bdir, threads=6,
                             min_intron_len=15, max_intron_len=20_000)
    cmd = cmds[0]
    assert _opt(cmd, "--alignIntronMin") == "15"
    assert _opt(cmd, "--alignIntronMax") == "20000"
    assert _opt(cmd, "--alignMatesGapMax") == "20000"

    # unset: rustar's own window (alignIntronMax 0), as before
    align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=bdir)
    assert "--alignIntronMax" not in cmds[1] and "--alignMatesGapMax" not in cmds[1]

    with pytest.raises(ValueError, match="greater than --min-intron-len 30"):
        align.align_batch_rustar(r1, r2, index_dir=idx, batch_dir=bdir,
                                 min_intron_len=30, max_intron_len=30)
    assert len(cmds) == 2                                  # refused before rustar ran


def test_minimap2_gets_max_intron_len(tmp_path: Path, monkeypatch):
    captured = _capture_popen(monkeypatch)
    kw = dict(reads=tmp_path / "r.fa", index=tmp_path / "g.mmi", batch_dir=tmp_path / "b")
    align.align_batch_minimap2(preset="ont", **kw)
    assert "-G" not in captured[0]                         # -x splice: 200,000
    align.align_batch_minimap2(preset="ont", max_intron_len=20_000, **kw)
    mm2 = captured[2]
    # after the preset, which sets its own -G
    assert mm2.index("-G") > mm2.index("splice") and _opt(mm2, "-G") == "20000"
    with pytest.raises(ValueError, match="at least 20"):
        align.align_batch_minimap2(max_intron_len=10, **kw)


# ---------------------------------------------------------------------------
# Hints: the intron length window
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("cigar,min_intron,max_intron,expect", [
    ("20M100N20M", None, None, [(121, 220)]),
    ("20M100N20M", None, 100, [(121, 220)]),
    ("20M100N20M", None, 99, []),                   # longer than the maximum: dropped
    ("20M100N20M50N20M", None, 99, []),             # the whole alignment, as bam2hints
    ("20M50N20M100N20M", None, 100, [(121, 170), (191, 290)]),
    ("20M15N20M", 15, 20, [(121, 135)]),
    ("20M21N20M", 15, 20, []),
    ("20M350001N20M", None, None, []),              # bam2hints' 350,000
    ("20M350001N20M", None, 400_000, [(121, 350121)]),
])
def test_alignment_introns_max_intron_len(cigar, min_intron, max_intron, expect):
    max_gap, mi = hint_gap_limits(min_intron)
    if max_intron is None:
        assert _alignment_introns(100, _c(cigar), mi, max_gap) == expect
    else:
        assert _alignment_introns(100, _c(cigar), mi, max_gap, max_intron) == expect


@requires_pysam
def test_bam2hints_introns_max_intron_len(tmp_path: Path):
    bam = _bam(tmp_path / "x.bam", [("chr1", 100_000)], [
        (0, 100, "20M15N20M", 0),
        (0, 400, "20M100N20M", 0),
        (0, 700, "20M30000N20M", 0),
    ])
    assert bam2hints_introns(bam) == {"chr1": {(421, 520): 1, (721, 30720): 1}}
    assert bam2hints_introns(bam, max_intron_len=20_000) == {"chr1": {(421, 520): 1}}
    assert bam2hints_introns(bam, min_intron_len=15, max_intron_len=100) == {
        "chr1": {(121, 135): 1, (421, 520): 1}}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def test_cli_max_intron_len(tmp_path, capsys):
    a = _run_args(tmp_path)
    assert a.max_intron_len is None
    a = _run_args(tmp_path, "--aligner", "rustar", "--min-intron-len", "15",
                  "--max-intron-len", "20000")
    assert a.min_intron_len == 15 and a.max_intron_len == 20_000
    assert _run_args(tmp_path, "--max-intron-len", "20").max_intron_len == 20
    for bad in (["--max-intron-len", "19"], ["--max-intron-len", "x"],
                ["--max-intron-len", "2e4"]):
        with pytest.raises(SystemExit):
            _run_args(tmp_path, *bad)
    err = capsys.readouterr().err
    assert "--max-intron-len: must be at least 20" in err
    assert "--max-intron-len: not an integer: 'x'" in err
    a = cli.build_parser().parse_args(["assemble", "g.fa", "--short", "x.bam",
                                       "--max-intron-len", "5000"])
    assert a.max_intron_len == 5000
    assert cli.build_parser().parse_args(
        ["assemble", "g.fa", "--short", "x.bam"]).max_intron_len is None
    # an everyday option of `varus run`
    with pytest.raises(SystemExit):
        cli.build_parser().parse_args(["run", "--help"])
    assert "--max-intron-len N" in capsys.readouterr().out


def test_cli_checks_max_intron_len():
    cli.check_aligner_args("hisat2", False, None, 20_000)
    cli.check_aligner_args("rustar", False, 15, 20_000)
    cli.check_aligner_args("hisat2", True, None, 20_000)    # minimap2 -G
    with pytest.raises(SystemExit, match="must be greater than --min-intron-len 30"):
        cli.check_aligner_args("hisat2", False, 30, 25)
    with pytest.raises(SystemExit, match="must be greater than --min-intron-len 30"):
        cli.check_aligner_args("hisat2", True, 30, 30)      # long reads: hints
    # the --min-intron-len check still comes first
    with pytest.raises(SystemExit, match="HISAT2 cannot align introns shorter than 20"):
        cli.check_aligner_args("hisat2", False, 15, 20_000)


def test_cli_run_refuses_max_not_above_min(tmp_path):
    genome = tmp_path / "g.fa"
    genome.write_text(">chr1\nACGT\n")
    argv = ["run", "Stentor coeruleus", str(genome), "--runlist", str(tmp_path / "R.tsv"),
            "--index", str(tmp_path / "hisatidx"), "--outdir", str(tmp_path / "o")]
    with pytest.raises(SystemExit, match="--max-intron-len 40 must be greater than "
                                         "--min-intron-len 40"):
        cli.main(argv + ["--min-intron-len", "40", "--max-intron-len", "40"])
    assert not (tmp_path / "o").exists()


@pytest.mark.parametrize("max_intron_len,want", [(None, 20_000), (5_000, 5_000),
                                                 (100_000, 100_000)])
def test_logan_prescreen_follows_max_intron_len(tmp_path, monkeypatch, max_intron_len, want):
    """minimap2 -G of the Logan pre-screen: the run's --max-intron-len, else 20,000."""
    import varus.logan as logan_mod
    from tests.test_cli import _prescreen_args
    args, cfg = _prescreen_args(tmp_path, max_intron_len=max_intron_len)
    monkeypatch.setattr(cli.shutil, "which", lambda name: "/usr/bin/minimap2")
    seen = {}

    def fake_run_logan(lcfg):
        seen["cfg"] = lcfg
        return 0

    monkeypatch.setattr(logan_mod, "run_logan", fake_run_logan)
    cli.logan_prescreen(args, cfg)
    assert seen["cfg"].max_intron == want


# ---------------------------------------------------------------------------
# Controller, manifest and replay
# ---------------------------------------------------------------------------

def _recording_rustar(store: list):
    def fake_rustar(r1, r2, *, index_dir, batch_dir, threads, sjdb=None, sjdb_index=None,
                    min_intron_len=None, max_intron_len=None, **kw):
        store.append({"min_intron_len": min_intron_len, "max_intron_len": max_intron_len})
        if sjdb_index is not None:
            _fake_index(sjdb_index)
        bam = batch_dir / "Aligned.out.bam"
        bam.write_bytes(b"BAM")
        logp = batch_dir / "Log.final.out"
        logp.write_text(STAR_LOG)
        return align.AlignmentResult(bam=bam, log=logp)
    return fake_rustar


def _fake_download(accession, n, x, paired, outdir, **kw):
    from varus import download
    from varus.download import BatchPaths
    bdir = download.batch_dir_for(outdir, accession, n, x)
    bdir.mkdir(parents=True, exist_ok=True)
    r1 = bdir / f"{accession}.fasta"
    r1.write_text(">r\nACGT\n")
    return BatchPaths(r1=r1, r2=None, batch_dir=bdir)


def _fake_merge(bams, out, threads=4, compression=None, **kw):
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(b"MERGED")
    return out


@requires_pysam
@pytest.mark.parametrize("max_intron_len", [None, 20_000])
def test_rustar_run_and_replay_max_intron_len(tmp_path: Path, monkeypatch, max_intron_len):
    """The run passes --max-intron-len to every batch and to the hints, the
    manifest records it, and replay reads it back for the batches and hints."""
    from varus.controller import Controller, RunState
    from varus.provenance import MANIFEST_NAME, read_manifest
    from varus.replay import ReplayConfig, replay
    from tests.test_speedups import _cfg, _rec

    ridx = _fake_index(tmp_path / "rustaridx")
    cfg = _cfg(tmp_path / "orig", max_batches=6, aligner="rustar", min_intron_len=15,
               max_intron_len=max_intron_len, index_prefix=ridx)
    cfg.outdir.parent.mkdir(parents=True)
    _genome_with_introns(cfg.genome)
    runs = [RunState.from_record(_rec("R0", spots=5_000_000), cfg.batch_size, random.Random(0))]
    _mock_rustar_run(monkeypatch)
    orig: list = []
    monkeypatch.setattr("varus.controller.align_batch_rustar", _recording_rustar(orig))
    assembled = []

    def fake_assemble(bam, genome, outdir, *, longreads, threads=1, **kw):
        assembled.append(kw)
        return {"stringtie_version": "fake", "assembly": "stringtie.gtf",
                "assembly_md5": "0", "hints": "hints.gff", "hints_md5": "0"}

    monkeypatch.setattr("varus.controller.assemble_bam", fake_assemble)
    assert Controller(cfg, runs).run() == 0
    assert len(orig) == 6
    assert all(c == {"min_intron_len": 15, "max_intron_len": max_intron_len} for c in orig)
    assert assembled == [{"min_intron_len": 15, "max_intron_len": max_intron_len}]
    manifest = cfg.outdir / MANIFEST_NAME
    header, _ = read_manifest(manifest)
    assert header["max_intron_len"] == ("" if max_intron_len is None else str(max_intron_len))
    assert header["min_intron_len"] == "15"

    got: list = []
    monkeypatch.setattr("varus.replay.download_batch", _fake_download)
    monkeypatch.setattr("varus.replay.align_batch_rustar", _recording_rustar(got))
    monkeypatch.setattr("varus.replay.merge_bams", _fake_merge)
    monkeypatch.setattr("varus.replay.assemble_bam", fake_assemble)
    rc = replay(ReplayConfig(manifest=manifest, genome=cfg.genome, index=ridx,
                             outdir=tmp_path / "replayed"))
    assert rc == 0
    assert got == orig
    assert assembled[-1] == {"min_intron_len": 15, "max_intron_len": max_intron_len}


@requires_pysam
def test_hisat2_run_and_replay_max_intron_len(tmp_path: Path, monkeypatch):
    from varus.controller import Controller, RunState
    from varus.provenance import MANIFEST_NAME, read_manifest
    from varus.replay import ReplayConfig, replay
    from tests.test_speedups import _cfg, _mock_stack, _rec, _write_genome

    cfg = _cfg(tmp_path / "orig", max_batches=4, max_intron_len=5_000)
    cfg.outdir.parent.mkdir(parents=True)
    _write_genome(cfg.genome)
    runs = [RunState.from_record(_rec("R0", spots=5_000_000), cfg.batch_size, random.Random(0))]
    calls = _mock_stack(monkeypatch, {"R0": {("chr1", 0): 100}})
    assert Controller(cfg, runs).run() == 0
    assert [kw["max_intron_len"] for _, _, kw in calls["align"]] == [5_000] * 4
    assert all(kw["min_intron_len"] is None for _, _, kw in calls["align"])
    manifest = cfg.outdir / MANIFEST_NAME
    header, _ = read_manifest(manifest)
    assert header["aligner"] == "hisat2" and header["max_intron_len"] == "5000"
    assert header["min_intron_len"] == ""

    got = []

    def fake_hisat2(r1, r2, *, index_prefix, batch_dir, threads, intron_db=None, **kw):
        got.append((kw["min_intron_len"], kw["max_intron_len"]))
        bam = batch_dir / "Aligned.out.bam"
        bam.write_bytes(b"BAM")
        logp = batch_dir / "Log.final.out"
        logp.write_text("x")
        return align.AlignmentResult(bam=bam, log=logp)

    monkeypatch.setattr("varus.replay.download_batch", _fake_download)
    monkeypatch.setattr("varus.replay.align_batch_hisat2", fake_hisat2)
    monkeypatch.setattr("varus.replay.parse_hisat2_log",
                        lambda log_path, batch_size: {"uniq_pct": 50.0})
    monkeypatch.setattr("varus.replay.merge_bams", _fake_merge)
    assert replay(ReplayConfig(manifest=manifest, genome=cfg.genome, index=cfg.index_prefix,
                               outdir=tmp_path / "replayed")) == 0
    assert got == [(None, 5_000)] * 4


def test_controller_longreads_passes_max_intron_len(tmp_path: Path):
    from varus.controller import BatchTask, Controller, RunState
    from varus.download import BatchPaths
    from tests.test_controller import _make_config, _make_record

    cfg = _make_config(tmp_path, longreads=True, max_intron_len=20_000)
    rs = RunState.from_record(_make_record(platform="PACBIO_SMRT"), cfg.batch_size,
                              random.Random(0))
    ctrl = Controller(cfg, [rs])
    paths = BatchPaths(batch_dir=tmp_path / "b", r1=tmp_path / "r.fa", r2=None)
    paths.batch_dir.mkdir(parents=True, exist_ok=True)
    paths.r1.write_text(">r\nACGT\n")
    task = BatchTask(run=rs, n=0, x=49_999, paths=paths, failed=False)
    res = MagicMock()
    res.bam = paths.batch_dir / "Aligned.out.bam"
    res.bam.touch()
    with patch("varus.controller.align_batch_minimap2", return_value=res) as m_mm2, \
         patch("varus.controller.count_minimap2_quality",
               return_value={"num_uniq": 100.0, "uniq_pct": 80.0}), \
         patch("varus.controller.scan_batch_bam") as m_scan:
        m_scan.return_value = (
            MagicMock(n_reads=100, n_spliced=50, umr_counts={("chr1", 0): 80}), MagicMock())
        ctrl._align_and_count(task)
    assert m_mm2.call_args.kwargs["max_intron_len"] == 20_000


def test_replay_longreads_max_intron_len(tmp_path: Path, monkeypatch):
    from varus.provenance import MANIFEST_NAME, write_manifest
    from varus.replay import ReplayConfig, replay

    row = {"batch": 1, "accession": "SRR9", "n": 0, "x": 1999, "paired": 0,
           "platform": "PACBIO_SMRT", "preset": "pacbio", "n_batches": 1,
           "db_version": 0, "align_threads": 4, "uniq_pct": "70.0000"}
    seen = []

    def fake_mm2(reads, *, index, batch_dir, threads, preset, junc_bed=None, **kw):
        seen.append(kw.get("max_intron_len"))
        bam = batch_dir / "Aligned.out.bam"
        bam.write_bytes(b"BAM")
        return align.AlignmentResult(bam=bam, log=batch_dir / "Log.minimap2.err")

    monkeypatch.setattr("varus.replay.download_batch", _fake_download)
    monkeypatch.setattr("varus.replay.align_batch_minimap2", fake_mm2)
    monkeypatch.setattr("varus.replay.count_minimap2_quality",
                        lambda bam, min_mapq: {"uniq_pct": 70.0})
    monkeypatch.setattr("varus.replay.merge_bams", _fake_merge)
    # a manifest with the key, one with it empty and one without it (older runs)
    for i, extra in enumerate(({"max_intron_len": "20000"}, {"max_intron_len": ""}, {})):
        d = tmp_path / f"m{i}"
        d.mkdir()
        manifest = write_manifest(d / MANIFEST_NAME, {"mode": "longreads", **extra}, [row])
        assert replay(ReplayConfig(manifest=manifest, genome=tmp_path / "g.fa",
                                   index=tmp_path / "mm2idx.mmi", outdir=d / "o")) == 0
    assert seen == [20_000, None, None]


def test_assemble_cli_reads_max_intron_len(tmp_path: Path, monkeypatch):
    from varus import assemble
    from varus.assemble import ASSEMBLY_MANIFEST, assemble_cli
    from varus.provenance import MANIFEST_NAME, file_md5, write_manifest
    from tests.test_assemble import _genome

    genome = _genome(tmp_path / "g.fa", {"c1": "acgt" * 10})
    d = tmp_path / "run"
    d.mkdir()
    bam = d / "VARUS.bam"
    bam.write_bytes(b"BAM")
    write_manifest(d / MANIFEST_NAME, {"genome_md5": file_md5(genome), "mode": "shortreads",
                                       "min_intron_len": "15", "max_intron_len": "20000"}, [])
    seen = []

    def fake_assemble(bam, genome, outdir, *, longreads, threads=1, min_intron_len=None,
                      max_intron_len=None, **kw):
        seen.append((min_intron_len, max_intron_len))
        return {"stringtie_version": "fake", "assembly": "stringtie.gtf", "assembly_md5": "0",
                "hints": "hints.gff", "hints_md5": "0",
                "hints_max_intron_len": str(max_intron_len)}

    monkeypatch.setattr(assemble, "assemble_bam", fake_assemble)
    assert assemble_cli(genome, tmp_path / "o1", short_bam=bam) == 0
    assert seen[-1] == (15, 20_000)                            # from the manifest
    assert "#hints_max_intron_len=20000" in (tmp_path / "o1" / ASSEMBLY_MANIFEST).read_text()
    assert assemble_cli(genome, tmp_path / "o2", short_bam=bam, max_intron_len=500) == 0
    assert seen[-1] == (15, 500)                               # the option overrides it
    with pytest.raises(SystemExit, match="--max-intron-len 30 must be greater than "
                                         "--min-intron-len 40"):
        assemble_cli(genome, tmp_path / "o3", short_bam=bam, min_intron_len=40,
                     max_intron_len=30)
    # the manifest's --max-intron-len is checked against the option's minimum
    with pytest.raises(SystemExit, match="--max-intron-len 20000 must be greater than "
                                         "--min-intron-len 25000"):
        assemble_cli(genome, tmp_path / "o4", short_bam=bam, min_intron_len=25_000)
    assert not (tmp_path / "o3").exists() and not (tmp_path / "o4").exists()


@requires_pysam
def test_assembly_header_records_hints_max_intron_len(tmp_path: Path):
    from varus.assemble import assembly_header
    gtf = tmp_path / "stringtie.gtf"
    gtf.write_text("# h\n")
    hints = tmp_path / "hints.gff"
    hints.write_text("")
    kw = dict(longreads=False, threads=1, stringtie="/nonexistent/stringtie")
    assert "hints_max_intron_len" not in assembly_header(gtf, hints, **kw)
    out = assembly_header(gtf, hints, max_intron_len=20_000, **kw)
    assert out["hints_max_intron_len"] == "20000"


# ---------------------------------------------------------------------------
# The real aligners: introns of 100 bp and of 3,000 bp
# ---------------------------------------------------------------------------

SHORT_INTRON, LONG_INTRON, MAX_INTRON = 100, 3_000, 1_000


def _two_intron_lengths(tmp_path: Path):
    """Genome with introns of 100 and 3,000 bp; paired reads from its mRNAs."""
    rng = random.Random(5)
    seq, introns, mrnas = _short_intron_genome(rng, n_genes=24,
                                               intron_lens=(SHORT_INTRON, LONG_INTRON))
    genome = tmp_path / "genome.fa"
    genome.write_text(">contig1\n" + "\n".join(
        seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
    comp = str.maketrans("ACGT", "TGCA")
    r1, r2 = tmp_path / "S_1.fasta", tmp_path / "S_2.fasta"
    with open(r1, "w") as f1, open(r2, "w") as f2:
        for i in range(1, 4001):
            m = rng.choice(mrnas)
            frag = min(len(m), rng.randint(180, 300))
            st = rng.randint(0, len(m) - frag)
            fr = m[st:st + frag]
            f1.write(f">S.{i} {i} length=100\n{fr[:100]}\n")
            f2.write(f">S.{i} {i} length=100\n{fr.translate(comp)[::-1][:100]}\n")
    longreads = tmp_path / "L.fasta"
    longreads.write_text("".join(f">L.{i} {i}\n{m}\n" for i, m in enumerate(mrnas, 1)))
    short = {iv for iv in introns if iv[1] - iv[0] + 1 == SHORT_INTRON}
    long = {iv for iv in introns if iv[1] - iv[0] + 1 == LONG_INTRON}
    assert short and long
    return genome, r1, r2, longreads, short, long


def _bam_introns(bam):
    import pysam
    got = set()
    with pysam.AlignmentFile(str(bam)) as f:
        for read in f:
            pos = read.reference_start
            for op, ln in read.cigartuples or []:
                if op == 3:
                    got.add((pos + 1, pos + ln))
                if op in (0, 2, 3, 7, 8):
                    pos += ln
    return got


def _check_limit(default_bam, capped_bam, short, long):
    default, capped = _bam_introns(default_bam), _bam_introns(capped_bam)
    assert len(default & long) >= 0.8 * len(long)          # found without the limit
    assert len(default & short) >= 0.8 * len(short)
    assert all(e - s + 1 <= MAX_INTRON for s, e in capped)  # none longer with it
    assert len(capped & short) >= 0.8 * len(short)


@requires_pysam
@pytest.mark.skipif(RUSTAR is None, reason="rustar-aligner not on PATH")
def test_real_rustar_max_intron_len(tmp_path: Path):
    genome, r1, r2, _, short, long = _two_intron_lengths(tmp_path)
    idx = index.build_rustar_index(genome, tmp_path / "idx", threads=2)
    kw = dict(index_dir=idx, threads=2)
    default = align.align_batch_rustar(r1, r2, batch_dir=tmp_path / "default", **kw)
    capped = align.align_batch_rustar(r1, r2, batch_dir=tmp_path / "capped",
                                      max_intron_len=MAX_INTRON, **kw)
    _check_limit(default.bam, capped.bam, short, long)


@requires_pysam
@pytest.mark.skipif(None in (HISAT2, HISAT2_BUILD, SAMTOOLS),
                    reason="hisat2, hisat2-build and samtools needed")
def test_real_hisat2_max_intron_len(tmp_path: Path):
    genome, r1, r2, _, short, long = _two_intron_lengths(tmp_path)
    idx = index.build_hisat2_index(genome, tmp_path / "idx", threads=2)
    kw = dict(index_prefix=idx, threads=2)
    default = align.align_batch_hisat2(r1, r2, batch_dir=tmp_path / "default", **kw)
    capped = align.align_batch_hisat2(r1, r2, batch_dir=tmp_path / "capped",
                                      max_intron_len=MAX_INTRON, **kw)
    _check_limit(default.bam, capped.bam, short, long)


@requires_pysam
@pytest.mark.skipif(None in (MINIMAP2, SAMTOOLS), reason="minimap2 and samtools needed")
def test_real_minimap2_max_intron_len(tmp_path: Path):
    genome, _, _, longreads, short, long = _two_intron_lengths(tmp_path)
    kw = dict(index=genome, threads=2, preset="pacbio")
    default = align.align_batch_minimap2(longreads, batch_dir=tmp_path / "default", **kw)
    capped = align.align_batch_minimap2(longreads, batch_dir=tmp_path / "capped",
                                        max_intron_len=MAX_INTRON, **kw)
    _check_limit(default.bam, capped.bam, short, long)
