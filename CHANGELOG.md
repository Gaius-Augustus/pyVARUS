# Changelog

All notable changes to VARUS are documented in this file.

## [Unreleased]

## [2.3.0] -- 2026-12-07

### Added (`--max-intron-len`)

- `varus run --max-intron-len N` sets the longest intron for the aligner
  (HISAT2 `--max-intronlen`; rustar `--alignIntronMax` and
  `--alignMatesGapMax`; minimap2 `-G` with `--longreads` and in the Logan
  pre-screen of `varus run --logan`) and for `hints.gff` (introns up to `N`
  bp, bam2hints `--maxintronlen`). `N` must be at least 20 and greater than
  `--min-intron-len`. Without the option nothing changes: HISAT2 500,000,
  rustar 589,824, minimap2 200,000 (Logan pre-screen 20,000), `hints.gff`
  350,000.
- rustar-aligner 0.2.0 searches its whole window (589,824 bp) for every
  read unless `--alignIntronMax` is set. On 200,000 read pairs (2026-12-07, 16
  threads) it took 242 s with its default and 10 to 11 s with 20,000 on
  the *Stentor coeruleus* genome, 290 s and 28 s on *Paramecium bursaria*;
  the junctions up to 100 bp (all introns of these species) were the same,
  the default only added junctions longer than 20 kb. HISAT2 was hardly
  slower without a limit (8 s against 6 s) but aligned more than 1,100
  junctions longer than 20 kb in the *S. coeruleus* pairs.
- `VARUS.manifest.tsv` records `#max_intron_len=`; `varus replay` aligns and
  writes `hints.gff` with it. `varus assemble` reads it from the manifest
  and has its own `--max-intron-len`; `VARUS.assembly.tsv` records
  `#hints_max_intron_len=`. Manifests of older runs replay as before.
- Nextflow: `--varus_max_intron_len`, passed to `varus run --max-intron-len`
  and to `varus logan --max-intron`; a wrong value is reported before the
  first task starts.

## [2.2.1] -- 2026-12-02

### Fixed (Nextflow pipeline)

- `nextflow run nextflow/main.nf` without `--varus_logan true` stopped
  with `Process VARUS_RUN input file name collision` (`Runlist.tsv`). Since
  the Logan pre-screen is off by default, `VARUS_RUN` received the runlist
  twice under one name. The second copy is now staged in its own directory.
- Nextflow 25.10 stopped after the first task with `No such property:
  species`. The `publishDir` directives now give their closure as `path:`.
- Nextflow 26.04 did not compile the scripts (`Statements cannot be mixed
  with script declarations`, and a cast written as `(long) x`). The check
  for `--species_csv` is now inside the workflow, and the cast is written
  `x as long`.
- A wrong `--varus_aligner` or `--varus_min_intron_len` is reported before
  the first task starts; so far the error came from `VARUS_INDEX`, after
  the runlist had been fetched.
- `main.nf` no longer warns about undefined parameters (`ncbi_email`,
  `ncbi_api_key`).

Checked with Nextflow 25.04.6, 25.10.0 and 26.04.6: stub runs for HISAT2,
rustar, `--longreads` and `--varus_logan true`, and runs of the real
processes on simulated reads for HISAT2 and rustar.

## [2.2.0] -- 2026-12-02

### Added (introns shorter than 20 bp: `--aligner rustar`, `--min-intron-len`)

- Species such as *Stentor coeruleus* have introns of 15 and 16 bp. A run
  found none of them: HISAT2 does not align introns below 20 bp (and
  refuses a lower `--min-intronlen`), and `hints.gff` followed bam2hints'
  rule that an intron is at least 32 bp long and that a read with a gap of
  15 to 31 bp is left out.
- `varus index --aligner rustar` and `varus run --aligner rustar` use
  [rustar-aligner](https://github.com/scverse/rustar-aligner) 0.2.0, a Rust
  reimplementation of STAR, for the short reads instead of HISAT2 (the
  default).
  The index is a directory (`rustaridx`); `--genomeSAindexNbases` and
  `--genomeChrBinNbits` are set from the genome length and the number of
  sequences. `--aligner rustar` cannot be combined with `--longreads`, and
  an index of the other aligner is refused at start.
- `varus run --min-intron-len N` sets the shortest intron for the aligner
  (HISAT2 `--min-intronlen`, rustar `--alignIntronMin`) and for `hints.gff`
  (introns from `N` bp on; gaps below `N`, at most 14 bp, are closed as
  deletions). Below 20 it needs `--aligner rustar`. Without the option
  nothing changes: HISAT2 20, rustar 21, `hints.gff` 32. `varus assemble`
  has the same option and otherwise reads the value from the run's
  manifest.
- On simulated reads from a genome with 1,195 introns of 15 and 16 bp,
  `--aligner rustar --min-intron-len 15` put 1,193 of them into `hints.gff`
  and into `stringtie.gtf`; the default run put in none (2026-12-02; see
  README). No gene prediction benchmark on a real genome has been done.
- Splice-site feedback with rustar: known junctions have to be inserted
  into the index (about 1 ms per junction). The index with the junctions
  inserted is saved in `<outdir>/rustar_sjdb/` and reused, and a new DB
  version (`intronDB.sjdb.tsv`) is written only when the DB has grown by
  20 %. Each batch is still aligned with a DB version that the manifest and
  `VARUS.splicedb.log.gz` record.
- `VARUS.manifest.tsv` records `#aligner=rustar`, the rustar version with
  its commit and `#min_intron_len=`; `varus replay` uses the same aligner
  and intron length. Manifests of older runs replay as before.
- `CITATIONS.md` lists rustar-aligner and STAR instead of HISAT2 for a
  rustar run.
- The container includes `rustar-aligner` (copied from
  `gaiusaugustus/rustar:0.2.0-32fbbc1`, the image BRAKER4 builds).
- Nextflow: `--varus_aligner` (`hisat2` or `rustar`) and
  `--varus_min_intron_len`; the memory of `VARUS_INDEX` and `VARUS_RUN`
  follows the aligner.

## [2.1.3] -- 2026-11-13

### Fixed (version string)

- `varus --version` and the `varus_version` field in run outputs reported
  2.1.1 in release 2.1.2, because `varus/__init__.py` had not been bumped.
  The package version, `__version__` and `CITATION.cff` now all read 2.1.3.

### Fixed (container image usable as a Nextflow process container)

- The image had no `ps`. Nextflow runs `ps` inside the container of a task
  whenever its trace, report or timeline is on, and fails the task without
  it (`Command 'ps' required by nextflow to collect task metrics cannot be
  found`). A pipeline that runs `varus` in this image as a process, such as
  Paludamentum with `varus.run`, therefore failed at once. The image now
  includes `procps-ng`. Runs of `varus` itself, with `singularity exec` or
  `docker run`, were not affected.

## [2.1.2] -- 2026-11-03

### Fixed (short-read runs no longer use PacBio or ONT libraries)

- A short-read run could sample PacBio or Oxford Nanopore libraries and
  align them with HISAT2. In an audit of 103 short-read BAMs from 2026-10,
  15 contained such reads, for example 74.6 % of the bases in Eschscholzia
  californica (14 PacBio runs). The Logan ranking favoured them where it
  was on: in Zootoca vivipara the top three ranked runs were long-read
  libraries. Now:
  - `varus runlist` without `--longreads` excludes PacBio and ONT from the
    SRA query (with `--longreads` it returns only those, as before).
  - `varus run` screens the run list it gets: `load_runs` leaves out runs
    of the other read type with a warning, so an older mixed `Runlist.tsv`
    is safe. A row without a platform column is kept, since it cannot be
    screened.
  - The Logan pre-screen inside `varus run --logan` screens only runs of the
    same read type, so long-read contigs no longer enter a short-read run's
    ranking or intron seed.
  - Not covered: standalone `varus logan` has no read-type setting and
    screens every run in its list; a `logan/` directory written earlier and
    reused by `varus run` keeps what it screened.

## [2.1.1] -- 2026-10-27

### Fixed (paired runs with one read per spot, 2026-10-27)

- A run that SRA lists as paired but whose spots hold one read (the other
  mate has length 0; e.g. the BGISEQ runs SRR15688932-43 of PRJNA740345,
  avg_len 100) made `fastq-dump --split-files` write only `_1.fasta`
  ("Rejected ... READS because READLEN < 1"). Every batch failed with
  "paired FASTA files missing" and the run was dropped as bad quality.
  `download_batch` now aligns such a batch as single-end and logs a
  warning once per run. On Nicrophorus pustulatus this dropped 12 of 14
  runs; a batch of SRR15688943 now maps 77.9 % uniquely.

## [2.1.0] -- 2026-10-06

### Added (local FASTQ sampling, 2026-10-06)

- `varus run --fastq R1.fq.gz[,R2.fq.gz]` samples from local gzipped FASTQ
  libraries (`.fastq.gz` / `.fq.gz`; paired-end as two files), alone or
  together with `--runlist`. A library is a run of the online algorithm
  like an SRA run: batches of `--batch-size` spots in shuffled order, the
  greedy loop decides how many. Each file is read once at start
  (`varus.localreads.GzipFastqIndex`: read count, bases, and zlib
  decompressor snapshots every 32 MB of uncompressed data for random access
  into the gzip stream; ~250 MB/s, nothing written to disk); a batch is
  extracted as FASTA into the usual `batches/<name>/N<n>X<x>/` directory.
  Local libraries are not screened by Logan; the pre-screen (`--logan`) is
  skipped when no `--runlist` is given. `--fastq-platform` sets the minimap2
  preset for `--longreads`. `--runlist` is no longer required on its own.
- The manifest records the files of each local run
  (`#local_fastq.<name>=<path>[,<path>]`); `varus replay` extracts the
  same spot ranges from them again (`--fastq-dir DIR` if they moved).
- Tests: `tests/test_localreads.py` (index, extraction, naming, controller,
  CLI, replay, and one small HISAT2 end-to-end run when the tools are on
  PATH).

## [2.0.0] -- 2026-10-04

Full Python rewrite of the C++/Perl implementation. The online sampling
algorithm (Stanke et al., 2019,
[DOI:10.1186/s12859-019-3182-x](https://doi.org/10.1186/s12859-019-3182-x))
is unchanged.

### Changed vs. v1 (upstream [Gaius-Augustus/VARUS](https://github.com/Gaius-Augustus/VARUS))

| | v1 | v2 |
|---|---|---|
| Language | C++ + Perl + Bash | Python 3.9+ |
| Aligner | STAR or HISAT2 | HISAT2 (short reads), minimap2 (long reads, `--longreads`) |
| Read download | `fastq-dump --fasta` | `fastq-dump` (per-batch spot ranges), or local gzipped FASTQ (`--fastq`) |
| Alignment intermediate | SAM -> samtools sort -> BAM | piped -> coordinate-sorted BAM directly |
| Intron extraction | `bam2hints` (AUGUSTUS) | `pysam` reimplementation |
| Strand assignment | `filterIntronsFindStrand.pl` | `pyfaidx` reimplementation |
| Final merge | hierarchical bash scripts | `samtools merge` |
| Pipeline driver | `runVARUS.pl` + `VARUSparameters.txt` | Nextflow + `varus` Python CLI |
| Per-iteration coverage dump | always (~8 GB for 1000 batches) | off by default, `--coverage-trace N` |
| Per-batch FASTA kept gzipped | yes | deleted by default, `--keep-batches` to retain |
| User-facing parameters | ~25 in a parameters file | ~10 CLI flags + `--advanced KEY=VALUE` |

### Added (citations, 2026-10-04)

- `varus run`, `varus replay` and `varus assemble` write `CITATIONS.md` to
  the output directory: the references of what that run used (VARUS, SRA,
  SAMtools, HISAT2 or minimap2, StringTie, Logan
  when the pre-screen was used, Nextflow when the pipeline started it), each
  with its DOI, and the same as BibTeX. All entries were checked against
  their Crossref records. The manifest header gains `logan` (0/1). Nextflow
  `VARUS_RUN` publishes the file. README "Citation" now lists StringTie.

### Changed (defaults, 2026-10-04)

- The Logan pre-screen is off by default; `varus run --logan` turns it on
  (`--no-logan` is still accepted), `--logan-dir` uses an existing one.
  Nextflow: `--varus_logan` defaults to false.
- `varus run` deletes `VARUS.bam` once `stringtie.gtf` and `hints.gff` are
  written; `--keep-bam` keeps it. The `--drop-bam` of 2026-10-03 is gone.

### Added (assembly, 2026-10-03)

- `varus run` writes `stringtie.gtf` (StringTie 3.0.3 assembly of
  `VARUS.bam`; `-L` for `--longreads`) and `hints.gff` (stranded intron
  hints, a port of `bam2hints --intronsonly` + `filterIntronsFindStrand.pl
  --score`, except that multiplicities above 65535 are not wrapped). These
  are what Paludamentum reads from a VARUS BAM.
- `VARUS.bam` is deleted afterwards unless `--keep-bam` is given (until
  2026-10-04 this was the opt-in `--drop-bam`). Exit status 4 when the
  assembly fails; the BAM is then kept. Nextflow: `VARUS_RUN` drops the BAM
  unless `--varus_keep_bam`.
- `varus assemble GENOME --short BAM [--long BAM]`: the same for an existing
  BAM, or one `stringtie --mix` assembly of a short- and a long-read run
  (Paludamentum's mixed mode); checks the genome MD5 in the BAMs' manifests.
- The manifest records StringTie version, arguments and threads, a
  fingerprint of the assembly (transcripts and coverage values; StringTie's
  IDs and line order change from run to run with `-p` > 1) and the MD5 of the
  hints; `varus replay` re-assembles the rebuilt BAM and reports a difference.
- StringTie 3.0.3 (release binary, as in Paludamentum) in the container;
  `varus run` and `varus replay` stop at the start when it is missing.
- HISAT2 `--dta` was measured for this and not adopted: no gain in gene
  F1, 12–21 % fewer intron hints (`docs/benchmark_logan.md`, "HISAT2
  `--dta`").

### Added (provenance, 2026-09-26)

- `varus run` writes `VARUS.manifest.tsv` (every download in `VARUS.bam`:
  SRA run, spot range, paired flag, minimap2 preset, splice-DB version,
  aligner thread count (HISAT2 2.2.2 output depends on `-p`), unique-mapping %; header with varus/aligner/samtools/fastq-dump versions,
  genome MD5, command line) and `VARUS.splicedb.log.gz` (every version of
  the aligner's splice-site DB as added/removed lines). Archive both with
  the genome to rebuild the BAM; see README "Archiving and rebuilding the
  BAM". Nextflow `VARUS_RUN` publishes both.
- `varus replay MANIFEST GENOME --index ...` rebuilds `VARUS.bam` from them:
  same spot ranges, each aligned against its original splice-DB version.
  Checks the genome MD5 and each batch's unique-mapping %, warns on other
  tool versions, exits 2 with `VARUS.incomplete.bam` and
  `replay_missing.tsv` when SRA no longer serves a batch.
- Each batch is now aligned against a hard link of the splice DB made when
  its alignment starts, so the DB version in the manifest is exact even when
  the main thread rewrites the DB while the aligner starts (align-ahead).
  Before, the aligner read whatever DB file was current when it opened it.

### Removed (2026-09-26)

Options that were only ever used in experiments, or whose effect no user
should want, are gone from the CLI and the code; the behaviour that remains
is the default that the benchmarks settled on:

- `varus run --prefetch`, `--prefetch-after`, `--prefetch-max-gb`,
  `--prefetch-disk-gb` and the whole `prefetch` path (retired 2026-09-24:
  fills local disk, keeps downloading after the loop). `BatchTimings.tsv`
  loses its `local_sra` column; the `sra/` scratch directory is no longer
  created. Nextflow: `--varus_prefetch` is gone.
- `--no-hisat2-mm`, `--keep-unaligned`: HISAT2 always runs with `--mm
  --no-unal` (they only reproduced the pre-v2 baseline).
- `--no-align-ahead`: align-ahead is always on with pipelined downloads;
  `--parallel-downloads 1` is the serial path.
- `--splice-db-rewrite-every`: internal refresh interval of the long-read
  BED12 DB, fixed at 25 batches.
- `--logan-prior-first-only`, `--no-logan-seed-db`, `--no-logan-bootstrap`,
  `--logan-unprocessed-weight` (ablation switches of the Logan prior; the
  A12/A16 prior variant was not adopted).
- `varus logan --tile-weight`, `--tile-ka-cap`: contig tile weights are
  always `min(ka, --ka-cap) × max(1, aligned length / 150)`.
- `varus logan --longreads`: it was recorded in `logan_summary.json` and
  read by nothing; `--mmi` is what long-read runs need.

### Changed (2026-09-26)

- `varus run` samples only the runs the Logan pre-screen accepted. Runs
  Logan could not process (newer than the last Logan rebuild, or beyond
  `--max-candidates`) are dropped unless `--logan-keep-unprocessed` is
  given; this was `--logan-only`, the best Logan configuration in the
  benchmarks (*Drosophila* A11/A15: 2–6 rejected batches instead of 18–83).
  The unprocessed runs are kept automatically when the accepted runs cannot
  fill the run: when they hold fewer batches of `--batch-size` spots than
  `--max-batches`, or when no run was accepted at all. Species with many
  runs in Logan (*Drosophila*, mouse) thus sample accepted runs only; species
  with few runs (*C. sorokiniana*: 17 usable runs absent from Logan, *C. tenuitheca*
  with 9 runs) keep every run as before.
- `varus run --help` and `varus logan --help` show only the options every
  user may need (`--runlist`, `--index`, `--outdir`, `--threads`,
  `--max-batches`, `--seed`, `--longreads`, `--no-logan` (`--logan` since
  2026-10-04); for `varus
  logan`: `--max-candidates`, `--mmi`). The expert options (sampling
  parameters, speed knobs, Logan gates and prior) are unchanged and listed
  by `--help-all`. README: "Options" and "Expert options".
- Nextflow `VARUS_RUN` passes `--no-logan` unless `VARUS_LOGAN` hands over
  a ranking, so `--varus_logan false` (or a failed pre-screen) no longer
  makes `varus run` start a second pre-screen inside the process.

### Added (speed-ups, 2026-09)

- **The Logan pre-screen was on by default from 2026-09-25 to 2026-10-04**
  (now off, `--logan` turns it on; see "Changed (defaults, 2026-10-04)").
  With it, `varus run` runs
  it before the first download and writes `<outdir>/logan/` and
  `Runlist.logan.tsv`; if `varus logan` already wrote `<outdir>/logan/`
  it is reused. `--no-logan` skips it, `--logan-dir` points at another
  pre-screen. When the pre-screen accepts no run the loop keeps the run
  filter but no prior; when Logan's S3 bucket is unreachable it runs
  without the pre-screen. minimap2 is therefore required and `zstandard`
  is a core dependency (the `[logan]` extra is kept for old install
  commands). Nextflow: `--varus_logan` defaulted to true.
- `varus logan`: optional pre-screen that aligns each candidate run's Logan
  contigs (public S3) to the genome, rejects foreign/empty runs by tile
  breadth and other species by contig divergence (`--max-divergence`), ranks the rest by the VARUS score, writes `Runlist.logan.tsv`,
  `logan/LoganRanking.tsv`, `logan/logan_introns.gff` and a seed splice DB.
  `varus run --logan-dir` consumes it (run filter, estimator prior,
  splice-DB seed). Requires minimap2 and the `[logan]` extra (`zstandard`).
- `varus logan`: minimap2's SAM is piped straight into `--scan-workers`
  (default 2) scanner processes, so a chunk is scanned while it aligns and
  no chunk BAM is sorted or written unless `--logan-bam` is set. Before,
  the single-threaded scan of each chunk BAM ran after its alignment and
  was as slow as the alignment (*Drosophila*: 12 min of a 23 min stage);
  scanning from disk in worker processes brought the stage to 13 min; the
  streamed scan removes the sort and the disk round trip. `--chunk-runs`
  defaults to 25 (each minimap2 call reloads the index). 16 download
  connections and `-K 20M` were tried and dropped: the S3 rate stayed at
  ~8 MB/s in total and minimap2 got slower (see `docs/benchmark_logan.md`).
- `varus run --parallel-downloads K` (default 6): K concurrent batch
  downloads with lazy-greedy picks that account for in-flight batches'
  expected gains. `fastq-dump` on a remote spot range is latency-bound, so
  K=3 gave 2.7–3.5× and K=6 4.5–5× over serial downloads on the benchmark
  genomes (*Drosophila*: 4.33 h → 58 min). K=1 reproduces the v1 pick
  sequence exactly.
- `varus run` aligns the next downloaded batch in a background thread while
  the main thread scans and scores the current one (on whenever downloads
  are pipelined; the `--no-align-ahead` switch was removed on 2026-09-26).
  Picks are unchanged; the
  aligner may use a splice DB that lacks the current batch's junctions. The
  splice DB is now replaced atomically. `BatchTimings.tsv` gains `t_wait`
  (main thread blocked on download or alignment); `t_align` now overlaps
  other phases, so the phase columns no longer add up to `t_batch`.
- `varus run --merge-batches N` (default 10; 1 = off; not used with
  `--parallel-downloads 1`, which keeps reproducing the v1 pick sequence):
  repeated picks of a run come as one download of a contiguous spot range
  of up to N batches, aligned and scanned once. An extra batch is claimed
  only while greedy selection would pick the same run again with the
  claimed batches counted as observed, and only after the run's first
  batch passed the quality gate. `--max-batches` still counts 50 k-spot
  batches. Each `fastq-dump` call has a fixed cost of 5–27 s (500 k spots
  of SRR36274151: 34 s against 27 s for 50 k), which dominated Logan runs
  that exploit one such run. *Drosophila*, 1000 batches: loop −37 % without
  Logan (29 → 18 min, S unchanged on average), −63 % with Logan and
  λ = 3 (55 → 20 min; 34 min including the Logan stage, S 101 % of A0).
  `BatchTimings.tsv` gains `n_batches`.
- `varus run --scan-workers N` (default 4 at 48 threads, see below; 0/1 = off): merged batches are
  indexed and scanned by genome region in N processes; names split across
  regions or with more than one hit are resolved centrally, so the counts
  are identical to the one-pass scan (checked on three real *Drosophila*
  batches). Merged-batch scan 3.1–6.8 → 1.8–3.5 s; on brain the loop is
  then download bound, so its wall time did not change.
- `varus logan --align-groups N` (default 3 at 48 threads, see below): each chunk is aligned by N
  minimap2 processes (threads split evenly), each piped into its own
  scanner, because one scanner throttled minimap2. Rankings are
  byte-identical; the *Drosophila* Logan stage takes 11.5 instead of
  14.3 min. The group count is capped by memory (index size + 2 GiB per
  process, within 60 % of available memory incl. cgroup limits); mouse
  runs 3 groups, byte-identical ranking, Logan stage 75.4 → 66.8 min.
  Memory is re-checked before every chunk, so the count also drops mid-run
  when other jobs grow; under a cgroup (SLURM `--mem`) the headroom is the
  limit minus current usage, page cache counted as free. A warning is
  logged when not even one index copy fits.
- Estimator defaults `lambda=3 pseudo-count=0.1` (v1: 10 and 1). Same or
  higher score in every benchmark, 3 seeds each at 1000 batches: *C. tenuitheca*
  +0.3–0.6 %, *C. sorokiniana* without Logan +1 % (99.7 against 98.7 % of A0),
  with Logan equal (106.2 %); *Drosophila* 76.6 → 91.7 % without Logan and
  93.2 → 102 % with it, because the loop stays on good runs instead of
  returning to the pooled profile. `--advanced lambda=10 pseudo-count=1`
  restores v1.
- Large runlists (mouse: 2 M runs, 860 M batch indices): each run's
  shuffled batch order is built on its first pick instead of at load time
  (one seed per run is drawn at load), which avoids ~35 GB and minutes of
  shuffling. A given `--seed` therefore samples different spot ranges within
  a run than earlier 2.0 alphas (same distribution). From `fresh_pool_min` (1000) never-downloaded runs without a
  Logan prior on, these interchangeable runs are kept as one pool: one
  member stands in for all of them in the estimator, the profit and the
  lazy greedy, and the avg_len-weighted tie-break draws over all of them in
  runlist order exactly as before. Picks are identical with and without the
  pool (tests: serial loop, lazy greedy with in-flight extras, parallel
  refill). The periodic `RunStatistics.csv` omits pool members (all-zero
  rows); the final one lists every run.
- Thread budget: stages that run at the same time now share `--threads`
  instead of each taking all of it. In `varus run` the aligner gets
  `--threads` minus one core for the main thread (align-ahead), one for the
  `fastq-dump` processes and the rolling merge's `-@` (at most 4) while a
  merge runs; `samtools sort -@` per batch is at most 4 (was threads − 1).
  Before, a 48-thread run started HISAT2 `-p 48`, `samtools sort -@ 47` and
  a rolling merge `-@ 24` beside the scan and six downloads. In
  `varus logan` minimap2 gets `--threads` minus the scanner processes and
  one core for the main and download threads. Reservations are capped at a
  quarter of `--threads`. Index builds and final merges run alone and keep
  all threads.
- `--scan-workers` (`varus run`) and `--align-groups` (`varus logan`) default
  to values derived from `--threads`: `threads // 8` scan workers, at most
  4, none below 16 threads; one minimap2 group per ~15 minimap2 threads,
  1–4. 48 threads give the benchmarked 4 and 3. Before, 4 scanner processes
  and 3 minimap2 processes (three copies of the index) also started on a
  4-core machine. Explicit values still win. README: "Threads and machine
  size"; figure `docs/figures/speedups.svg`.
- `varus run --prefetch`: `prefetch` a run's `.sra` after its second pick
  and range-dump locally (per-run and total disk caps, LRU eviction).
  Experimental and off by default; not recommended (fills local disk,
  queued prefetches outlive the batch loop; see `docs/benchmark_logan.md`).
  Removed again on 2026-09-26 (see "Removed").
- Rolling background merge of batch BAMs (`--merge-every`, default 100);
  the final merge only joins the parts.
- `BatchTimings.tsv` with per-batch phase timings; `TIMING` log lines.
- Exit status 3 when no batch passed the quality gate (previously exit 0
  with no `VARUS.bam`, which crashed downstream wrappers).
- `Runlist.tsv` gains a `bioproject` column (optional when reading).

### Changed (speed-ups, 2026-09)

- Estimator and profit work on sparse per-run counts against a tile index
  that only grows. Before, every batch rebuilt a dense array per run with
  data from a Python dict over all tiles, plus a `run.p` dict nobody read:
  with Logan's 375 priors on *Drosophila* (29 k tiles) that was 5.2 s per
  batch, 1.4 h of a 2.1 h run; now 0.2 s. `run.p` is no longer filled.
- Each batch BAM is scanned once for UMRs, spliced reads and introns
  (`tiles.scan_batch_bam`); before, UMR counting and intron extraction each
  read the whole BAM (0.40 → 0.28 s per 100 k records, same counts).
- Splice-site DB is maintained incrementally: introns are stranded once
  (`StrandAssigner` cache) and the DB is rewritten only when new junctions
  appear. Previously every batch re-stranded all cumulative introns, which
  grew from 2 s to 10 s per batch over a 1000-batch run.
- HISAT2 runs with `--mm --no-unal` and per-batch BAMs use compression
  level 1 (the `--no-hisat2-mm`, `--keep-unaligned` switches that restored
  the old behaviour were removed on 2026-09-26).
  `VARUS.bam` therefore no longer contains unaligned reads.
- Rejected batches and failed downloads no longer leave BAM/log files or
  empty directories behind.
- Estimator accepts per-run pseudo-observations (Logan prior); with none
  given it is unchanged.

### Added

- Long-read RNA-seq support (`--longreads`): minimap2 alignment with per-run
  preset selection from SRA platform metadata; BED12 splice-DB feedback;
  uniqueness % from BAM scan instead of HISAT2 log parsing.
- Standalone Nextflow pipeline in [`nextflow/`](nextflow/).
- Entrez retry-with-backoff on HTTP 429 / 5xx in `varus runlist`.

### Fixed (2026-09-25)

- `varus --version` (documented in CONTRIBUTING, was missing).
- The `species` argument of `varus run` is logged at start (it was parsed
  and ignored); the per-batch `TIMING` log line reports the score S.
- Nextflow `VARUS_LOGAN`: `varus logan` exit 3/4 aborted the process under
  `set -e` although the comment promised a fallback. Exit 3 now keeps the
  runs Logan could not screen (without the prior), exit 4 the full runlist;
  `nextflow/NO_LOGAN/` exists so `main.nf` can stage it when Logan is off.
- Dead code removed: `RunState.p` and its fallback loops, `total_profit`,
  `_pick_and_download_single`, unused imports and constants.
- Genomes over ~8 Gbp: minimap2 splits its index into parts (`-I 8G`) and,
  without `--split-prefix`, writes each part's alignments separately: no
  `@SQ` header, every read once per part, a paralog spanning two parts
  twice as primary with MAPQ 60. `varus logan` and `varus run --longreads`
  now read the part layout of the `.mmi` and pass `--split-prefix` for split
  indexes (temp files next to the chunk/batch output), which merges the parts
  into one correct SAM; alignments match a single-part index except the
  choice among exactly tied loci (MAPQ 0). The Logan memory cap counts the
  largest part, as minimap2 loads one part at a time.
  With `--split-prefix` minimap2 re-reads several query files as segments
  of one fragment: records beyond the shortest file are skipped and
  minimap2 aborts (`write_sam_cigar` assertion; wheat, 2026-09-25), and
  stdin gives empty output. A Logan chunk's contig FASTAs are therefore
  concatenated into one query file when the index is split.
  `varus logan` builds its index in one part (`-I` = genome size) when that
  fits in memory (~8 bytes per base to build, within 90 % of available
  memory): on wheat the split index took 5.9 h against 2.6 h in one part,
  same 50 runs selected (43 at the same rank), tile weights 4.5 % apart.
  `varus index --longreads` keeps minimap2's default, as it may run in a
  job with different memory than the alignment.
- BAM indexes for the region-split scan are CSI: BAI cannot hold
  chromosomes over 512 Mbp (wheat 3B: 852 Mbp), so the parallel scan fell
  back to one pass with a warning per batch. `LOGAN.bam` keeps BAI and
  falls back to CSI.
- Sequences over 2^31 - 1 bp (axolotl, lungfish chromosomes): minimap2
  2.31 drops such a FASTA record from its index with only a warning, so its
  reads went unmapped silently, and BAM cannot store the positions.
  `varus index`, `varus logan` and `varus run` now stop with an error
  naming the sequences (checked from `<genome>.fai`, built if missing).
- When `samtools sort` fails, the aligner dies of SIGPIPE; the error now
  names `samtools sort` instead of "hisat2 exited with status -13".
- Memory detection inside Singularity: the SLURM job's cgroup is not
  visible there, so the node's free memory was used (a `--mem=6G` job saw
  158 GB). The SLURM allocation (`SLURM_MEM_PER_NODE`, or
  `SLURM_MEM_PER_CPU` x CPUs) minus VARUS's own processes now caps it.
- Nextflow: `VARUS_INDEX`, `VARUS_LOGAN` and `VARUS_RUN` scale memory (and
  INDEX/LOGAN time) with the genome size and retry an out-of-memory kill
  with twice the memory; wheat: 137 / 149 / 46 GB, small genomes keep the
  old defaults. The fixed values in `example.config` were removed.

### Removed

- `--pipeline-downloads` (and the Nextflow `--varus_pipeline_downloads`).
  With `--parallel-downloads 1` it never overlapped a download with
  alignment (the next download only started after the batch was scored);
  it only switched on `--merge-batches`, which changed the K=1 pick
  sequence. Use `--parallel-downloads` ≥ 2 for concurrent downloads.
- Per-iteration coverage dump is now opt-in (`--coverage-trace N`).
- Per-batch FASTA/BAM are deleted after counting (`--keep-batches` to retain).
