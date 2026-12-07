<p align="center">
  <img src="docs/figures/logo.jpeg" alt="pyVARUS: Drawing Diverse Samples from RNA-Seq Libraries" width="600">
</p>

$${\color{lightgray}\scriptsize\text{Logo generated with Google Gemini.}}$$

Authors: Lars Gabriel & Katharina J. Hoff, University of Greifswald, Germany

**pyVARUS** automates the selection and download of a limited number of
RNA-seq reads or long transcriptome reads from NCBI's Sequence Read Archive 
(SRA; Katz et al., 2022, [DOI:10.1093/nar/gkab1053](https://doi.org/10.1093/nar/gkab1053)), 
targeting a sufficiently high coverage of many genes for the annotation of 
protein coding genes in eukaryotic genomes. Your own gzipped FASTQ
libraries can be sampled the same way, alone or together with SRA runs
([`--fastq`](#sampling-from-local-fastq-files---fastq)).

pyVARUS is a major overhaul of
[VARUS](https://github.com/Gaius-Augustus/VARUS) (Stanke et al., 2019,
[DOI:10.1186/s12859-019-3182-x](https://doi.org/10.1186/s12859-019-3182-x)).
It keeps the core ideas of VARUS (greedy online sampling, coverage tiles, 
spliced junction hints) but has been sped up by orders of magnitude, made 
more robust, and extended to long-read RNA-seq. An optional pre-screen of candidate runs with 
[Logan](https://github.com/IndexThePlanet/Logan) (Chikhi et al.,
2024, [DOI:10.1101/2024.07.30.605881](https://doi.org/10.1101/2024.07.30.605881))
increases the yield of downloaded reads and reduces wasted downloads. The
entire pipeline can be run with a single command, and a
[Nextflow](https://www.nextflow.io/) (Di Tommaso et al., 2017,
[DOI:10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820)) wrapper is
provided for batch processing of multiple species.

> [!IMPORTANT]
> **`varus run` deletes `VARUS.bam` once it has written the StringTie
> assembly `stringtie.gtf` and the intron hints `hints.gff`** (`--keep-bam`
> keeps it). To be able to rebuild it later with `varus replay`, archive
> these three things together with your annotation:
>
> 1. `VARUS.manifest.tsv`
> 2. `VARUS.splicedb.log.gz`
> 3. the exact genome FASTA the run used (or its accession and version; the
>    manifest stores its MD5)
>
> Keep `CITATIONS.md` as well: the rebuild does not need it, but it lists
> what to cite for this run. Everything else in the output directory can be
> deleted. See
> [Archiving and rebuilding the BAM](#archiving-and-rebuilding-the-bam).

## Installation

### Container (recommended)

The container contains pyVARUS and all required dependencies, so nothing
else needs to be installed: HISAT2 (Kim et al., 2019,
[DOI:10.1038/s41587-019-0201-4](https://doi.org/10.1038/s41587-019-0201-4)),
[rustar-aligner](https://github.com/scverse/rustar-aligner) 0.2.0 (for
`--aligner rustar`),
minimap2 (Li, 2018,
[DOI:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191)),
SAMtools (Danecek et al., 2021,
[DOI:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008)),
[sra-tools](https://github.com/ncbi/sra-tools) and zstd. Use
Singularity/Apptainer:

```sh
singularity pull pyvarus.sif docker://gaiusaugustus/pyvarus:latest
singularity exec pyvarus.sif varus --help
```

Prefix every `varus ...` command in this README with
`singularity exec pyvarus.sif`. Singularity mounts your home directory by
default, so the [NCBI cache setting](#disable-the-ncbi-cache) applies
inside the container too.

With `singularity exec --contain` (isolated `/tmp` and home, common in
cluster jobs), three things change:

- The working directory is not kept. Pass `--pwd DIR`, or give
  `--runlist`, `--outdir` and all other paths as absolute paths; otherwise
  relative paths such as `Runlist.tsv` are not found.
- Only bound directories are visible. Bind a parent directory (`-B /tmp`)
  before any subdirectory. A subdirectory of `/dev/shm` cannot be bound to
  the same path; mount it elsewhere, for example
  `-B /dev/shm/job123:/shm`.
- Your home directory is not mounted, so the
  [NCBI cache setting](#disable-the-ncbi-cache) does not apply and batch
  downloads may be cached inside the container. Bind it with `-B "$HOME"`.

```sh
singularity exec --contain --pwd "$PWD" -B /tmp -B "$PWD" -B "$HOME" pyvarus.sif \
    varus run "Schizosaccharomyces pombe" genome.fa --runlist Runlist.tsv ...
```

Or use Docker (the entry point is `varus`, so pass the subcommand directly):

```sh
docker run --rm -v "$PWD":/data -w /data gaiusaugustus/pyvarus:latest --help
```

### Conda

If you do not have conda yet, install
[Miniforge](https://github.com/conda-forge/miniforge):

```sh
curl -L -O "https://github.com/conda-forge/miniforge/releases/latest/download/Miniforge3-$(uname)-$(uname -m).sh"
bash Miniforge3-$(uname)-$(uname -m).sh
```

Create an environment with all external tools (and `pysam`, so it does not
have to be compiled), then install pyVARUS into it:

```sh
conda create -n pyvarus -c conda-forge -c bioconda \
    python=3.11 hisat2 minimap2 "samtools>=1.17" sra-tools zstd pysam stringtie=3.0.3
conda activate pyvarus

git clone https://github.com/Gaius-Augustus/pyVARUS.git
cd pyVARUS
pip install -e ".[align]"   # add ',dev' for the test suite
varus --help
```

`rustar-aligner` (only for `--aligner rustar`) has no conda package;
[`docs/manual_install.md`](docs/manual_install.md) says how to install it.
The container includes it.

### Disable the NCBI cache

Whichever way you install, disable the sra-toolkit cache once so batch
downloads do not silently fill `~/.ncbi/public/sra/`:

```sh
mkdir -p ~/.ncbi
echo '/repository/user/cache-disabled = "true"' >> ~/.ncbi/user-settings.mkfg
```

### Other installation methods

Installing without container or conda (distro packages, plain `pip`, the
list of external tools and what needs them) is described in
[docs/manual_install.md](docs/manual_install.md).

## Quick start

Three commands:

```sh
# 1. Query NCBI SRA for the short-read RNA-seq runs of the species
#    (PacBio and ONT runs are excluded; see --longreads below)
varus runlist "Schizosaccharomyces pombe" --outdir Sp/ --email you@host

# 2. Build a HISAT2 index of the genome
varus index   genome.fa --outdir Sp/genome/ --threads 8

# 3. Run the online sampling loop
varus run     "Schizosaccharomyces pombe" genome.fa \
              --runlist Sp/Runlist.tsv          \
              --index   Sp/genome/hisatidx      \
              --max-batches 1000 --threads 8    \
              --outdir  Sp/
```

`varus run` samples reads (with `--logan` it first screens the candidate
runs by their Logan contigs, see
[Logan pre-screen](#logan-pre-screen-varus-logan)). Outputs in `Sp/`:

| File | Contents |
|---|---|
| `logan/`, `Runlist.logan.tsv` | with `--logan`: Logan pre-screen, per-run ranking, contig introns, filtered runlist |
| `VARUS.bam` | merged coordinate-sorted alignment of all sampled batches (aligned reads only); deleted after the assembly unless `--keep-bam` |
| `stringtie.gtf` | StringTie 3.0.3 assembly of `VARUS.bam` (`-L` for `--longreads`), as Paludamentum makes it |
| `hints.gff` | stranded intron hints of `VARUS.bam`, as `bam2hints --intronsonly` + `filterIntronsFindStrand.pl --score` write them |
| `introns.gff` | cumulative spliced-junction hints (strand `.`; the strand-resolved set feeds the aligner's splice-site DB: `intronDB.splice_sites` for HISAT2, `intronDB.sjdb.tsv` for rustar, `intronDB.junc.bed` for minimap2) |
| `Coverage.csv` | UMR count per 5 kb tile |
| `RunStatistics.csv` | per-run summary (downloads, UMR%, bad-quality flag) |
| `BatchTimings.tsv` | per-batch wall time by phase (download, align, scan, DB, estimator) |
| **`VARUS.manifest.tsv`** | **archive this:** every batch in `VARUS.bam` (SRA run, spot range, splice-DB version, aligner threads), the aligner, `--min-intron-len` and `--max-intron-len`, tool versions, genome MD5, command line |
| **`VARUS.splicedb.log.gz`** | **archive this:** every version of the aligner's splice-site DB |
| `CITATIONS.md` | what to cite for this run: the references of the tools and data it used (HISAT2, rustar with STAR, or minimap2; StringTie; Logan with `--logan`), each with its DOI, and the same as BibTeX. `varus replay` and `varus assemble` write it as well |

### Assembly for Paludamentum (`stringtie.gtf`, `hints.gff`)

Paludamentum reads two things from a VARUS BAM: a StringTie assembly and
intron hints. `varus run` writes both at the end of the run, made exactly as
Paludamentum makes them, so the BAM does not have to be kept for
Paludamentum: `varus run` deletes it once both files are written
(`--keep-bam` keeps it). Point Paludamentum at the output directory (`rnaseq_varus` for short
reads, `isoseq_varus` for `--longreads` runs).

- `hints.gff` follows `bam2hints` in everything but one point: bam2hints
  wraps intron multiplicities above 65535 (16-bit counter); pyVARUS writes
  the true count.
- If StringTie or the hint extraction fails, `varus run` exits with status
  **4** and keeps `VARUS.bam`.

Paludamentum's mixed mode (short reads and Iso-Seq) needs one assembly of
both BAMs (`stringtie --mix`). Run both `varus run` with `--keep-bam`,
then

```sh
varus assemble genome.fa --short Sp_short/VARUS.bam --long Sp_long/VARUS.bam \
               --outdir Sp_mixed/ --threads 8
```

and pass `Sp_mixed/` to Paludamentum as `mixed_varus`. `varus assemble` checks
that both BAMs were aligned to this genome (MD5 in their manifests) and writes
`VARUS.assembly.tsv`. With one BAM it writes `stringtie.gtf` and `hints.gff`
as `varus run` does, e.g. for BAMs from older runs.

### Archiving and rebuilding the BAM

`VARUS.bam` is large; the reads in it come from public SRA runs. For the
long term, keep only these files:

| Keep | Why |
|---|---|
| `VARUS.manifest.tsv` | which spot ranges of which SRA runs are in the BAM, and which splice-DB version and aligner thread count each batch was aligned with |
| `VARUS.splicedb.log.gz` | the splice-site DB grows while VARUS runs, and each batch is aligned against the DB of that moment; this log holds every version |
| the genome FASTA | the same file, byte for byte (`varus replay` checks the MD5 stored in the manifest). If the genome is public, its accession and version are enough |

Both VARUS files are small compared to the BAM: the manifest has one line per
download, the log a line per junction change. Neither can be recreated after the run: if
you delete them, the BAM can no longer be rebuilt. `introns.gff` is **not** a
substitute for the splice-DB log, and `BatchTimings.tsv` is **not** a
substitute for the manifest (it misses `--bootstrap-all` batches and is appended to on
every run in the same directory).

Keep `CITATIONS.md` too. The rebuild does not need it, and `varus replay`
writes a new one, but that one names the pyVARUS version of the replay and
misses the Nextflow reference of a run made with the Nextflow pipeline.

To rebuild the BAM:

```sh
varus index  genome.fa --outdir genome/ --threads 8
varus replay archive/VARUS.manifest.tsv genome.fa \
             --index genome/hisatidx --threads 8 --outdir rebuilt/
```

`varus replay` expects `VARUS.splicedb.log.gz` next to the manifest
(`--splice-db-log` points elsewhere). It downloads the same reads again,
aligns each batch against the splice-site DB it was aligned with originally
and with the same number of aligner threads, and writes `rebuilt/VARUS.bam`.
HISAT2 2.2 places some reads differently with a different `-p` (measured:
about 1 % of the records of a 50 000-pair batch differ between `-p 13` and
`-p 15`). So replay uses the thread count from the manifest, whatever
`--threads` says; `--threads` only sets sorting and merging. No sampling happens; the read set is fixed by
the manifest. For a `--longreads` run, pass the minimap2 `.mmi` from `varus
index --longreads` as `--index`; for a run with `--aligner rustar`, the
directory from `varus index --aligner rustar`. The aligner,
`--min-intron-len` and `--max-intron-len` are taken from the manifest.

What to expect:

- **Same alignments** if you use the aligner version recorded in the manifest
  (`#aligner_version=`). `varus replay` warns when the aligner or samtools
  version differs; a different HISAT2, rustar or minimap2 version can place some reads
  differently. Replaying with the same pyVARUS container image tag as the
  original run keeps all tool versions the same. Records with equal
  coordinates may come out in a different order.
- **Checked per batch:** the share of uniquely mapped reads of every batch is
  compared with the original run, and differences are logged.
- **SRA must still serve the runs.** If a run has been withdrawn, `varus
  replay` exits with status 2, writes what it could as
  `VARUS.incomplete.bam` and lists the missing batches in
  `replay_missing.tsv`. If you cannot accept that risk, archive the reads
  themselves; they are about as large as the BAM.
- Downloading and aligning take roughly as long as in the original run;
  the Logan pre-screen and the sampling are skipped.
- **Batches from local FASTQ files** (`varus run --fastq`) are extracted
  from those files again. The manifest records their absolute paths
  (`#local_fastq.<name>=`); if the files have moved, `varus replay
  --fastq-dir DIR` looks for them by name in `DIR`. Archive the FASTQ files
  themselves, since nobody else serves them.

### Options

`varus run --help` lists the options every user may need; `--help-all` adds
the expert options below.

| Flag | Default | Notes |
|---|---|---|
| `--runlist` | -- | `Runlist.tsv` from `varus runlist` (SRA runs); `--runlist` and/or `--fastq` is required |
| `--fastq R1.fq.gz[,R2.fq.gz]` | -- | sample a local gzipped FASTQ library; repeatable; see [below](#sampling-from-local-fastq-files---fastq) |
| `--fastq-platform` | -- | with `--longreads`: `PACBIO_SMRT` or `OXFORD_NANOPORE` for the `--fastq` libraries (minimap2 preset) |
| `--index` | required | from `varus index` |
| `--outdir` | cwd | output directory; the Logan pre-screen (`--logan`) writes `<outdir>/logan/` |
| `--threads` | 4 | total CPU budget; pyVARUS splits it between the stages that run at once (see [Threads and machine size](#threads-and-machine-size)) |
| `--max-batches` | 1000 | hard upper bound on download iterations |
| `--seed` | random | random seed for a reproducible run order |
| `--longreads` | off | align with minimap2 (long-read RNA-seq); see [below](#long-read-rna-seq---longreads) |
| `--aligner` | `hisat2` | short-read aligner: `hisat2` or `rustar`; `--index` must be an index of the same aligner; see [Species with very short introns](#species-with-very-short-introns---aligner-rustar---min-intron-len) |
| `--min-intron-len N` | aligner's own | shortest intron in bp, for the aligner and for `hints.gff`; below 20 it needs `--aligner rustar`; see [Species with very short introns](#species-with-very-short-introns---aligner-rustar---min-intron-len) |
| `--max-intron-len N` | aligner's own | longest intron in bp, for the aligner (minimap2 too, also in the Logan pre-screen) and for `hints.gff`; at least 20 and greater than `--min-intron-len`; see [Longest intron](#longest-intron---max-intron-len) |
| `--logan` | off | run the Logan pre-screen first (see [below](#logan-pre-screen-varus-logan)) |
| `--keep-bam` | off | keep `VARUS.bam`; by default it is deleted once `stringtie.gtf` and `hints.gff` are written (see [Assembly for Paludamentum](#assembly-for-paludamentum-stringtiegtf-hintsgff)) |

#### Expert options (`varus run --help-all`)

Sampling parameters. The defaults are those of the VARUS paper and of the
benchmarks in [`docs/benchmark_logan.md`](docs/benchmark_logan.md); changing
them changes what is sampled.

| Flag | Default | Notes |
|---|---|---|
| `--batch-size` | 50000 / 2000 | reads per batch (short / `--longreads`) |
| `--tile-size` | 5000 | bp per coverage tile |
| `--min-uniq-pct` | 5.0 | reject batches below this UMR % (low-quality alignment) |
| `--min-mapq` | 60 / 1 | uniqueness MAPQ cutoff (short / `--longreads`) |
| `--bootstrap-all` | off | seed one batch from every run before the greedy loop (v1 `--loadAllOnce`) |
| `--profit-condition` | off | stop early when expected marginal gain <= 0 (never fired in the benchmarks) |
| `--advanced KEY=VALUE` | -- | estimator hyperparameters: `lambda=3`, `pseudo-count=0.1`, `cost=0` (v1: `lambda=10`, `pseudo-count=1`) |
| `--keep-batches` | off | retain per-batch FASTA/BAM after counting |
| `--coverage-trace N` | 0 (off) | snapshot Coverage every N batches |

Speed knobs. None of them changes what is sampled, except
`--parallel-downloads 1`, which reproduces the serial v1 loop.

| Flag | Default | Notes |
|---|---|---|
| `--parallel-downloads K` | 6 | keep K batch downloads in flight; picks account for in-flight batches (see [Speed-ups](docs/speedups.md)); 1 = strictly serial v1 loop and pick sequence |
| `--merge-batches N` | 10 | fetch up to N consecutive batches of a run in one download while greedy selection would pick that run again anyway (1 = off; not used with `--parallel-downloads 1`) |
| `--scan-workers N` | auto | scan merged batches by genome region in N processes (identical counts; 0 or 1 = one pass). Default `--threads`/8, at most 4, none below 16 threads |
| `--merge-every N` | 100 | merge batch BAMs in the background every N accepted batches (0 = one final merge) |
| `--splice-db-min-mult N` | 1 | only junctions seen ≥ N times enter the aligner's splice-site DB |

Logan options of `varus run`. The pre-screen's own options (candidate count,
gates, weights) belong to `varus logan`; run it as a separate step to set
them.

| Flag | Default | Notes |
|---|---|---|
| `--logan-dir DIR` | `<outdir>/logan` | use an existing `varus logan` output instead of running the pre-screen |
| `--logan-top K` | 0 (all) | restrict the loop to the K best-ranked runs |
| `--logan-keep-unprocessed` | off | also sample the runs Logan could not process (newer than the last Logan rebuild, or not among the screened candidates). By default only accepted runs are sampled, unless they hold fewer batches than `--max-batches` |
| `--logan-prior-batches B` | 1 | weight of the Logan prior in batch equivalents (0 = seed the splice DB only) |
| `--logan-merge-introns` | off | include Logan contig introns in the final `introns.gff` |

`varus run` exits with status **3** when no batch passed the quality gate
(no `VARUS.bam` is written). Wrappers should treat this as "no usable
RNA-seq", not as a crash. Status **4**: the assembly failed, `VARUS.bam` is
kept. Per-batch phase timings are written to
`BatchTimings.tsv`.

### Threads and machine size

Set `--threads` to the number of cores the job owns (under SLURM,
`$SLURM_CPUS_PER_TASK`) for both `varus logan` and `varus run`. Nothing else
has to change with the machine: pyVARUS splits the budget between the stages
that run at the same time and logs the split in its `Thread budget` line
([how it is split](docs/speedups.md#threads-and-machine-size)).

What to expect with the Logan pre-screen on a 38.8 Mbp algal genome
(*Chlorella sorokiniana*, 391 candidate runs, 1000 batches):

![Total wall time with the Logan pre-screen by thread count, compared with v1](docs/figures/threads.svg)

The gray bars are v1 on the same genome. Its serial loop waits for one
download at a time, so more threads do not help: 4.3 h with 2 threads,
4.5 h with 48.
The Logan stage is limited by CPU and grows with genome size and the number
of screened runs (mouse, 2.7 Gb: 76 min at 48 threads). The online sampling
is limited by downloads and takes 14–25 min at 48 threads on every benchmark
genome, so more than 48 threads does not make a run faster. The results are
the same at every thread count. Each minimap2 process loads its own copy of
the index; pass `--align-groups 1` on a shared node. Network limits and
memory rules: [Speed-ups](docs/speedups.md#what-limits-a-run).

### Logan pre-screen (`varus logan`)

[Logan](https://github.com/IndexThePlanet/Logan) provides an assembly
(contigs, k = 31) of nearly every public SRA run.
Aligning a run's contigs (3–5 MB compressed) to the genome takes seconds and
already tells pyVARUS which genome tiles that run expresses, which runs are
from the wrong organism, and which splice junctions it supports. The
pre-screen is **off by default**. With `--logan`, `varus run` runs it for
every candidate run *before* any reads are downloaded, writes
`<outdir>/logan/` and `<outdir>/Runlist.logan.tsv`, and reuses an existing
`<outdir>/logan/` on a rerun. To set the pre-screen's own options (candidate
count, gates, weights), run it as a separate step; `varus run` then picks
up its output:

```sh
varus logan genome.fa --runlist Sp/Runlist.tsv --outdir Sp/ --threads 8 \
            --max-candidates 1000
varus run   "Schizosaccharomyces pombe" genome.fa --runlist Sp/Runlist.tsv \
            --index Sp/genome/hisatidx --outdir Sp/ --threads 8 --logan  # finds Sp/logan/
```

`--logan-dir` points `varus run` at a pre-screen stored elsewhere.

The pre-screen inside `varus run --logan` screens only runs of the run's read
type (short-read, or long-read with `--longreads`). Standalone `varus logan`
has no read-type setting and screens every run in its list, and a `logan/`
directory written earlier and reused by `varus run` keeps what it screened.

What it does:

1. samples up to `--max-candidates` (500) runs, round-robin over
   BioProjects, and checks Logan availability with HTTP `HEAD` (cached;
   see [Candidates](#candidates-how-many-runs-logan-screens));
2. streams the contigs over `--download-workers` (8) connections, aligns
   them with `minimap2 -ax splice --secondary=no -G 20000` (`--max-intron`;
   inside `varus run --logan` the run's `--max-intron-len`, if set) in chunks of
   `--chunk-runs` (25) runs, and records per run the 5-kb tiles covered and
   the introns found (weighted by the contigs' `ka:f` abundance, capped).
   Each chunk is split into `--align-groups` minimap2 processes (one per
   ~15 threads, 1–4; 3 at 48 threads) whose output is piped straight into
   their own scanner processes, so nothing is sorted or written to disk
   unless `--logan-bam` asks for the chunk BAMs (fewer groups if the index
   copies would not fit in memory);
3. rejects runs whose contigs cover fewer than `--min-tiles-frac` (10 %) of
   the tiles of the best run (foreign organisms, empty runs) or whose contigs
   diverge from the genome by more than `--max-divergence` (median minimap2
   `de`, default 0.05: other species of the same genus still cover the genome
   with minimap2, but HISAT2 maps under 5 % of their reads), and estimates
   each run's *yield* (fraction of abundance × length contig mass that maps;
   mixed or contaminated samples score low even when their coverage is broad);
4. ranks the accepted runs by greedy maximisation of the VARUS score
   Σ log(1 + c_j), each run weighted by its yield, and writes
   `Runlist.logan.tsv` (rejected runs removed, ranked runs first),
   `logan/LoganRanking.tsv`, `logan/logan_introns.gff` and a seed
   splice-site DB.

#### Candidates: how many runs Logan screens

The pre-screen can only judge the runs it screens, and by default `varus run`
samples only the runs it accepted. 500 candidates are 66 % of the 762 runs
of *Takifugu rubripes* but 1 % of the 47 394 runs of *Bos taurus*. For
*Bos taurus*, gene prediction from the VARUS BAM (Tiberius and Drusilla in
Paludamentum, gene F1 against RefSeq) was 78.8 with 500 candidates (3 seeds,
78.3–79.0) and 79.6 with 2000; the Logan stage took 53 min and 3.6 h at 48
threads. The default stays at 500. For species with many runs, run
`varus logan --max-candidates 2000` as a separate step before `varus run`;
it buys a small gain for about 6 s per extra candidate on a 2.8 Gb genome. Details:
[benchmark](docs/benchmark_logan.md#candidates-for-many-run-species).

`varus run` then drops rejected runs, seeds `intronDB` before the first
batch, gives the first picks to the ranked runs in rank order (without this
the cold-start shared prior out-scores every informative profile), and gives
every accepted run an estimator prior worth `--logan-prior-batches` (1) real
batches with its expected read count scaled by the yield. `--logan-top K`
restricts the loop to the K best-ranked runs. Logan is rebuilt in full at
discrete time points, so runs newer than the last rebuild, and runs beyond
`--max-candidates`, are "unprocessed". By default the loop samples only the
accepted runs (the best Logan configuration in the benchmarks: fewest
rejected batches, same score). The unprocessed runs are kept as well when
the accepted runs cannot fill the run, i.e. when they hold fewer batches of
`--batch-size` spots than `--max-batches` (species with few runs in Logan),
and always with `--logan-keep-unprocessed`; they then stay eligible with the
shared prior, their expected read count discounted by the gate's acceptance
rate. `varus logan` exits 3 when no run is accepted and 4 when the bucket is
unreachable. When `varus run` runs the pre-screen itself, exit 3 drops the
rejected runs and samples the unprocessed ones without a prior, and exit 4
continues without the pre-screen.

Requirements: `minimap2` on `PATH` (the `zstandard` package is installed
with pyVARUS; the `zstd` binary works as a fallback).

### Long-read RNA-seq (`--longreads`)

PacBio Iso-Seq and ONT direct-RNA runs from SRA are aligned with `minimap2 -ax splice`
instead of HISAT2. The same online algorithm runs on top -- only the alignment, the
splice-DB feedback format, and a few defaults change.

```sh
# 1. Restrict the SRA query to long-read platforms (PacBio + ONT).
varus runlist "Schizosaccharomyces pombe" --outdir Sp/ --email you@host --longreads

# 2. Build a minimap2 splice index instead of HISAT2.
varus index   genome.fa --outdir Sp/genome/ --threads 8 --longreads

# 3. Run with --longreads. The default --batch-size drops from 50000 to 2000
#    because long-read SRA runs have far fewer spots. The minimap2 preset
#    (Iso-Seq vs ONT direct-RNA) is auto-selected per run from the platform
#    column of Runlist.tsv.
varus run     "Schizosaccharomyces pombe" genome.fa     \
              --runlist Sp/Runlist.tsv                  \
              --index   Sp/genome/mm2idx.mmi            \
              --longreads                               \
              --max-batches 1000 --threads 8 --outdir Sp/
```

Differences vs the HISAT2 path:

- `--index` points at the `.mmi` *file* rather than a stem. The Logan
  pre-screen aligns the contigs against this index.
- `Runlist.tsv` has a `platform` column (e.g. `PACBIO_SMRT`, `OXFORD_NANOPORE`)
  parsed from the SRA `<Instrument>` tag, next to the `bioproject` column the
  Logan pre-screen samples over. The controller maps it to the minimap2
  preset per run (`PACBIO_SMRT` -> `-ax splice`; `OXFORD_NANOPORE` -> `-ax splice -uf -k14`).
  Old 6-column runlists still load (platform falls back to empty + a warning).
- Read types are kept apart. Without `--longreads`, `varus runlist` excludes
  PacBio and ONT from the SRA query, and `--longreads` returns only those.
  `varus run` also screens the list it is given: runs of the other read type
  are left out with a warning, so an older mixed `Runlist.tsv` is safe. A row
  with no platform is kept, since it cannot be screened.
- The splice-DB written each round is `intronDB.junc.bed` (BED12 for `minimap2 --junc-bed`)
  instead of `intronDB.splice_sites` (HISAT2 tab format).
- The uniqueness % is computed by scanning the BAM (primary, MAPQ >= `--min-mapq`),
  not parsed from a HISAT2-specific log file.

### Species with very short introns (`--aligner rustar`, `--min-intron-len`)

*Stentor coeruleus* has introns of 15 and 16 bp. A default run finds none
of them, for three reasons:

- HISAT2 does not align introns shorter than 20 bp and refuses a lower
  `--min-intronlen`.
- rustar, like STAR, aligns a gap shorter than 21 bp as a deletion unless
  told otherwise.
- `hints.gff` follows the rules of `bam2hints`: an intron is at least 32 bp
  long, and a read with a gap of 15 to 31 bp is left out altogether.

Two options of `varus run` change this:

- `--aligner rustar` aligns the short reads with
  [rustar-aligner](https://github.com/scverse/rustar-aligner), a Rust
  reimplementation of STAR (Dobin et al., 2013), instead of HISAT2. It needs
  its own index, from `varus index --aligner rustar`.
- `--min-intron-len N` sets the shortest intron. It is passed to the aligner
  (HISAT2 `--min-intronlen`, rustar `--alignIntronMin`) and to the hint
  extraction: `hints.gff` then reports introns from `N` bp on and treats
  only shorter gaps (at most 14 bp) as deletions. Below 20 it needs
  `--aligner rustar`. From 20 to 31 it also works with HISAT2, whose
  alignments already contain such introns, but the default `hints.gff`
  does not.

```sh
# 1. Runlist as usual
varus runlist "Stentor coeruleus" --outdir Sc/ --email you@host

# 2. Build a rustar index (a directory) instead of a HISAT2 index
varus index   genome.fa --outdir Sc/genome/ --threads 8 --aligner rustar

# 3. Run with rustar and the shortest and longest intron of the species
varus run     "Stentor coeruleus" genome.fa             \
              --runlist Sc/Runlist.tsv                  \
              --index   Sc/genome/rustaridx             \
              --aligner rustar --min-intron-len 15      \
              --max-intron-len 20000                    \
              --max-batches 1000 --threads 8 --outdir Sc/
```

Set `--min-intron-len` to the shortest intron you expect, not lower: every
gap of that length or more is aligned as an intron, and only the splice-site
filter (GT-AG, GC-AG, AT-AC) separates real deletions from introns in
`hints.gff`. StringTie needs no option; it assembles the introns that the
aligner wrote.

Measured on simulated data (2026-12-02; a 2 Mbp genome with 1,195 introns
of 15 and 16 bp in 400 genes, 100,000 pairs of 100 bp reads sampled in 10
batches; rustar-aligner 0.2.0, HISAT2 2.2.3, StringTie 3.0.3):

| | true introns in `hints.gff` | other introns in `hints.gff` | true introns in `stringtie.gtf` |
|---|---|---|---|
| `--aligner rustar --min-intron-len 15` | 1,193 of 1,195 | 36 | 1,193 of 1,195 |
| default (HISAT2) | 0 | 74 | 0 |

The same simulation at a larger scale (an 80 Mbp genome with 48,092
introns, two libraries of 500,000 pairs, `--threads 8`): VARUS stopped
sampling after 8 batches of 50,000 pairs. `hints.gff` then had 46,482 of the
true introns and 134 others, `stringtie.gtf` 46,117 and 1. The run took
136 s, of which the three junction insertions took 24, 28 and 42 s; the
index took 91 s to build. Peak memory was 2.4 GB.

These are simulated reads; no gene prediction benchmark on a real genome
has been done with rustar yet. HISAT2 remains the default.

What differs from the HISAT2 path:

- rustar needs more memory. It keeps the genome and its suffix array in
  memory: about 10 bytes per genome base to index and to align, and about
  30 while known junctions are inserted (0.8 GB, 1.0 GB and 2.4 GB on an
  80 Mbp genome).
  Larger genomes were not measured. `varus index` logs the estimate and
  warns if the memory is not available.
- The splice-site feedback is coarser. HISAT2 reads the known junctions
  from a file for every batch. rustar has to insert them into its index,
  which takes about 1 ms per junction (50 s for 48,000 junctions on the 80 Mbp genome,
  against 4 s to align a batch of 50,000 read pairs). pyVARUS therefore
  saves the index with the junctions inserted and reuses it, and writes a
  new version of the splice-site DB (`intronDB.sjdb.tsv`) only when the DB
  has grown by 20 % since the last one. The saved index is in
  `<outdir>/rustar_sjdb/` while the run lasts (one copy, about the size of
  the index). On the 80 Mbp genome the feedback raised the spliced reads of
  a batch by 13 %.
- rustar reads FASTQ only, so each FASTA batch is converted before it is
  aligned; the qualities are placeholders and are not written to the BAM.
  Reads with a non-canonical junction are left out
  (`--outSAMstrandField intronMotif`, which also adds the `XS` strand tag
  that StringTie needs).
- The manifest records the aligner and `--min-intron-len`; `varus replay`
  takes both from there and needs the rustar index as
  `--index`. In the test above the replayed BAM and `hints.gff` were
  identical to the original ones. rustar gave the same alignments with 3
  and with 8 threads.
- The Logan pre-screen works as before, but it aligns contigs with
  minimap2, which writes a gap of 15 bp as a deletion, so Logan seeds no
  short introns.
- `--aligner` is for short reads only. With `--longreads`,
  `--min-intron-len` changes `hints.gff` alone, because minimap2 has no
  such option.
- `varus assemble` reads `--min-intron-len` from the manifest next to the
  BAM, and takes its own `--min-intron-len` to override it.

### Longest intron (`--max-intron-len`)

`--max-intron-len N` sets the longest intron, in bp. It is passed to every
aligner of the run and to the hint extraction; without it each keeps its
own maximum:

| | with `--max-intron-len N` | without |
|---|---|---|
| HISAT2 | `--max-intronlen N` | 500,000 |
| rustar | `--alignIntronMax N --alignMatesGapMax N` (longest intron and longest gap between the mates) | 589,824 for both (`(2^winBinNbits) * winAnchorDistNbins`) |
| minimap2 (`--longreads`) | `-G N` | 200,000 |
| minimap2 in the Logan pre-screen of `varus run --logan` | `-G N` | 20,000 |
| `hints.gff` | introns up to `N` bp; a read with a longer gap is left out (bam2hints `--maxintronlen`) | 350,000 |

`N` must be at least 20 and greater than `--min-intron-len`. Set it to the
longest intron you expect. rustar searches the whole window up to its
maximum for every read, which on a chromosome-level genome takes most of
its run time, and a wide window lets every aligner report spurious long
introns. Measured on 2026-12-07 on 200,000 read pairs, one pass, 16 threads,
rustar-aligner 0.2.0:

| genome | rustar, default | rustar, `--max-intron-len 20000` |
|---|---|---|
| *Stentor coeruleus* | 242 s | 10–11 s |
| *Paramecium bursaria* | 290 s | 28 s |

All introns of these two species are at most 100 bp long. The junctions up
to 100 bp were the same with and without the limit; without it rustar
added only junctions longer than 20 kb. HISAT2 was hardly slower without a
limit (8 s against 6 s), but aligned more than 1,100 junctions longer than
20 kb in the 200,000 *S. coeruleus* pairs; with the limit there are none.

- The Logan contigs seed the splice-site DB. Inside `varus run --logan`
  they are aligned with the same limit, so the DB holds no intron that the
  run excludes. Run separately, `varus logan --max-intron N` sets it.
- The manifest records `--max-intron-len`; `varus replay` aligns and
  writes `hints.gff` with it, and `varus assemble` reads it from the
  manifest next to the BAM and takes its own `--max-intron-len` to
  override it for `hints.gff`.
- StringTie has no such option; it assembles the introns that the aligner
  wrote.

### Sampling from local FASTQ files (`--fastq`)

Libraries you have sequenced yourself take part in the online sampling like
SRA runs: `varus run` cuts each one into batches of `--batch-size` spots,
draws batches in a shuffled order and lets the greedy algorithm decide how
many to take from which library. Give each library with `--fastq`; a
paired-end library is two files separated by a comma, with the mates in the
same order. `--runlist` is optional when `--fastq` is given; with both, SRA
runs and local libraries compete for the batches.

```sh
varus run "Schizosaccharomyces pombe" genome.fa          \
          --fastq liver_1.fq.gz,liver_2.fq.gz            \
          --fastq leaf.fastq.gz                          \
          --runlist Sp/Runlist.tsv                       \
          --index   Sp/genome/hisatidx                   \
          --max-batches 1000 --threads 8 --outdir Sp/
```

- **Files must be gzip-compressed FASTQ** named `*.fastq.gz` or `*.fq.gz`.
  Multi-member gzip (`pigz`, `bgzip`, concatenated files, Illumina output)
  is fine; plain `.fastq`, interleaved paired files and `.bz2` are not
  accepted.
- Each file is **read once at start** (about 250 MB/s of uncompressed
  data: 3-4 minutes for a 20 GB `.fq.gz`) to count the reads and build an
  in-memory index for random access into the gzip stream. Nothing is
  copied or re-compressed to disk; a batch is then extracted in well under
  a second. Several files are indexed in parallel within `--threads`.
- The library's **name** in `RunStatistics.csv`, `VARUS.manifest.tsv` and
  `batches/` is the file name without `.fq.gz` and without the mate marker
  (`liver_1.fq.gz` + `liver_2.fq.gz` -> `liver`; `S1_R1_001.fastq.gz` ->
  `S1`). Two libraries must not share a name.
- Local libraries are **not screened by Logan** (Logan indexes SRA only);
  they are always kept, and the Logan pre-screen is skipped entirely when
  no `--runlist` is given, even with `--logan`.
- With `--longreads`, pass `--fastq-platform PACBIO_SMRT` or
  `OXFORD_NANOPORE` to choose the minimap2 preset (default `PACBIO_SMRT`
  with a warning). Paired files are not meaningful for long reads.
- `varus replay` rebuilds a BAM with local batches from the same files;
  see [Archiving and rebuilding the BAM](#archiving-and-rebuilding-the-bam).

The Nextflow pipeline below processes SRA runs only.

### Nextflow

A standalone Nextflow pipeline lives in [`nextflow/`](nextflow/):

```sh
nextflow run nextflow/main.nf \
  -c nextflow/example.config \
  --species_csv mycsv.csv \
  --outdir results \
  --ncbi_email you@host
```

`mycsv.csv` is a 2-column CSV: `species,genome` (one row per species). The
pipeline runs `VARUS_RUNLIST`, `VARUS_INDEX`, `VARUS_LOGAN` (only with
`--varus_logan true`) and `VARUS_RUN` in sequence per species.

#### Nextflow params

| Param | Default | Notes |
|---|---|---|
| `--species_csv` | required | 2-column CSV: `species,genome` |
| `--outdir` | `results` | output root |
| `--ncbi_email` | -- | contact email for NCBI Entrez (recommended) |
| `--ncbi_api_key` | -- | raises NCBI rate limit to 10 req/s |
| `--varus_max_batches` | 1000 | passed to `varus run --max-batches` |
| `--varus_batch_size` | 50000 | passed to `varus run --batch-size` |
| `--varus_tile_size` | 5000 | passed to `varus run --tile-size` |
| `--varus_min_uniq_pct` | 5.0 | passed to `varus run --min-uniq-pct` |
| `--varus_max_runs` | 0 (all) | passed to `varus runlist --max-runs` |
| `--varus_seed` | 1 | passed to `varus run --seed` |
| `--varus_bootstrap_all` | false | passed to `varus run --bootstrap-all` |
| `--varus_profit_condition` | false | passed to `varus run --profit-condition` |
| `--varus_parallel_downloads` | 6 | passed to `varus run --parallel-downloads` |
| `--varus_merge_every` | 100 | passed to `varus run --merge-every` |
| `--varus_logan` | false | run `VARUS_LOGAN` and pass `--logan-dir` to `varus run` |
| `--varus_logan_cpus`, `--varus_logan_max_candidates`, `--varus_logan_select_top`, `--varus_logan_top` | 8, 500, 50, 0 | Logan stage resources and selection |
| `--varus_index_cpus` | 8 | CPUs for `VARUS_INDEX` |
| `--varus_run_cpus` | 16 | CPUs for `VARUS_RUN` |
| `--longreads` | false | switch to minimap2 + restrict the SRA query to PacBio/ONT only (preset auto-selected per run); without it those platforms are excluded |
| `--varus_aligner` | `hisat2` | short-read aligner, `hisat2` or `rustar` (`varus index` and `varus run --aligner`); see [Species with very short introns](#species-with-very-short-introns---aligner-rustar---min-intron-len) |
| `--varus_min_intron_len` | -- | passed to `varus run --min-intron-len`; below 20 it needs `--varus_aligner rustar` |
| `--varus_max_intron_len` | -- | passed to `varus run --max-intron-len` and, with `--varus_logan true`, to `varus logan --max-intron`; at least 20 and greater than `--varus_min_intron_len`; see [Longest intron](#longest-intron---max-intron-len) |
| `--varus_keep_bam` | false | keep and publish `VARUS.bam` (`varus run --keep-bam`); by default `varus run` deletes it after the assembly. Keep it to combine a short- and a long-read run with `varus assemble` |

`VARUS_RUN` publishes `stringtie.gtf` and `hints.gff` (the Paludamentum
input) and one additional file per species: `runtime.varus.txt`
(`/usr/bin/time -p` wall/user/sys report). It also publishes
`VARUS.manifest.tsv` and `VARUS.splicedb.log.gz`, the two files to archive
(see [Archiving and rebuilding the BAM](#archiving-and-rebuilding-the-bam)).

The module can be imported into a larger workflow:

```groovy
include { VARUS_RUNLIST; VARUS_INDEX; VARUS_LOGAN; VARUS_RUN } from '/path/to/pyVARUS/nextflow/varus.nf'
```

## Tests

```sh
pip install -e ".[align,dev]"
pytest
```

The BAM/intron tests are skipped automatically when `pysam` is not importable
(Windows without htslib).

## Citation

Please cite:
[VARUS: sampling complementary RNA reads from the sequence read archive](https://bmcbioinformatics.biomedcentral.com/track/pdf/10.1186/s12859-019-3182-x).
Stanke M., Bruhn W., Becker F., Hoff K. J. (2019). *BMC Bioinformatics*, 20:558.
[DOI:10.1186/s12859-019-3182-x](https://doi.org/10.1186/s12859-019-3182-x).

pyVARUS builds on the following resources and tools; please cite them as well.
Every run writes the entries that apply to it, with BibTeX, to `CITATIONS.md`
in its output directory.

- **Logan** (only with `--logan`): Chikhi R., Lemane T., Loll-Krippleber R., et al. (2024). Logan:
  planetary-scale genome assembly surveys life's diversity. *bioRxiv*
  (preprint).
  [DOI:10.1101/2024.07.30.605881](https://doi.org/10.1101/2024.07.30.605881).
- **SRA:** Katz K., Shutov O., Lapoint R., Kimelman M., Brister J. R.,
  O'Sullivan C. (2022). The Sequence Read Archive: a decade more of explosive
  growth. *Nucleic Acids Research*, 50(D1):D387–D390.
  [DOI:10.1093/nar/gkab1053](https://doi.org/10.1093/nar/gkab1053).
- **HISAT2:** Kim D., Paggi J. M., Park C., Bennett C., Salzberg S. L. (2019).
  Graph-based genome alignment and genotyping with HISAT2 and HISAT-genotype.
  *Nature Biotechnology*, 37(8):907–915.
  [DOI:10.1038/s41587-019-0201-4](https://doi.org/10.1038/s41587-019-0201-4).
- **rustar** (only with `--aligner rustar`): Ferguson J. (2026).
  rustar-aligner: a Rust reimplementation of STAR (Spliced Transcripts
  Alignment to a Reference), the RNA-seq aligner. Software,
  https://github.com/scverse/rustar-aligner.
- **STAR** (only with `--aligner rustar`, whose algorithm rustar
  implements): Dobin A., Davis C. A., Schlesinger F., Drenkow J., Zaleski C.,
  Jha S., Batut P., Chaisson M., Gingeras T. R. (2013). STAR: ultrafast
  universal RNA-seq aligner. *Bioinformatics*, 29(1):15–21.
  [DOI:10.1093/bioinformatics/bts635](https://doi.org/10.1093/bioinformatics/bts635).
- **minimap2:** Li H. (2018). Minimap2: pairwise alignment for nucleotide
  sequences. *Bioinformatics*, 34(18):3094–3100.
  [DOI:10.1093/bioinformatics/bty191](https://doi.org/10.1093/bioinformatics/bty191).
- **SAMtools:** Danecek P., Bonfield J. K., Liddle J., et al. (2021). Twelve
  years of SAMtools and BCFtools. *GigaScience*, 10(2):giab008.
  [DOI:10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008).
- **StringTie:** Shinder I., Pertea G., Hu R., Rudnick Z., Pertea M. (2026).
  StringTie3 improves total RNA-seq assembly by resolving nascent and mature
  transcripts. *Nature Methods*, 23(6):1126–1137.
  [DOI:10.1038/s41592-026-03080-3](https://doi.org/10.1038/s41592-026-03080-3).
- **Nextflow** (only for the Nextflow pipeline): Di Tommaso P., Chatzou M.,
  Floden E. W., Prieto Barja P., Palumbo E., Notredame C. (2017). Nextflow
  enables reproducible computational workflows. *Nature Biotechnology*,
  35(4):316–319. [DOI:10.1038/nbt.3820](https://doi.org/10.1038/nbt.3820).

## Funding

pyVARUS was developed within the project *AI-GUSTUS: Eine cloud-native
Pipeline für genaue Genom-Annotation* (AI-GUSTUS: a cloud-native pipeline for
accurate genome annotation), funded by the Deutsche Forschungsgemeinschaft
(DFG, German Research Foundation), project number 552910312.

## License

GPL-3.0-or-later. See [LICENSE](LICENSE).
