# Minibwa integration

The `test_minibwa` branch evaluates minibwa as a replacement for bwa-mem2 in
megSAP's short-read alignment workflow, as described in
[issue #606](https://github.com/imgag/megSAP/issues/606).

## Implementation

- `src/Tools/mapping_bwa.php` invokes minibwa's native `map` command. The wrapper
  filename and command-line interface are retained for existing pipeline callers.
- `src/Install/index_genome.php` builds minibwa reference indexes and retains
  the samtools FASTA index, checksum and reference-cache generation.
- `src/Common/genomics.php` recognizes minibwa program headers when determining
  the genome build of a BAM file.
- `settings.ini.default` registers the minibwa container version.

Read-group construction, optional duplicate marking with samblaster, conversion
to BAM, coordinate sorting and BAM indexing remain unchanged.

## Container

| Component | Value |
| --- | --- |
| Recipe | `data/tools/container_recipes/minibwa_r429.def` |
| Base image | `ubuntu:24.04` |
| Minibwa source commit | `18bd00aaa868529c9dc5357a59d767d17d5da44a` |
| Container version | `r429-20261207` |
| Image filename | `minibwa_r429-20261207.sif` |

The recipe enables OpenMP for indexing and retains zlib and the OpenMP runtime
as explicit runtime dependencies. The source and licenses remain available
under `/opt/minibwa`; `SOURCE_COMMIT` records the source revision.

Example build command, executed from the repository root with an existing
output directory:

```bash
CONTAINER_DIR=/path/to/containers
apptainer build "$CONTAINER_DIR/minibwa_r429-20261207.sif" \
  data/tools/container_recipes/minibwa_r429.def
```

The `%test` section indexes and aligns the upstream mitochondrial example and
checks read-group information, the program header and MD tags. The pinned
source reports `0.7-r429-dirty`; the suffix is part of the upstream version
string at this commit.

The existing `src/IMGAG/container_build.php` helper can also build the recipe
with `-tool minibwa -tag r429`. That helper derives the image filename from
the build date, so the active configuration must match the resulting filename.

## Configuration

The active configuration requires the following container entry:

```ini
container_minibwa = r429-20261207
```

`container_folder` must contain the corresponding SIF image, unless it is
already available in the local container cache. An existing `settings.ini`
does not inherit new entries from `settings.ini.default`. The entry must
therefore be included in `settings.ini` or in a complete configuration supplied
through `--conf`.

The development image is intended to be built locally. The standard container
download script requires a published image and checksum on megsap.de; it is
not suitable for installing an unpublished development image and may overwrite
a local image during a failed download attempt.

## Reference preparation

The comparison requires the same no-alt GRCh38 FASTA used for the bwa-mem2
baseline, including masking and contig naming. Minibwa requires two additional
files beside the FASTA:

- `GRCh38.fa.l2b`: encoded reference sequence.
- `GRCh38.fa.mbw`: BWT and sampled suffix array.

Existing bwa-mem2 indexes are not compatible with minibwa.

For isolated testing, an unchanged copy of the prepared FASTA can be indexed
in a separate directory. Keeping the filename `GRCh38.fa` allows the existing
genome-build detection to identify the reference. The active configuration
can select this copy explicitly:

```ini
genome_fasta_override = "/path/to/reference/GRCh38.fa"
```

Without an override, `genome_fasta()` may prefer a FASTA on
`/mnt/genome_ramdrive/` or in the local data cache. The selected FASTA must have
the minibwa indexes beside it. A regular FASTA copy avoids bind-mount problems
caused by symlinks resolving to a different directory from the index files.

Example indexing command:

```bash
php src/Install/index_genome.php \
  -in /path/to/reference/GRCh38.fa \
  -threads 8 \
  --conf /path/to/settings.ini
```

Standard minibwa indexing requires over 50 GB RAM for a human genome. The
`-low_mem` option selects the slower BWT-SW index builder when memory is limited.
The `-mask` option is unnecessary when indexing an already prepared, masked
reference.

## Alignment

The wrapper constructs a command of the following form:

```bash
minibwa map GRCh38.fa -K 100000000 -Y -b MD \
  -R '@RG\tID:sample\tSM:sample\tLB:sample\tPL:ILLUMINA' \
  -t 8 read1.fastq.gz read2.fastq.gz
```

| Option | Purpose |
| --- | --- |
| `map` | Use minibwa's native alignment interface. |
| `-K 100000000` | Retain the 100-million-base batch size. |
| `-Y` | Retain soft clipping for supplementary alignments. |
| `-b MD` | Include MD tags, which bwa-mem2 normally produces. |
| `-R` | Preserve the read-group metadata assembled by megSAP. |
| `-t` | Set the number of mapping worker threads. |

The previous `-v 2` argument is omitted because native `minibwa map` does not
accept it. Minibwa's adaptive mapping defaults remain enabled.

The wrapper checks that both minibwa indexes are present, readable and
nonempty before removing an existing output BAM. Genome-build detection
recognizes the minibwa `@PG` header using the reference-path search already
used for minimap2.

When a separate configuration is used, `--conf` must be passed to the entry
point. ToolBase propagates it to child tools invoked through `execTool()`.

## Validation status

Preliminary checks covered PHP syntax, compilation of the pinned minibwa
source, indexing and alignment of the upstream mitochondrial example, BAM
sorting and indexing, duplicate marking, genome-build detection and failure
handling for missing indexes. These checks used native executables; the PHP
wrapper checks used an adapter in place of container execution. They do not
validate the SIF build or container bind mounts.

The remaining evaluation consists of:

1. Verifying the container build and execution, full-reference indexing and
   a small alignment in the target environment.
2. Running the megSAP tool and pipeline tests and reviewing differences from
   the bwa-mem2 baseline.
3. Comparing WGS variant calls, for example for `NA12878x3_33`, using matched
   input data, reference sequence and downstream analysis settings.

The full tool/pipeline comparisons and WGS variant comparison have not yet
been performed. Existing expected BAM outputs are retained pending review
of alignment changes.

## References

- [megSAP issue #606](https://github.com/imgag/megSAP/issues/606)
- [Pinned minibwa source](https://github.com/lh3/minibwa/tree/18bd00aaa868529c9dc5357a59d767d17d5da44a)
- [Minibwa manual](https://github.com/lh3/minibwa/blob/18bd00aaa868529c9dc5357a59d767d17d5da44a/minibwa.1)
- [Apptainer definition files](https://apptainer.org/docs/user/latest/definition_files.html)
