# Minibwa integration

The `test_minibwa` branch evaluates minibwa as an optional alternative to
bwa-mem2 in megSAP's short-read alignment workflow, as described in
[issue #606](https://github.com/imgag/megSAP/issues/606).

## Implementation

- `src/Tools/mapping_bwa.php` selects BWA-MEM2 or minibwa from the
  `short_read_aligner` setting. The wrapper filename and command-line interface
  are retained for existing pipeline callers.
- `src/Install/index_genome.php` uses the same setting to build the corresponding
  reference indexes and retains samtools FASTA indexing, checksums and the
  reference cache.
- Missing or empty `short_read_aligner` settings use BWA-MEM2. Unsupported values
  fail with an explicit error. The selected aligner is recorded in tool logs.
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

The default is BWA-MEM2, including for existing configuration files that omit
this setting. In the active configuration's `[general]` section, use:

```ini
short_read_aligner = bwa-mem2
```

To opt into minibwa, change that entry to:

```ini
short_read_aligner = minibwa
```

For minibwa, the `[apptainer-container]` section also requires:

```ini
container_minibwa = r429-20261207
```

The BWA-MEM2 container entry and `bwa_mem2_suffix` remain supported. Selecting
BWA-MEM2 does not require the minibwa container or minibwa indexes. Merely adding
`container_minibwa` does **not** select minibwa. The choice applies to short-read
DNA calls through `mapping_bwa.php`; RNA and long-read aligners are unchanged.

For comparisons, keep two complete configurations copied from the same working
configuration and change only `short_read_aligner`. Pass `--conf` to each run;
ToolBase propagates it to child tools. Do not edit a configuration while a job
using it is running. Use separate output directories and retain existing BAMs.
Local configuration files can contain credentials and should not be committed.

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
  --conf /path/to/settings.minibwa.ini
```

Here `settings.minibwa.ini` must explicitly set `short_read_aligner = minibwa`.
With BWA-MEM2 selected, the same script instead creates BWA-MEM2 indexes.
To prepare both, run it once with each complete configuration against the same
prepared FASTA. The index formats have different filenames and can coexist.
Prepare/mask the FASTA before generating the two sets; if the FASTA changes,
rebuild both sets. Do not index or remask a reference being used by running jobs.

Standard minibwa indexing requires over 50 GB RAM for a human genome. The
`-low_mem` option selects the slower BWT-SW index builder when memory is limited.
The `-low_mem` option is rejected when BWA-MEM2 is selected; `-threads` controls
minibwa indexing only and must be positive. The `-mask` option is unnecessary
when indexing an already prepared, masked reference.

## Alignment

When minibwa is selected, the wrapper constructs the same command as before
the configurable-aligner change:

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

When minibwa is selected, the wrapper checks that both minibwa indexes are
present, readable and nonempty before removing an existing output BAM.
Genome-build detection recognizes the minibwa `@PG` header using the reference-path search already
used for minimap2.

When a separate configuration is used, `--conf` must be passed to the entry
point. ToolBase propagates it to child tools invoked through `execTool()`.

## Tests and validation

From the repository root:

```bash
# Configuration defaults, supported values, host overrides and invalid settings.
# No aligner, container, reference or database is required.
php test/test_short_read_aligner.php

# Small synthetic reference; exercises indexing, mapping, read groups, MD tags,
# duplicate marking, BAM sorting/indexing and failure handling for both aligners.
# Requires BWA-MEM2, minibwa, samtools and samblaster containers.
php test/tool_test_short_read_aligners.php --conf /path/to/settings.ini

# Existing full-reference BWA-MEM2 regression test and expected BAMs.
# Explicitly uses BWA-MEM2 even if settings.ini selects minibwa.
php test/tool_test_mapping_bwa.php --conf /path/to/settings.ini
```

The two tool tests create temporary, isolated configurations using the installed
container locations/versions and disable NGSD. They do not modify `settings.ini`.
Synthetic-reference outputs go to `test/data_out/tool_test_short_read_aligners/`.
The existing regression test writes to `test/data_out/tool_test_mapping_bwa/`;
copy any earlier comparison results out of that directory before rerunning it,
because the test framework clears its output directory at startup.

The synthetic test establishes expected behavior on known sequences. It is not
a validation of biological equivalence between the aligners. Existing expected
BWA-MEM2 BAMs are retained; they are not used as minibwa truth data. The complete
GRCh38 tool/pipeline regressions and WGS variant-call comparison still need to
be run in the target environment with matched inputs, references and downstream
settings (for example, for `NA12878x3_33`).

To check that integration did not change minibwa mappings, retain the BAMs made
with the original minibwa-only revision, rerun with minibwa explicitly selected,
and compare alignment records. Whole-file checksums can differ because of BAM
headers, command paths, timestamps or compression.

## References

- [megSAP issue #606](https://github.com/imgag/megSAP/issues/606)
- [Pinned minibwa source](https://github.com/lh3/minibwa/tree/18bd00aaa868529c9dc5357a59d767d17d5da44a)
- [Minibwa manual](https://github.com/lh3/minibwa/blob/18bd00aaa868529c9dc5357a59d767d17d5da44a/minibwa.1)
- [Apptainer definition files](https://apptainer.org/docs/user/latest/definition_files.html)
