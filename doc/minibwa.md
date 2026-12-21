# Minibwa integration

megSAP uses minibwa by default for short-read DNA alignment through
`mapping_bwa.php`. BWA-MEM2 remains available by explicit selection. See
[issue #606](https://github.com/imgag/megSAP/issues/606).

## Implementation

- `src/Tools/mapping_bwa.php` selects BWA-MEM2 or minibwa from the
  `short_read_aligner` setting. The wrapper filename and command-line interface
  are retained for existing pipeline callers.
- `src/Install/index_genome.php` uses the same setting to build the corresponding
  reference indexes and retains samtools FASTA indexing, checksums and the
  reference cache.
- Missing or empty `short_read_aligner` settings use minibwa. Unsupported values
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

The `[general]` setting below selects minibwa. Omitting the key or leaving its
value empty also selects minibwa, including in existing configurations.

```ini
short_read_aligner = minibwa
```

When upgrading, ensure the active configuration has the following entry in
`[apptainer-container]` and prepare the minibwa reference indexes before use.

```ini
container_minibwa = r429-20261207
```

To keep using BWA-MEM2, set this explicitly in `[general]` and retain the
BWA-MEM2 container and indexes. The `bwa_mem2_suffix` setting remains supported.

```ini
short_read_aligner = bwa-mem2
```

The selection applies to short-read DNA alignment through `mapping_bwa.php`.
RNA and long-read aligners are unchanged.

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

The comparison requires the same GRCh38 FASTA used for the bwa-mem2
baseline, including masking and contig naming. Minibwa requires two additional
files beside the FASTA:

- `GRCh38.fa.l2b`: encoded reference sequence.
- `GRCh38.fa.mbw`: BWT and sampled suffix array.

Existing bwa-mem2 indexes are not compatible with minibwa. Thus, the selected FASTA must have
the minibwa indexes beside it.

Here is the indexing command:

```bash
php src/Install/index_genome.php \
  -in /path/to/reference/GRCh38.fa \
  -threads 8 \
  --conf /path/to/settings.ini
```

For minibwa indexing, select minibwa explicitly or use the default.
With BWA-MEM2 selected, the same script instead creates BWA-MEM2 indexes. 
The index formats have different filenames and can coexist.
Prepare/mask the FASTA before generating the indexes; if the FASTA changes,
rebuild the indexes. Do not index or remask a reference being used by running jobs.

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

# Full-reference mapping regression with and without duplicate marking.
# Use the repository settings.ini with minibwa for the expected BAMs.
php test/tool_test_mapping_bwa.php
```

The synthetic test uses temporary configurations with NGSD disabled and
writes to `test/data_out/tool_test_short_read_aligners/`. It verifies both
aligners on known sequences. Biological concordance requires separate evaluation.

The full-reference test reads the repository's `settings.ini` and compares its
outputs with the two minibwa BAM baselines in `test/data/`. Save any earlier
results before rerunning it because the framework clears
`test/data_out/tool_test_mapping_bwa/` at startup.

To check that integration did not change minibwa mappings, retain the BAMs made
with the original minibwa-only revision, rerun with minibwa explicitly selected,
and compare alignment records. Whole-file checksums can differ because of BAM
headers, command paths, timestamps or compression.

## References

- [megSAP issue #606](https://github.com/imgag/megSAP/issues/606)
- [Pinned minibwa source](https://github.com/lh3/minibwa/tree/18bd00aaa868529c9dc5357a59d767d17d5da44a)
- [Minibwa manual](https://github.com/lh3/minibwa/blob/18bd00aaa868529c9dc5357a59d767d17d5da44a/minibwa.1)
- [Apptainer definition files](https://apptainer.org/docs/user/latest/definition_files.html)
