# Minibwa integration

megSAP uses minibwa for short-read DNA alignment, MRJD remapping and
BLAT-like queries. The `mapping_bwa.php` entry point retains its name and
arguments for existing callers. Read groups, optional duplicate marking,
sorting and indexing are handled by the wrapper. RNA and long-read mapping
are independent. See [issue #606](https://github.com/imgag/megSAP/issues/606).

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

Set `container_minibwa = r429-20261207` in the active configuration under
`[apptainer-container]`. Install the matching image in `container_folder`.
Existing settings files do not inherit new entries from `settings.ini.default`.
There is no short-read aligner selector.

## Reference preparation

Prepare the intended masked FASTA before indexing. To index the main genome run

```bash
php src/Install/index_genome.php -in /path/to/GRCh38.fa -threads 8
```

Use `-low_mem` for low-memory indexing. Each FASTA needs its own adjacent
`.l2b` and `.mbw` files. Rebuild both if the FASTA changes. Avoid remasking
or reindexing references in use. The viral-load tool indexes its reference
when required. `create_custom_genomes.php` indexes every new masked MRJD FASTA.

For existing MRJD references, run `minibwa index -t 2 GENE_GRCh38.fa` on
each exact masked FASTA in the configured minibwa container. Deploy both
sidecars beside each corresponding file before switching production jobs.
The low-mappability utility uses `minibwa` on PATH or the `MINIBWA` Make variable.

## Alignment

Example paired-end alignment command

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
| `-b MD` | Include MD tags. |
| `-R` | Preserve the read-group metadata assembled by megSAP. |
| `-t` | Set the number of mapping worker threads. |

The wrapper checks that both minibwa indexes are
present, readable and nonempty before removing an existing output BAM.
Genome-build detection recognizes the minibwa `@PG` header using the reference-path search already
used for minimap2.

When a separate configuration is used, `--conf` must be passed to the entry
point. ToolBase propagates it to child tools invoked through `execTool()`.

## Tests and validation

```bash
php test/tool_test_short_read_aligners.php
php test/tool_test_mapping_bwa.php
php test/tool_test_vc_mrjd.php
php test/tool_test_vc_viral_load.php
```

The synthetic mapping test checks both indexing modes, mapping, read groups,
duplicate marking, sorting, indexing and error handling. The full-reference
test compares both BAMs against the tracked minibwa baselines. To test staged
MRJD reference files, set `MEGSAP_TEST_MRJD_DIR` for the MRJD test only.
Review both VCF comparisons and the name-sorted CRAM before replacing fixtures.

## References

- [megSAP issue #606](https://github.com/imgag/megSAP/issues/606)
- [Pinned minibwa source](https://github.com/lh3/minibwa/tree/18bd00aaa868529c9dc5357a59d767d17d5da44a)
- [Minibwa manual](https://github.com/lh3/minibwa/blob/18bd00aaa868529c9dc5357a59d767d17d5da44a/minibwa.1)
- [Apptainer definition files](https://apptainer.org/docs/user/latest/definition_files.html)
