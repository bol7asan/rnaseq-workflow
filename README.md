## RNA-Seq Workflow

Snakemake workflow for bulk RNA-seq: FastQC, two-pass STAR, duplicate marking,
featureCounts, a joined count table, CPM-normalised bigWigs and a UCSC track
hub.

### Setup

Needs snakemake (>=8), pandas and conda. Environments are built from
`workflow/envs/` on the first run.

- FASTQ files go in `data/`, named `<sample>_R1.fastq.gz` (and `_R2` for
  paired-end; paired-end is detected from that file).
- A STAR index, the GTF and the ENCODE blacklist go in `resources/`.
- Edit `config/config.yaml`.

### Running

```
snakemake -s workflow/Snakefile --cores 8 --use-conda -n
snakemake -s workflow/Snakefile --cores 8 --use-conda
```

Output goes to `pre-analysis/`. The count matrix for downstream work is
`pre-analysis/count-tables/raw_counts.tab`; featureCounts runs with `-s 2`
(reverse stranded), so check that against your library prep.

### Testing

`.test/` holds a two sample set of empty FASTQs, enough for a dry run to check
the DAG. CI runs it on every push.

```
snakemake -s workflow/Snakefile --directory .test --configfile .test/config.yaml --cores 1 -n
```
