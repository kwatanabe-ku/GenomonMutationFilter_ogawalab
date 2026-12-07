# GenomonMutationFilter

GenomonMutationFilter is a software package for filtering false positive somatic mutations from cancer genome sequencing data.
This version (`v0.4.2`) is modified for use in Ogawa Lab to remove artifacts caused by cruciform/fold-back DNA, homologous regions, near-indel misalignments, and PCR/UMI duplicates, and to output read-level quality metrics.

## Main Changes in v0.4.2

- **`--read_metrics`**: Appends 18 tumor read-level metrics (`MedianBQ`, `MedianMAPQ`, `MedianTLEN`, insert/read/alignment end distances, `F1R2`/`F2R1`, `NM_alt`, `ALF_alt`) after `average_AS-XS` (pair mode adds `_tumor` suffix).
- **`--calc_as_xs`**: Computes mean `AS - XS` for alt tumor reads (reuses existing `AS`/`XS` tags when present; falls back to `bwa mem` only when missing).
- **Unified realignment classification**: `read_metrics`, `cruciform_filter`, and `calc_as_xs` use the realignment (`blat` or `edlib`) per-fragment/mate classification, counting only the first record per `(QNAME, mate)`.
- **`--cruciform_filter`**: Evaluates all alt tumor reads without requiring proper pair, matching the nearer read end (including soft-clip). Default `--cruciform_search_window` remains `100` bp (`500` bp is recommended when inverted-repeat fold-back artifacts with arm spacing >100 bp are present).
- **`--removedup_byumi` / `--removedup_duplex`**: Per-read automatic UMI tag handling (`ZA/ZB` markdup rule and `RX`-only consensus rule).
- **`--realign_algo {blat,edlib}`**, `--skip_realign`, `--only_realign`, `--tmp_dir`, single-BLAT per candidate, and `rapidfuzz`-accelerated cruciform matching.

See `Release.log` for full version history.

## Dependency

- Python (>= 3.11): `pysam`, `scipy`, `edlib`, `rapidfuzz`, `cffi`, `bwapy`
- [blat](http://genome.ucsc.edu/)
- [samtools](http://www.htslib.org/)

## Run

```
usage: mutfilter_0.4.2 realignment [-h] -t TARGET_MUTATION_FILE -1 BAM1 [-2 BAM2]
                                   -o OUTPUT -r REF_GENOME -b BLAT_PATH
                                   [-s score_difference] [-w window_size]
                                   [-d max_depth] [-F exclude_sam_flags] [--header]
                                   [--mapping_quality mapping_quality]
                                   [--base_quality base_quality]
                                   [--mutation_cluster mutation_cluster]
                                   [--removedup_byumi] [--removedup_duplex]
                                   [--removedup_thres removedup_thres]
                                   [--cruciform_filter]
                                   [--cruciform_search_window cruciform_search_window]
                                   [--cruciform_min_matchrate cruciform_min_matchrate]
                                   [--calc_as_xs] [--read_metrics]
                                   [--realign_algo {blat,edlib}]
                                   [--skip_realign] [--only_realign]
                                   [--search_length_indel search_length_indel]
                                   [--tmp_dir tmp_dir] [--debug]
```

Subcommands `indel`, `breakpoint`, and `simplerepeat` are also available (`mutfilter_0.4.2 <subcommand> -h`).
