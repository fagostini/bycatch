# bycatch output

What `scan` and `run` write. Usage is in [README.md](README.md), the method in
[METHOD.md](METHOD.md).

## `scan` report

TSV on stdout. One row per organism, in index order, then one per group (note `group`),
then `shared`, `weak`, `conflict`, `adapter`, `low_complexity` and `unmatched`. The host's
group (note `group,host_group`) is "host or a close relative": it does not count as
contamination. The EM estimate splits `conflict` reads among organisms only.

| Column | Meaning |
|---|---|
| `category` | organism name or special category |
| `reads` | sampled fragments assigned |
| `percent` | of sampled fragments |
| `marker_hits` | marker k-mer hits, counted over all sampled fragments |
| `distinct_markers` | different markers hit |
| `index_markers` | unique markers of the organism in the index |
| `diversity` | see [METHOD.md](METHOD.md#4-distinct-markers-and-the-low_diversity-flag) |
| `note` | `host`, `group`, `host_group` and/or `low_diversity` (never set when the sample has `# skewed_coverage`) |
| `ci95_low`, `ci95_high` | 95 % Wilson score interval of `percent` (all rows) |
| `em_percent` | `percent` after the [EM step](METHOD.md#5-adapters-duplicates-and-the-em-step) (organisms; on group rows it equals `percent`, as EM does not move reads to groups) |
| `marker_density` | marker hits per minimizer in the organism's assigned fragments, divided by its unique fraction (what reads copied from its reference would give): about 1 for reads of the reference, lower for a diverged strain or relative (organisms with ≥ 20 such hits) |
| `identity_est` | `marker_density`^(1/27), with density capped at 1: a rough per-base identity. Sequencing errors lower it too, so compare samples rather than read it as an ANI |

The interval covers sampling noise only (`--every N`), not classification bias such as
genome reads lost to `shared`. With 0 reads its upper end, about 3/n, is the most an
organism can be present at: "phix < 0.003 %" rather than a bare 0.

Trailing lines:

- `# total_fragments`: reads (or pairs) in the file, or read so far if the scan stopped early;
- `# stopped_at_max_reads`: only when `--max-reads` ended the scan before the end of the file;
- `# stopped_at_precision`: only when `--precision` ended the scan;
- `# sampled_fragments`: reads (or pairs) classified;
- `# duplicate_design_effect`: D, see [METHOD.md](METHOD.md#5-adapters-duplicates-and-the-em-step);
- `# absent_below_percent`: the upper end of the 95 % interval for 0 fragments. An organism
  with none is below this share; it is the smallest level a zero rules out, set by the
  number of fragments sampled and D;
- `# em_marker_error`: the ε used by the EM step;
- `# skewed_coverage`: only when the organism with the most fragments has a diversity below
  0.25 (RNA-seq, amplicons); its diversity. No row then gets `low_diversity`, see
  [METHOD.md](METHOD.md#4-distinct-markers-and-the-low_diversity-flag);
- `# contamination_percent`: only with `--host`; non-host assigned fragments divided by
  sampled fragments. The special categories are not counted as contamination;
- `# contamination_ci95`: only with `--host`; its 95 % Wilson interval, low and high;
- `# em_contamination_percent`: only with `--host`; the same from `em_percent`.

## Per-read output (`--reads`)

One line per classified fragment:
`read_id  category  unique_hits  shared_hits  minimizers  sequence`.
`unique_hits` lists the organisms hit, such as `fish:14,mouse:1`. The sequence is the R1 sequence.
Useful to check odd calls, for example by BLAST.

`--depleted-out PREFIX` writes every fragment not assigned to the host or its group, as
gzipped FASTQ with the original ids and qualities, in input order: organisms, groups,
`shared`, `weak`, `conflict`, `adapter`, `low_complexity` and `unmatched` reads are all
kept, so a host read that hits only `shared` k-mers stays in. It needs FASTQ input,
`--host` and `--every 1`. Compression (gzip level 1) runs on one thread per file next to
classification.

`--unmatched-out FILE` writes `--unmatched-n` fragments drawn at random from all
`unmatched` ones (reservoir sampling with a fixed seed, so the same input gives the same
file). Ids are cut at the first space; pairs are written as `id/1` and `id/2`. BLAST them,
or run sylph against GTDB, to find organisms missing from the index.

## `run` flags

The flags compare each sample with the rest of the run:

| Flag | Rule | Reading |
|---|---|---|
| `background` | organism detected (≥ 2 reads) in ≥ 80 % of ≥ 5 samples, and this sample ≤ 3 × the run median | in nearly every sample at a similar level: reagent or kit contamination, or sequence missing from the host assembly, not this sample's own |
| `elevated` | ≥ 5 reads and the lower CI bound > 10 × the run median | well above the rest of the run: most likely contamination of this sample |
| `index_hopping:<sample>` | another sample on the same lane has ≥ 1 % of this organism, and this sample ≤ 2 % of that | could be reads moved from that sample by index hopping (patterned flow cells; mostly with combinatorial, not unique dual, indexes) |

A sample's own host reads hopping into other samples are not checked: there is one `--host`
for the whole run. If a sample fails (missing file, R1/R2 mismatch), the others are still
written and `run` exits with an error naming it. If every sample fails, nothing is
written and the error names them all.

## MultiQC

MultiQC finds the `*_mqc.tsv` files when it is run on the folder holding them
(`multiqc run_folder/`; checked with MultiQC 1.35). The report gets:

| Section | From | Content |
|---|---|---|
| General Statistics | `_bycatch_stats_mqc.tsv` | Contam %, its CI upper end, Unmatched %, Adapter %, 3 decimals |
| bycatch: all fragments | `_bycatch_mqc.tsv` | stacked bars per sample, in percent: organisms (host included) and special categories |
| bycatch: contaminants | `_bycatch_contaminants_mqc.tsv` | non-host organisms and groups ("(group)"), in % of sampled fragments, so traces show next to a host at ~90 % |
| bycatch: flags | `_bycatch_flags_mqc.tsv` (`run` only) | the `elevated` and `index_hopping` rows; `background` organisms are named in the section text, as one row per sample would bury the rest |

In both bar graphs the columns are sorted by abundance (mean % over the samples). The 19
most abundant get their own colour from the Tableau 20 palette (each hue dark, then
light), and the rest are summed into one column in Tableau's dark grey, so no colour
stands for two things. In "all fragments" the host and the special categories are ranked
together with the organisms; in "contaminants" only the non-host organisms are. On the
benchmark run of [PERFORMANCE.md](PERFORMANCE.md) with the 23-genome `all23c` index this pools 9 columns in "all fragments" ("other (9)") and 2 in
"contaminants" ("other organisms (2)").

`scan --mqc` writes the first three for one sample; files from several scans with distinct
`--name`s combine into one report.
