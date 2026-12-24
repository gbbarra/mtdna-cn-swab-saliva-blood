# mtDNA copy number in buccal swab, saliva, and blood from public sequencing data

Code and per-run data for the article *"Buccal Swabs Carry More Mitochondrial DNA Than Blood: A Within-Study Comparison of Public Sequencing Data"* (submitted to *Laboratory Medicine*).

Archive DOI: [10.5281/zenodo.25606318](https://doi.org/10.5281/zenodo.25606318) (all versions)

The study has 2 cohorts:

- **Within-study cohort:** 8 exome, targeted, and whole-genome (WGS) studies in which 1 laboratory sequenced at least 2 sample types with the same library strategy and sequencer (55 swab, 12 saliva, and 120 blood samples). It isolates the effect of sample type.
- **Between-study cohort:** 506 short-read WGS samples from 18 studies (657 runs counted from reads). It shows how much mtDNA-CN differs between laboratories.

## What is here

```
data/
  within_study_per_run.csv         within-study cohort: log mtDNA level per run (187 runs, 8 studies)
  between_study_per_run.csv        between-study cohort: counts and mtDNA-CN per run (507 runs: 506 analyzed + 1 technical failure)
  between_study_counted_runs.csv   all 657 runs counted from reads, before the limit of 100 runs per study and sample type
  kpgp_platform.json               sequencer per run of the Korean Personal Genome Project (PRJNA284338)
  wgs_projects_reviewed.json       the 87 studies deposited as WGS that were reviewed
  tables/                          Table 1 and Tables S1, S3-S6 of the article as CSV
  derived/
    exome/run_metadata.csv         archive metadata and sample type of the exome and targeted runs
    exome/chrM_counts.jsonl        reads sampled and chrM reads kept after the NUMT filter, per run
    exome/chr21_positions/         positions of the sampled reads on chr21, per run (.npy), and reads sampled (.n)
    assignments/*.jsonl            WGS: per-run output of assign_reads.py (chrM and chr21 counts before and after
                                   competitive whole-genome assignment)
    autosome_counts.jsonl          WGS: chr21 and autosome read counts (chr1-22 reference, Table S2)
    fastmitocalc/                  fastMitoCalc output per run (Figure 4A)
    method_comparison.csv          read sampling vs counts from the deposited alignments (Figure 4B)
    giab_cn.jsonl                  depth-based mtDNA-CN of the Genome in a Bottle long-read donors
    mt_extra/mt_blood/mt_1000G_full.jsonl   counts from deposited alignments (input to method_comparison.py)
    composicao_detalhada.csv       composition of the reads not assigned to GRCh38, per run (Figure 5A-B)
    sim_bact_best.csv, sim_bact_hits.json   simulated oral-bacteria reads aligned to chrM and chr21 (Figure 5C)
scripts/
  01_read_counting/                stage 1: sample reads from the archive and count chrM and chr21 reads
  02_statistics/                   stage 2: statistics of both cohorts, validation, and the sample-type check
  03_figures/                      Figures 1-5 and Figure S1
run_all.sh                         runs stage 2 and the figures from data/
```

## Quick start (stage 2: statistics and figures)

```sh
pip install -r requirements.txt
./run_all.sh          # writes results/ (logs, CSV and JSON files, figures/)
```

This takes about 1 minute on a laptop and reproduces the numbers, tables, and figures of the article from `data/`. The figures use the Inter font if it is installed; otherwise matplotlib uses its default font.

| Result in the article | Script | Output in `results/` |
|---|---|---|
| Table 1, Figure 2: ratio per study, pooled ratio, prediction interval, leave-one-out, exome/targeted and WGS subsets, uncorrected and on-target normalization | `within_study_meta.py` | `within_study_meta.log`, `within_study_meta.json` |
| Target thresholds of 2, 5, 10, and 20 times the median density | `exome_offtarget.py`, `exome_levels.py` | `within_study_meta_K*.log` |
| Pooled ratio without the 2 studies of hematologic disease; paired ratio in PRJNA375757; leukemic blood in PRJNA604582 | `within_study_secondary.py` | `within_study_secondary.log` |
| Between-study ratios, variance between and within studies, sensitivity analyses (Table S3) | `stats_main.py`, `contrasts_loo.py` | `stats.json`, `contrasts_loo.log` |
| Within-donor ratios in PRJNA523344 | `within_donor.py` | `within_donor.log` |
| Table S2 (per-run data, 657 runs) | `per_run_table.py` | `TableS2_per_run.csv` |
| Agreement with fastMitoCalc (mean ratio, limits of agreement, Spearman) | `fastmitocalc_agreement.py` | `fastmitocalc_agreement.log` |
| Counting error by read depth | `read_depth.py` | `coverage_*.csv` |
| NUMT reads | `numt_counts.py`, `numt_regression.py` | `numt.csv`, `numt_regression.log` |
| Sample-type check: simulation (Table S5) and real batches (Table S6) | `qc_simulation.py`, `qc_real_batches.py` | `qc_sim.csv`, `qc_real_batches.csv` |
| Figure 1, Figure S1 (flow diagrams) | `figure_flows.py` | `figures/Figure1_*.png`, `figures/FigureS1_*.png` |
| Figure 2 (forest plot) | `figure_forest.py` | `figures/Figure2_*.png` |
| Figures 3, 4, 5 | `figures_main.py` | `figures/Figure3.png`, `Figure4.png`, `Figure5.png` |

## Stage 1: counting reads from the archive

### Short-read WGS

mtDNA-CN per run, in copies per diploid nuclear genome, is

    mtDNA-CN = 2 × (N_chrM / 16,569) / (N_chr21 / 40,088,619)

where 40,088,619 is the number of A/C/G/T bases in chr21 (GRCh38, NC_000021.9).

1. **Reference.** Download the GRCh38 primary assembly (`ref/grch38_primary.fa` with `samtools faidx`), NC_012920.1 (rCRS) and NC_000021.9. Build the chrM+chr21 index and the 5 whole-genome indices:
   ```sh
   cat ref/NC_012920.1.fa ref/NC_000021.9.fa > ref/mt_chr21.fa
   python3 -c "import mappy; mappy.Aligner('ref/mt_chr21.fa', preset='sr', fn_idx_out='ref/mt_chr21.mmi')"
   REF_DIR=ref python3 scripts/01_read_counting/build_reference_index.py      # p1.mmi ... p5.mmi
   ```
2. **Read sampling.** For each run, `sample_reads.py RUN.sra OUT.fa N` takes read 1 from N spots spread evenly across the whole run (systematic sampling, not the first N). N = 200,000, or 1,000,000 for the 1000 Genomes low-coverage runs. `sample_reads_parallel.py URL OUT.fa N WORKERS` does the same for very large runs without downloading them. Both need `vdb-dump` from the SRA Toolkit (set `VDB_DUMP` if it is not on PATH).
3. **Assignment.** `REF_DIR=ref python3 scripts/01_read_counting/assign_reads.py JOBS DIR` aligns the sampled reads to chrM+chr21 (mappy, `sr` preset). A read counts if it aligns with MAPQ ≥ 20, the alignment covers ≥ 90% of the read, and the edit distance is ≤ 2%. It is then aligned to the rest of the genome and kept only if no other chromosome gives a better score (competitive assignment, which removes reads from nuclear mitochondrial segments, NUMTs). `JOBS` has one line per run: `RUN STUDY|MATERIAL`. The output is one JSON line per run (`mt`, `chr21`, `mtDNA_cn_genoma`; `idx_mt` and `idx_chr21` are the counts before competitive assignment).
4. **Long-read donors.** `giab_longread_cn.py` computes depth-based mtDNA-CN from the deposited alignments (chrM vs 10 × 1 Mb windows on chr21).
5. **Method comparison.** `method_comparison.py` compares read-sampling values with counts from the deposited alignment. fastMitoCalc (mitoAnalyzer, NIH) was run on regional BAM files. We used a one-line fix to the published `fastMitoCalc.pl`, replacing the undefined variable `$filename` with `$bamfile`: `sed 's/\$filename/$bamfile/g' fastMitoCalc.pl > fastMitoCalc_fixed.pl`.

### Exome and targeted data

mtDNA is not a capture target, so chrM reads are off-target reads. The relative mtDNA level of a run is

    level = ln[(chrM reads + 0.5) / reads sampled for chrM] − ln(off-target chr21 reads / reads sampled for chr21)

1. **chrM candidates.** For each run, read 1 of 4 million spots, in 8 blocks of 500,000 spread across the file, is piped from `vdb-dump -T SEQUENCE -C READ,READ_LEN -f tab` into `exome_chrM_candidates.py OUT.mt.fa`, which writes the reads that align to chrM with the same filters as in WGS.
2. **NUMT filter.** `exome_numt_filter.py` discards the candidates that align equally well or better to a nuclear sequence and writes `chrM_counts.jsonl`.
3. **chr21 positions.** Read 1 of 1 million spots (2 blocks) is piped into `exome_chr21_positions.py OUT.npy`, which saves the position of each read that aligns to chr21.
4. **Off-target reads.** `scripts/02_statistics/exome_offtarget.py K` pools the chr21 positions of each study in 1-kb bins. Bins with a density of at least K times the study median (K = 10), with a 1-kb margin, are taken as targets; chr21 reads outside them are off-target.

Sampling depends on the archive files being unchanged. Rerunning stage 1 should give the same counts for the same N.

## Data dictionary

`data/between_study_per_run.csv` and `data/between_study_counted_runs.csv`

| Column | Meaning |
|---|---|
| Estudo | Study (BioProject accession, or `1000G`) |
| Run | Run accession |
| Material | `swab` (buccal swab), `saliva`, `sangue` (blood) |
| Plataforma | Sequencing platform |
| Metodo | Counting method (read 1 sampling with whole-genome competitive assignment) |
| N_chrM, N_chr21 | Reads assigned to chrM and chr21 |
| mtDNA_copias_por_celula | mtDNA-CN, copies per diploid nuclear genome |
| CN_metodo_antigo | mtDNA-CN before competitive assignment (chrM+chr21 index only) |

Samples with mtDNA-CN outside 5–2000 are excluded in every script (1 technical failure, PRJNA883017 SRR21671999).

`data/within_study_per_run.csv`

| Column | Meaning |
|---|---|
| study | BioProject accession |
| strategy | `Exome`, `Targeted`, `WGS`, or `WGS long-read` |
| type | `swab`, `saliva`, or `blood` |
| y | Natural log of the mtDNA level: relative level (exome and targeted) or mtDNA-CN (WGS). Levels can be compared between sample types within a study, not between studies |
| run | Run accession |

`run_all.sh` rebuilds this table from the counts in `data/derived/` and checks that it matches.

## License

Code: MIT. Data: CC BY 4.0. All sequencing data are public in the Sequence Read Archive, the European Nucleotide Archive, and Genome in a Bottle; accessions are in the data files and in the tables of the article.

## Use of generative AI

The analysis code was written with the help of Claude (Anthropic). The authors reviewed the code and checked that it reproduces the reported results.
