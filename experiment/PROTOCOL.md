# Experiment protocol (DRAFT v0.1, never frozen: project stopped after the pilot)

> **2026-12-22: stopped.** The pilot showed that calls which change under re-basecalling are mostly wrong calls, and that QUAL already ranks the correct calls that change about as well as the model. The full run was not done. See [`pilot/RESULTS.md`](pilot/RESULTS.md) and the README.

Freeze after the pilot and before the full run. After freezing, changes go in a dated Amendments section.

## Question
For nanopore variant calls made from one basecall, can per-call features predict which calls change when the same molecules are basecalled with another valid model (repeat), or when the genome is re-sequenced on another flowcell (reproduce)?

## Data
ONT open data `giab_2025.01`: HG001–HG007, two flowcells each, Dorado v5.0.0 hac and sup basecalls of the same signal, aligned to GRCh38 (no-alt). Region: chr20 (full run), chr20:30–35 Mb (pilot, HG002 only). Truth: GIAB v4.2.1 benchmark VCF and BED.

## Labels
Clair3 v1.2.0 with the matching ONT model per basecall. For each run A and its comparator B, `rtg vcfeval -b B -c A` restricted to positions with depth ≥ 10 in both: A's PASS calls in tp → 0 (stable), in fp → 1 (changed). Genotype changes count as changes.

## Model and baselines
HistGradientBoosting on the features in `stablecall.features.FEATURES` (seed 20261222). Baselines: −QUAL, −GQ, logistic regression on genome context only (variant type, indel length, homopolymer, tandem repeat, GC).

## Evaluation
Leave-one-genome-out (7 folds). Per held-out genome and pooled: AUROC and AUPRC. Calibration on the pooled held-out predictions.
- **H1:** StableCall's pooled AUPRC exceeds the best baseline's, and it is higher in at least 6 of 7 held-out genomes. Otherwise the result is reported as negative.
- Descriptive: flip rate overall and by variant type and context; error rate against GIAB among flipped vs stable calls.

## Limitations
Model-tier and flowcell perturbations only; hardware and batch-size perturbations are future work. One chromosome. Clair3 only.
