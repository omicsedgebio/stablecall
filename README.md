<h1 align="center">StableCall</h1>

<p align="center"><b>Would this nanopore variant call survive a re-basecall?</b><br/>
A per-variant stability score for Oxford Nanopore data, learned from public reference genomes.</p>

<p align="center">
<img alt="status" src="https://img.shields.io/badge/status-pilot%20in%20progress-b0501c"/>
<img alt="license" src="https://img.shields.io/badge/license-MIT-33568f"/>
<img alt="python" src="https://img.shields.io/badge/python-3.11%2B-33568f"/>
</p>

## In one sentence

Basecall the same nanopore data on a different GPU type or with a different model, and some variant calls come out different; StableCall flags, call by call, which ones are likely to.

## The problem

<p align="center"><img src="docs/img/problem.svg" width="880" alt="The same raw signal, basecalled twice, reads six T bases in one run and five in the other. One run supports a deletion call at this site and the other does not."/></p>

A nanopore sequencer does not read DNA letters directly. It records an electrical signal as each molecule passes through a pore, and a neural network (the **basecaller**, Dorado) turns that signal into letters. A variant caller then compares those letters with the reference genome.

The basecaller does not always give the same answer for the same signal. The letters can shift, most often in runs of one base (TTTTTT) and in repeats, when either of these changes:

- **The GPU type.** Oxford Nanopore states that results are not guaranteed to be identical across GPU architectures, because Dorado uses different optimised code for each ([dorado#1639](https://github.com/nanoporetech/dorado/issues/1639), Oct 2026). An earlier report found only 16% of reads identical between two GPU types, and SNP calls differing by about 10% in difficult regions ([dorado#617](https://github.com/nanoporetech/dorado/issues/617), still open; older Dorado version).
- **The model.** Choosing hac or sup changes the reads, and so does each new model release (v5.0.0, then v5.2.0, v6.0.0 and v6.1.0 between 2024 and 2026). A lab that upgrades has to show its results still hold ([dorado#1053](https://github.com/nanoporetech/dorado/issues/1053) shows the same effect for methylation calls).

What is *not* the problem: re-running on the same GPU with the same settings gives identical reads. An earlier report of run-to-run differences turned out to be read order in the output file ([dorado#1639](https://github.com/nanoporetech/dorado/issues/1639), Nov 2026), and Dorado 2.1.1–2.2.0 fixed several smaller sources of non-determinism. One report still found differences between batch sizes on one GPU type, for 40 low-quality reads.

When enough reads at one site change, the variant call at that site changes too (simplified in the animation above, which shows a single read).

**Why it matters.** A lab that validates a nanopore test needs to state how much a result can move. The caller's quality score (QUAL) says how confident it is *given these reads*. It cannot say whether the call would still be there if the same molecules were basecalled again, and re-basecalling every sample several times to find out is slow and costly.

## What StableCall does

<p align="center"><img src="docs/img/stablecall.svg" width="880" alt="A table of five variant calls. StableCall adds a probability that each call changes on re-basecalling; a deletion in a T run and an insertion in a repeat are marked fragile. Values are invented for illustration."/></p>

You basecall once and call variants as usual. StableCall reads your BAM and VCF and adds, to every call, the probability that it **changes** (appears, disappears or changes genotype) if the same molecules were basecalled again with an equally valid configuration. The aim is to show where to spend confirmation effort: on the fragile calls, not on all of them. Whether the score is good enough for that is what the experiment below tests.

```mermaid
flowchart LR
  A["Your BAM + VCF<br/>one basecall"] --> B["Per-call features<br/>QUAL, GQ, depth, allele fraction,<br/>homopolymer and repeat context,<br/>read-level evidence"]
  B --> C["Stability model<br/>trained on public genomes"]
  C --> D["VCF annotated with<br/>P(call changes)"]
  D --> E["Report: share of fragile calls,<br/>where they are"]
```

## How the model is trained (all public data, run on GitHub Actions)

Oxford Nanopore's open dataset `giab_2025.01` holds seven Genome in a Bottle reference genomes (HG001–HG007), each on two flowcells, with **the same raw signal basecalled twice** (Dorado hac and sup v5.0.0). That gives real, measured labels:

| Comparison | What changes | What it measures |
|---|---|---|
| **repeat** | basecall model, same molecules | would the call survive a re-basecall? |
| **reproduce** | flowcell, same genome | would the call survive a re-run? |
| **truth** | vs GIAB v4.2.1 benchmark | is the call right? (context only) |

Calls are made with Clair3 (v1.2.0, ONT's matching models) and compared with `rtg vcfeval`, which matches variants by haplotype, so the same indel written two ways is not counted as a change. The model is trained leave-one-genome-out and must beat three simpler baselines: the caller's QUAL, its GQ, and a genome-context model (homopolymer, repeat, GC), the kind of information difficulty maps such as GIAB stratifications and StratoMod already capture. If it does not beat them, we will say so.

Pipeline: [`experiment/`](experiment/), workflow [`experiment.yml`](.github/workflows/experiment.yml). Region slices of the public BAMs are read by HTTP range; nothing larger than a few hundred MB is moved per job. Cost: $0 on public-repository runners.

## Status

- [x] Feasibility: same molecules found in both basecalls (339 of 339 shared reads in a 200 kb test region differ in sequence between hac and sup)
- [x] Pipeline: region fetch, Clair3, features, vcfeval labels, leave-one-genome-out evaluation
- [ ] Pilot: HG002, chr20:30–35 Mb
- [ ] Full run: seven genomes, all of chr20; freeze protocol before it
- [ ] `stablecall annotate` command and report
- [ ] Model-version perturbations (v5 vs v6 models) and CPU vs GPU, by re-basecalling raw signal on CPU
- [ ] Preprint, release, Zenodo DOI

## What it is not

- Not a variant caller and not a replacement for validation. It adds a stability estimate to calls you already have.
- v0.1 learns from model-tier changes (hac vs sup) and flowcell replicates. Model-version and GPU-architecture effects are planned, not yet measured.
- Trained on R10.4.1 human data from Dorado v5 basecalls; other chemistries and organisms are out of scope until tested.
- Not for clinical use.

## Development

```bash
python3 -m venv .venv && .venv/bin/pip install -e '.[dev]'
```
```bash
.venv/bin/pytest -q && .venv/bin/ruff check src tests experiment
```

## License

MIT. Data used are public: Oxford Nanopore open data (giab_2025.01), Genome in a Bottle v4.2.1 benchmarks, UCSC hg38.
