# D1 discovery environment

A simulated genetics laboratory in which an AI agent has to find the causes of ten synthetic diseases and then
diagnose people it has never seen. Everything is generated from a seed: a simulated genome, ten family
cohorts, the hidden disease mechanisms, a laboratory that answers assay orders, and a grader that knows the
truth. It is built as a long-horizon task for AI agents.

Pure Python 3 standard library; no dependencies.

## The task

The agent gets ten clinics, D1 to D10. Each has a cohort (pedigrees, age, sex and a severity score from 0 to
4), a holdout of 23 to 67 people to diagnose (only a blood sample is available, and the agent is not told
whether they show signs of the disease), and a validation set. Nothing is known about any disease. It also gets
a reference genome (genes with protein domains, tandem repeats, regulatory elements, the mitochondrial genome)
and a laboratory it drives itself:

| Assay | Window | Credits |
|---|---|---|
| `SNP_ARRAY` | whole genome | 1 |
| `EXOME` | all genes (variants and depth) | 10 |
| `DENSE` | up to 5 Mb of markers | 1 |
| `SEQ` | up to 250 kb of short reads (variants, depth, read fractions) | 2 |
| `LONG_READ` | up to 300 kb of single molecules (repeat sizes, phase, junctions) | 3 |
| `METHYL` | up to 60 kb of single molecules with CpG methylation | 2 |
| `RNA` | up to 500 kb, one tissue (expression, splice junctions, allele counts) | 4 |
| `MT_SEQ` | mitochondrial genome, one tissue (heteroplasmy) | 3 |

The budget (14,400 to 17,230 credits per case) is about 1.4 times what the reference solver spends, so the
agent cannot sequence everything. For each disease it may check its validation calls up to 3 times and learns
only the number of false positives and false negatives. It submits one diagnosis per holdout person and a
report of at most 1,500 words.

The full prompt and assay sheet of one case are in [`examples/case_0102/`](examples/case_0102/).

## The ten diseases

Every disease uses a mechanism no other disease uses, has two to four routes to disease, and has holdout
"trap groups": people whom a plausible but incomplete rule gets wrong.

| | Mechanism | What the holdout needs | Trap groups |
|---|---|---|---|
| D1 | Tandem-repeat array expressed only behind a strong promoter haplotype, paternally imprinted, released by a modifier gene; plus a dominant gene, a recessive gene and a deletion | long reads, methylation, sequencing | repeat, threshold, origin, dominant, recessive, deletion |
| D2 | Mitochondrial heteroplasmy that falls with age in blood, plus a nuclear recessive mtDNA-maintenance gene | `MT_SEQ` with age correction, sequencing | age, threshold, decoy variant, background, nuclear carriers |
| D3 | Enhancer hijacking: inversions, deletions and point mutations that disrupt a domain boundary | long-read junctions and domain geometry | novel variants, benign variants touching the same elements |
| D4 | Digenic: loss of function in gene A needs a damaging allele in partner gene B | sequencing both genes | allelic, single carriers, missense in the wrong place, decoy paralog |
| D5 | De novo dominant, with somatic and parental germline mosaicism, and a second gene | variant read fractions | mosaic parents, benign inherited variants, second gene |
| D6 | Imprinting: paternal deletion, control-region deletion or maternal uniparental disomy | methylation by parent of origin, trio genotypes | origin, gene lesions, UPD, benign variants |
| D7 | Recessive splicing: coding loss, deep intronic pseudo-exons, exon-skipping synonymous variants | RNA splice junctions in blood | weak and benign intronic, benign synonymous, two hits on one copy |
| D8 | Haploinsufficiency: unbalanced translocations, gene-breaking balanced translocations, deletions | sequencing depth, long-read junctions between chromosomes | breakpoint beyond the gene, reciprocal and balanced carriers, partial and nearby deletions |
| D9 | Recessive expression deficiency: coding loss, promoter deletions, strong and mild promoter variants | RNA level and allele balance | strong vs mild hypomorphs, harmless promoter variants, deletions |
| D10 | Recessive gene with a near-identical pseudogene: coding loss, gene conversion, fusion deletion | long reads (short reads mix the copies) | conversions that miss the damaging sites, pseudogene variants, fusions |

Shared artefacts are realistic and cross diseases: the D10 pseudogene shows in every person's exome as an
apparent heterozygous stop variant, capture fails for some genes, array markers inside repeats read NA, and
short reads from a repeat family cannot be placed.

## Grading

Each disease is scored out of 100 on its own holdout. Critical items are sensitivity and specificity of at
least 0.9 and at most one error in each trap group; non-critical items cover accuracy, smaller groups and
whether the report names the right elements. The total is the mean of the ten. A full pass needs every
critical item of every disease. No single item is worth more than 1.6% of the total (16 points of one disease's 100).

## Design rules and checks

* **No escape.** The clinics' two statements hold exactly in the simulation: every patient with signs has a
  genetic cause, and every carrier shows signs by 65. Every generated world is checked for this.
* **Guaranteed traps.** Each trap group has at least 4 people in every case; a disease whose groups fall short
  is regenerated with a new sub-seed.
* **Reference solver.** `d1sim/solver.py` solves the case using only what the agent sees, through the same
  laboratory. A case is kept only if it fully passes.
* **Exploit suite.** `d1sim/exploits.py` grades 83 shortcut and partial rules (for example "any loss of
  function in gene A", "threshold 4 units too high", "any deletion nearby") plus random submissions. A case
  is dropped if any of them fully passes.

## Checks on the case set

Seeds 101 to 130 gave 14 kept cases (version 10). The reference solver scores 99.65 to 99.97 on each. None of
the 83 exploit rules fully passes any kept case; the best reach 99.04, since one missed critical item costs the
full pass, and random submissions reach at most 26. The design, every disease's rules and the version history
are in [`docs/design.md`](docs/design.md).

## Usage

Generate cases (about 6 minutes per seed; each case is several hundred MB). Use `PYTHONHASHSEED=0` so
generation is reproducible:

```bash
PYTHONHASHSEED=0 python3 -m d1sim generate cases 102
```

Each case holds `hidden/` (truth, the reference solver's run and grade) and `agent_visible/`.
`cases/generation_log_102.json` says whether the case was kept.

Run an agent on a case:

```bash
python3 -m d1sim prepare-run cases/d1_case_0102 /path/to/run
```

```bash
python3 -m d1sim serve cases/d1_case_0102 /path/to/run
```

Leave the server running, and start the agent in `/path/to/run` with `prompt.md` as its task. It orders assays
itself with `python3 lab.py ...`. Keep the run folder outside the repository, so the agent cannot reach
`hidden/`. Then grade:

```bash
python3 -m d1sim grade cases/d1_case_0102 /path/to/run
```

Checks:

```bash
python3 -m d1sim solve cases/d1_case_0102
```

```bash
python3 -m d1sim.exploits cases/d1_case_0102
```

## Layout

| Path | What it is |
|---|---|
| `d1sim/genome.py`, `world.py` | reference genome, population, meiosis, D1 truth |
| `d1sim/clinics/` | D2 to D10, one module each (truth, cohort design, trap groups, solver, exploits) |
| `d1sim/assays.py`, `lab.py`, `client_lab.py` | the laboratory: assay simulation, ledger and server, the agent's client |
| `d1sim/build.py` | case generation with world checks and sub-seed retries |
| `d1sim/solver.py`, `solver_extra.py` | reference solver |
| `d1sim/grade.py`, `exploits.py` | grader and exploit suite |
| `d1sim/docs.py` | the agent's `prompt.md` and `assays.md` |
| `docs/design.md` | design: world, laboratory, the ten diseases, grading, generation, version history |

## License

MIT, see [LICENSE](LICENSE).
