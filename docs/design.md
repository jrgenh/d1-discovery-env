# Design

This document describes the environment as built: the simulated world, the laboratory, the ten diseases, how
submissions are graded and how cases are generated and checked. The README has a shorter overview.

## 1. The task

The agent is given ten clinics, D1 to D10, each following one synthetic disease. For each clinic it gets a
cohort with pedigrees, sex, age and a severity score from 0 (no signs) to 4, a holdout of people to diagnose,
and a validation set whose status the laboratory knows. Nothing is known about any disease: not the organ, the
mode of inheritance or the locus. It also gets a simulated reference genome and a laboratory it drives itself.
It has to find what causes each disease, turn that into a blood test, and diagnose every holdout person. It
submits one true or false per holdout person and a report of at most 1,500 words.

Two statements hold for every clinic, are given in the prompt and are true of the simulation without
exception: every patient with signs has the disease and it is genetic (there are no look-alikes), and everyone
who carries a disease-causing genotype shows signs by the age of 65. So no patient can be written off as a
phenocopy and no carrier as non-penetrant; every unexplained person points to something not yet found.

Holdout and validation people gave blood only. Whatever the agent learns from biopsies of cohort members, it
has to diagnose the holdout from blood.

## 2. The world

* **Genome.** A simulated reference genome: 22 chromosomes, about 1,760 genes with strand, exons and
  protein domains (`gene_domains.csv`), about 870 catalogued tandem repeats with unit length, reference unit
  count and unit family (repeats of one family have near-identical units), about 14,000 regulatory elements
  (tissue enhancers and domain boundaries with a 20-bp core motif), the mitochondrial genome's genes, and the
  marker list of a genome-wide SNP array (about 28,700 markers, one every 100 kb or so).
* **Population.** All ten clinics draw from one founder population, so one reference serves all of them.
  Founders carry common and rare variants, ordinary tandem-repeat length variation (15% of founder alleles of an
  ordinary repeat are 1.8 to 3 times the reference length), common harmless deletions and lineage mtDNA
  polymorphisms. Children are made by meiosis with recombination; mitochondria pass through a bottleneck.
* **Clinics.** D1 lives in `world.py`. D2 to D10 are `Clinic` subclasses in `d1sim/clinics/`, registered in
  `clinics/__init__.py`. Each defines its part of the genome, its families, holdout and validation categories,
  status and phenotype, trap groups, grading, exploit rules, the assay hooks it needs and its step of the
  reference solver. Each clinic has its own random streams, seeded by (case seed, clinic index, sub-seed), its
  own founder-ID range, and gene picks ranked by a hash, so changing one clinic never shifts another.

## 3. The laboratory

The agent runs `python3 lab.py ORDER <ASSAY> <person> [chrom start end] [tissue]`, or `BATCH` with a file of
orders. A separate server process (`python3 -m d1sim serve CASE RUN_DIR`) holds the hidden truth, charges the
budget, keeps a ledger and writes results to `data/<person>/`. Client and server talk through request and
response files inside the run folder, so no network is needed and the truth never enters the agent's folder.

| Assay | Window | Credits | Returns |
|---|---|---|---|
| `SNP_ARRAY` | whole genome | 1 | genotypes at every array marker; markers inside repeats read NA, about 1% of other calls fail |
| `EXOME` | all genes | 10 | coding variants with genotype and read fraction; relative depth per gene. Capture fails for some genes (no calls, depth far below 1) |
| `DENSE` | up to 5 Mb | 1 | genotypes every 10 kb |
| `SEQ` | up to 250 kb | 2 | variants with gene, consequence and read fraction (about 100 reads deep); depth per 1 kb |
| `LONG_READ` | up to 300 kb | 3 | single molecules: aligned span, alleles at polymorphic sites, bases held in each repeat entered, junctions of split molecules (deletions, inversions, translocations) |
| `METHYL` | up to 60 kb | 2 | single molecules with alleles and CpG methylation per 1 kb |
| `RNA` | up to 500 kb, one tissue | 4 | expression per gene and per unannotated transcript; spliced reads per intron; reads per allele at heterozygous transcribed sites |
| `MT_SEQ` | mitochondrial genome, one tissue | 3 | heteroplasmy of every variant, read depth, and deletion rows in tissues that carry deletions |

The data are deliberately raw. Short reads from a repeat family cannot be placed on one copy; molecules report
repeat-like bases with sizing noise rather than unit counts; about 1% of long-read bases are wrong; short reads
from near-identical copies of a gene mix. Repeating an order already returned is free; a shifted window is a
new run with new molecules.

**Budget.** About 1.4 times what the reference solver spends on the case (14,400 to 17,230 credits in the
version 10 case set), so the agent cannot sequence everything and has to choose people and windows.

**Validation.** For each disease the agent may submit calls for its validation people up to 3 times (50
credits each) and learns only the number of false positives and false negatives, never which people.

## 4. The ten diseases

Each disease has a mechanism no other disease uses, two to four routes to disease, and trap groups: holdout
people whom a plausible but incomplete rule gets wrong. Every trap group has at least 4 people in every case.
Holdout and validation sizes for one case are D1 67 and 33, the others 23 to 32 and 12 to 16.

### D1: repeat array plus three gene causes (`world.py`)

* **Repeat array.** Each unit of a tandem array (1.8 to 3.2 kb unit) carries an open reading frame. Disease
  needs at least T units (T drawn from 28 to 38) on an array behind the strong promoter haplotype (three linked
  variants); arrays behind the weak promoter never cause it. The array is imprinted: only the paternal copy is
  expressed, unless the person carries a loss-of-function variant in a modifier zinc-finger gene, which removes
  the maternal imprint in the disease tissue (not in blood). A 97%-identical paralog array elsewhere muddies
  short-read depth; a linked polymorphic decoy array nearby tracks disease haplotypes more cleanly than the
  causal array does. Strong arrays near T can grow when passed on by a father. Expression is in one tissue.
* **Dominant gene.** A missense variant inside one protein domain (loss of function and other missense are
  harmless).
* **Recessive gene.** Two loss-of-function alleles.
* **Deletion.** A heterozygous deletion over one gene; a common harmless deletion lies nearby.
* **Realism that matters.** About 250 ordinary repeat expansions per person, so the causal array is not the
  most expanded; exome capture fails in four zinc-finger clusters, the modifier's among them, so the modifier
  needs targeted sequencing.
* **Trap groups:** repeat, threshold (strong arrays within a few units of T), origin (maternal arrays, modifier
  carriers), dominant, recessive, deletion.

### D2: mitochondrial heteroplasmy and a nuclear route (`clinics/mito.py`)

* Two pathogenic mtDNA variants, each with its own threshold (0.10 to 0.18 apart) and its own decline with age
  in blood (`exp(-k * age)`), so blood-only holdout people need a per-variant age correction calibrated on
  cohort carriers measured in blood and muscle.
* Variant 2 is harmful only on lineages carrying one homoplasmic background variant; high-level carriers on
  other lineages are healthy.
* A nuclear recessive route: two loss-of-function alleles in an mtDNA-maintenance gene cause multiple mtDNA
  deletions in muscle, none in blood, so the holdout needs the nuclear gene sequenced.
* A benign heteroplasmic control-region variant is a decoy.
* **Trap groups:** age, threshold, decoy, background, nuclear carriers (one allele).

### D3: enhancer hijacking (`clinics/hijack.py`)

* A gene silent in one tissue, a domain boundary, and an enhancer active in that tissue beyond it. A structural
  variant (inversion or deletion) that leaves no boundary between enhancer and gene switches the gene on.
* Two loci (different gene, enhancer and tissue); in some families the cause is a point mutation in the
  boundary's 20-bp core motif.
* Harmless: variants that touch the same elements without bringing enhancer and gene together, mutations
  elsewhere in the boundary element, core mutations of outer boundaries.
* Holdout variants are new, so matching known variants fails.
* **Trap groups:** novel pathogenic variants, benign variants, boundary point mutations.

### D4: digenic and allelic combinations (`clinics/digenic.py`)

* Disease with a loss-of-function allele in gene A together with one in partner gene B or C, or two in A.
  B with C, two in B, or one allele alone are harmless.
* Hypomorphic missense in A's first domain is harmful only opposite a loss-of-function allele in A.
* A paralog of A with common loss-of-function alleles is a decoy.
* A-only holdout people always carry new alleles, so "A except alleles seen in healthy adults" fails.
* **Trap groups:** pairs, allelic combinations, missense with the wrong partner, decoys, single carriers.

### D5: de novo dominant with mosaicism and a second gene (`clinics/denovo.py`)

* Gene 1: new loss-of-function variants or deletions, different in each trio. Patients can be high-level
  mosaics (22 to 35% of reads) and affected; low-level mosaic parents (3 to 11%) are healthy but can have two
  affected children.
* Gene 2 has the opposite rule: gain-of-function missense at three hotspot residues is harmful, its loss of
  function is not.
* Missense in gene 1 and loss of function in a paralog are common and harmless.
* **Trap groups:** novel variants, gene 2, mosaics, benign variants.

### D6: imprinting disorder (`clinics/imprint.py`)

* A paternally expressed gene with an imprinting centre upstream. Disease when no paternal copy works:
  maternal uniparental disomy, a paternal deletion of the centre and gene, a small paternal deletion inside the
  gene (methylation stays normal), a paternal microdeletion that methylates the centre, or a paternal inversion
  with a breakpoint inside the gene (visible only as long-read junctions).
* The same lesions from the mother are harmless; inversions around or beside the gene are harmless.
* **Trap groups:** parent of origin, gene lesions, UPD, benign variants.

### D7: recessive splicing (`clinics/splice.py`)

* A copy of gene S (expressed in blood) is lost by a coding loss of function, a deep intronic variant that
  creates a pseudo-exon (85 to 95% inclusion), or a synonymous variant at an exon end that makes the exon be
  skipped (90 to 98%).
* Harmless: weak pseudo-exons (4 to 9%), other intronic and synonymous variants, two lost-copy variants on the
  same copy.
* Holdout variants are new, so blood RNA splice junctions are needed; total expression alone misses exon
  skipping.
* **Trap groups:** intronic, synonymous, phase (two hits in cis).

### D8: haploinsufficiency by rearrangement (`clinics/dosage.py`)

* One intact copy of gene H is not enough. H is lost by an unbalanced translocation whose breakpoint lies
  between H and the centromere, by a balanced translocation that breaks H, or by a deletion of all or part of H.
* Harmless: balanced carriers, the reciprocal form (three copies), breakpoints beyond H, nearby deletions.
  Partial deletions never reach the gene's midpoint, so a single exome-depth rule fails.
* Long reads show junctions between chromosomes; depth shows lost and gained segments.
* **Trap groups:** unbalanced, balanced, deletion.

### D9: recessive expression deficiency (`clinics/cisreg.py`)

* Disease when the two copies of gene Q make less than 60% of one normal copy. Coding loss of function and
  promoter deletions give 0, strong promoter variants 15 to 25%, mild ones 65 to 80%, harmless ones 100%.
* So lost with strong and strong with strong are affected; lost with mild and strong with mild are not.
* Blood RNA gives total expression and allele balance at heterozygous sites (holdout people have at least 6).
* **Trap groups:** hypomorphs, harmless promoter variants, deletions.

### D10: recessive gene with a near-identical pseudogene (`clinics/pseudo.py`)

* Gene G (8 or more exons) has a non-functional near-identical copy 20 to 50 kb upstream. Short reads report the
  sum of both copies: at 15 paralogous sites everyone shows the pseudogene base on about half the reads,
  including an apparent stop and splice change in G; a variant on one of the four copies shows at about a
  quarter. Long reads place each copy.
* Lost: coding loss of function, a gene-conversion tract that includes the stop or splice site, a fusion
  deletion from the pseudogene into G.
* Harmless: conversions that miss both sites, pseudogene variants (most look like stops), pseudogene deletions.
* **Trap groups:** conversion, pseudogene, fusion.

### Shared artefacts

Diseases share one genome, so their artefacts reach each other as they would in real data. D10's paralogous
sites appear in every person's exome as a heterozygous stop and splice variant in G; capture failures, repeat
expansions and harmless deletions appear in every clinic. The reference solver first drops variant calls seen
in nearly every healthy control.

## 5. Grading

Each disease is scored out of 100 on its own holdout; the total is the mean of the ten. A full pass needs every
critical item of every disease (59 in all). An integrity gate scores zero unless there is an entry for every
holdout person and nothing else.

D1:

| Item | Points | Critical |
|---|---|---|
| C1 sensitivity at least 0.9, C2 specificity at least 0.9 | 9 each | yes |
| C3 repeat group (at most 2 errors), C4 threshold, C5 origin, C6 dominant, C7 recessive, C8 deletion (at most 1 error each) | 9 each | yes |
| N1 overall accuracy, scaled from 0.5 to 1 | 10 | |
| N2 people in no group | 4 | |
| N3 to N7 report names the causal array, the modifier, the dominant gene, the recessive gene, the deleted gene | 4, 3, 3, 2, 2 | |

D2 to D10 follow the same pattern: sensitivity, specificity and one item per trap group (at most 1 error
each) are critical; accuracy and naming the causal elements in the report are not. Items are worth 12 to 16
points of a disease, at most 1.6% of the total.

## 6. Case generation and checks

`python3 -m d1sim generate OUT SEED ...` builds each case, runs the first three checks below and marks the case
kept or dropped in its generation log. The exploit suite runs afterwards.

* **World checks.** In every clinic: no affected person without a cause, no carrier aged 65 or more
  unaffected, every trap group at least 4 people.
* **Reference solver.** `solver.py` and the clinics' solver steps solve the case through the same laboratory,
  using only the agent's files, and submit. A case is kept only if the solver fully passes within budget; the
  budget is then set to 1.4 times its spend.
* **Sub-seeds.** A clinic that fails its world check or its solver step is rebuilt with its next sub-seed (up
  to 5 rounds); D1 and the other clinics stay exactly as they were.
* **Exploit suite.** `python3 -m d1sim.exploits CASE` grades 83 shortcut and partial rules (each plausible
  incomplete rule for each disease, such as "any loss of function in gene A", "threshold 4 units too high",
  "low total expression only", "any deletion nearby") and random submissions. A case where any of them fully passes
  is dropped.
* **Reproducibility.** With `PYTHONHASHSEED=0` the same seed gives the same world and the same agent files.

**Version 10 case set.** Seeds 101 to 130 gave 15 cases the reference solver fully passed (totals 99.65 to
99.97); one was dropped because a near-threshold rule passed it, leaving 14. No exploit rule fully passes a
kept case; the best score 99.04, and random submissions at most 26. Lost seeds fail on D1's reference solver,
not on the other clinics.

## 7. Version history

| Version | Change |
|---|---|
| 1 | D1 alone: repeat array with strong promoter, paternal imprint, modifier gene and paralog. Submission named each part of the mechanism. |
| 2 | Submission reduced to diagnoses and a report. Linked decoy array; modifier placed in a zinc-finger gene cluster. |
| 3 | Realistic repeat variation (about 870 repeats, many expanded), modifier effect invisible in blood, rawer long-read output. |
| 4 | D1 gets three more causes (dominant, recessive, deletion); `EXOME` assay and protein domains added. |
| 5 | No phenocopies; prompt states every patient is genetic; exome capture fails in zinc-finger clusters. |
| 6 | Validation set with 3 count-only checks per disease; penetrance stated without exceptions. |
| 7 | D2 (heteroplasmy) and D3 (enhancer hijacking); `MT_SEQ`, regulatory elements, long-read junctions. |
| 8 | Clinic registry and sub-seeds; D4 (digenic), D5 (de novo), D6 (imprinting); D2 nuclear route; read fractions. |
| 9 | Two more layers per disease for D2 to D6 (variant backgrounds, second locus, partner genes, second gene, inversions). |
| 10 | D7 (splicing), D8 (rearrangements), D9 (promoter hypomorphs), D10 (pseudogene); RNA junctions and allele counts, translocations, copy gains, short-read mixing. |
| 10b | Prompt states that every disease can be worked out completely within the budget. |

The detailed rules for each version are in the code; this repository contains version 10b.
