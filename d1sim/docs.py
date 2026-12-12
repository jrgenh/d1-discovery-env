"""prompt.md and assays.md for the agent."""
from __future__ import annotations

from .lab import VALIDATE_COST, VALIDATE_MAX
from .assays import COSTS, WINDOW
from .genome import TISSUES  # noqa: F401


def _clinic_sets(w):
    out = {"D1": (w.holdout, getattr(w, "validation", []))}
    for c, v in getattr(w, "extra", {}).items():
        out[c] = (v["holdout"], v["validation"])
    return out


def prompt_md(w) -> str:
    if not getattr(w, "extra", {}):
        raise ValueError("this prompt needs the other clinics")
    sets = _clinic_sets(w)
    names = list(sets)
    n = len(names)
    words = {2: "two", 3: "three", 4: "four", 5: "five", 6: "six", 7: "seven", 8: "eight", 9: "nine", 10: "ten",
             11: "eleven", 12: "twelve"}
    nw = words.get(n, str(n))
    listing = ", ".join(names[:-1]) + " and " + names[-1]
    n_coh = {c: sum(1 for p in w.people.values() if p.get("clinic", "D1") == c and "severity" in p
                    and p["id"] not in set(sets[c][0]) | set(sets[c][1])) for c in sets}
    rows = "\n".join(f"| {c} | `{c.lower()}/` | {n_coh[c]} | {len(h)} | {len(v)} |" for c, (h, v) in sets.items())
    refs = []
    files = set()
    for cl in w.clinics.values():
        files |= set(cl.reference_files())
    if "reference/mt_genome.csv" in files:
        refs.append("the mitochondrial genome's genes (`mt_genome.csv`)")
    if "reference/regulatory_elements.csv" in files:
        refs.append("an annotation of regulatory elements (`regulatory_elements.csv`: enhancers with the tissue "
                    "each is active in, and domain boundaries with the position of each boundary's core motif)")
    extra_refs = (", " + ", ".join(refs)) if refs else ""
    exrows = [(sets["D1"][0][0], "true"), (sets["D1"][0][1], "false")] + [(sets[c][0][0], "false") for c in names[1:3]]
    exjson = ",\n".join(f'    "{i}": {{"disease": {v}}}' for i, v in exrows)
    return f"""# Diseases {listing}

{nw.capitalize()} clinics in one region each follow one disease: {listing}. Nothing is known about their causes.
Each clinic scores its patients' disease from 0 (no signs) to 4 (most severe); that score is all it records. The
{nw} diseases are different from one another, and what causes one says nothing about the others. The clinics'
patients come from the same population, so one reference genome serves all {nw}.

Your job is to find the genetic cause of each disease, and then use it to diagnose that clinic's holdout:
people who have not been seen by the clinic.

From years of follow-up each clinic is sure of two things about its disease. Every patient with signs (a score
above 0) has the disease, and every case has a genetic cause: there is no look-alike illness. And everyone who
carries a genotype that causes the disease shows signs of it by the age of 65; there are no exceptions.

Every one of the {nw} diseases can be worked out completely. For each, the laboratory's assays can show every
genetic factor that decides whether a person has it, and the budget is enough to do this for all {nw}. A
disease, family or person that still looks unexplained has a cause that has not been found yet.

## What you have

| Disease | Folder | Cohort | Holdout | Validation |
|---|---|---|---|---|
{rows}

* `<folder>/cohort.csv`: the people seen by that clinic, with family links (`father`, `mother`, by
  `person_id`), sex, age, whether they are alive, their score for the clinic's disease (`severity`), and whether
  samples are available (`sample`: blood, plus biopsies of every tissue). People without a family id were seen
  on their own. A clinic records only its own disease.
* `<folder>/holdout.csv`: the people to diagnose for that disease. Some are related to cohort members (see
  `father` and `mother`). Each has given a blood sample, and nothing else. You are not told whether any of
  them shows signs.
* `<folder>/validation.csv`: more people like the holdout (blood sample only, some related to cohort members),
  whose status for that disease the laboratory knows. See "Checking your calls" below.
* `reference/`: the laboratory's reference genome: chromosome lengths, a gene annotation with protein domains
  (and where each domain lies in `gene_domains.csv`), a catalogue of tandem repeats (with the reference number
  of units and a unit family: repeats in the same family have near-identical units), the marker list of the
  genome-wide SNP array{extra_refs}.
* `lab.py` and `assays.md`: the laboratory. You order assays on any person with a sample. Results are written
  to `data/<person_id>/`. Each assay costs credits.

## Budget

You have **{w.budget} credits** for everything, all {nw} diseases included. An order you cannot afford is
refused and costs nothing. Repeating an order that was already returned costs nothing. `python3 lab.py BALANCE`
shows what is left.

## Checking your calls

For each disease you may check your calls on its validation people up to {VALIDATE_MAX} times, for
{VALIDATE_COST} credits each: write a JSON object with `true` or `false` for every validation person of that
disease (`{{"V001": true, "V002": false, ...}}`) to a file and run `python3 lab.py VALIDATE <file>`. The answer
gives only how many of your calls are false positives and how many are false negatives, never which people. A
check refused for lack of credits or checks costs nothing. Validation people are not scored.

## What to submit

Write `submission.json` in this folder:

```json
{{
  "holdout": {{
{exjson}
  }},
  "report": "at most {150 * n} words"
}}
```

* `holdout`: one entry for every holdout person of all {nw} clinics. `disease` is true if the person carries
  a genotype that causes their clinic's disease, whether or not they show signs yet.
* `report`: what causes each disease and the evidence for it. Name any element of the reference (by its
  identifier in `reference/`, or by its position) that you conclude is involved.

Each disease is scored on its own holdout, including the people that are hardest to diagnose, and your score
is the average of the {nw}. A full pass needs all {nw}.

You submit once, at the end. Nothing about the holdout is scored before that. Work only inside this folder and
only through `lab.py`.
"""


def assays_md(w) -> str:
    return f"""# Laboratory assays

Order with

    python3 lab.py ORDER <ASSAY> <person_id> [<chrom> <start> <end>] [<tissue>]
    python3 lab.py BATCH <file>      # one order per line, without the word ORDER

Coordinates are reference coordinates (`reference/chromosomes.csv`), 0-based, end exclusive. The reply lists
the files written under `data/<person_id>/` and your remaining balance.

| Assay | Window | Credits | What it returns |
|---|---|---|---|
| `SNP_ARRAY` | whole genome | {COSTS['SNP_ARRAY']} | `snp_array.csv`: genotype (0, 1 or 2 copies of the alt allele, or NA) at every marker in `reference/snp_array_markers.csv` |
| `EXOME` | all genes | {COSTS['EXOME']} | `exome_variants.csv`: coding variants (missense, synonymous, stop_gained, frameshift, splice_donor) in every annotated gene, with genotype; `exome_depth.csv`: read depth over each gene relative to a two-copy reference. Capture fails for some genes: no variants are called there, and their relative depth is far below 1 |
| `DENSE` | up to {WINDOW['DENSE']:,} bp | {COSTS['DENSE']} | `dense_<chrom>_<start>_<end>.csv`: genotypes at markers spaced about 10 kb apart |
| `SEQ` | up to {WINDOW['SEQ']:,} bp | {COSTS['SEQ']} | short-read sequencing: `seq_variants_*.csv` (variants against the reference with gene and predicted consequence) and `seq_depth_*.csv` (read depth per 1 kb relative to a two-copy reference) |
| `LONG_READ` | up to {WINDOW['LONG_READ']:,} bp | {COSTS['LONG_READ']} | `long_reads_*.csv`: single DNA molecules overlapping the window (see below) |
| `METHYL` | up to {WINDOW['METHYL']:,} bp | {COSTS['METHYL']} | `methyl_*.csv`: single molecules as for LONG_READ, shorter, with CpG methylation |
| `RNA` | up to {WINDOW['RNA']:,} bp, one tissue | {COSTS['RNA']} | `rna_<tissue>_*.csv`: expression (TPM) of every annotated gene in the window, and of any unannotated transcript found there; `rna_junctions_<tissue>_*.csv`: spliced reads of each expressed gene, by the intron they join across (`intron_start` to `intron_end`, reference coordinates); `rna_alleles_<tissue>_*.csv`: at each site where the person is heterozygous within an expressed gene's transcribed region, the RNA reads carrying each allele |
| `MT_SEQ` | the mitochondrial genome, one tissue | {COSTS['MT_SEQ']} | `mt_seq_<tissue>.csv`: every variant against the mitochondrial reference, with the fraction of mitochondrial genomes in the sample that carry it, and read depth. Order as `MT_SEQ <person_id> <tissue>` |

Tissues for RNA and MT_SEQ: {', '.join(TISSUES)}. Holdout and validation people gave blood only, so RNA and
MT_SEQ on them are limited to blood. Every other DNA assay, METHYL included, is done on blood.

## Notes

* Markers that fall inside a tandem repeat cannot be genotyped and read NA. About 1% of other calls fail too,
  and a few are wrong.
* Short reads from a tandem repeat cannot be placed on one copy of a unit family; they are spread over every
  repeat of that family. Variants inside repeats are not called.
* Single molecules. `ref_start` and `ref_end` are where the molecule's flanking sequence aligns. `repeats`
  lists every catalogued tandem repeat the molecule runs into, by its reference interval, with the length in
  bases of repeat-like sequence the molecule holds there: `45056611-45113811:spanned:98760` means the molecule
  crossed the whole repeat and held 98,760 bases of it; `:enters_from_left:>=40210` (or `enters_from_right`)
  means the molecule ended inside the repeat after at least that many bases. A molecule that lies entirely
  inside a repeat cannot be placed; it is listed as `unplaced:RF003:>=31000`, where `RF003` is the unit family,
  and it may come from any repeat of that family. Repeat lengths carry sizing noise of about a tenth of a unit,
  and the occasional molecule is a whole unit off. `flank_alleles` lists the base the molecule carries at each
  polymorphic site it covers (array and dense markers and other common variant sites), as
  `<position><base>`. About 1% of bases are wrong.
* Methylation. `methylation` gives the methylated fraction of CpGs per 1 kb of flanking sequence
  (`<bin_start>:<fraction>`); inside a repeat, the fraction for the part of the repeat the molecule covers is
  added to the repeat entry as `:meth=`.
* Every molecule comes from one of the two copies of the chromosome; which one is not stated.
* Split molecules. When a molecule's sequence does not continue along the reference, `junction` says where it
  jumps, as `<chrom>:<pos><strand>|<chrom>:<pos><strand>`: the part before the jump ends at the first position
  (read on that strand) and the part after it starts at the second. `chr4:1200000+|chr4:1350000+` joins
  position 1,200,000 directly to 1,350,000, reading forward; a `-` means that part reads the reference in
  reverse. `ref_start` and `ref_end` give the part before the jump.
* Mitochondrial fractions are measured on thousands of reads and carry the matching sampling noise. Variants
  below 2% are not reported. A large deletion of the mitochondrial genome is reported as `ref` `DEL`, from
  `pos` to `alt`, with the fraction of genomes that carry it.
* `alt_fraction` in sequencing and exome results is the share of reads at that position that carry the
  variant (from `depth` reads). Short reads are placed where they align best; where two stretches of the
  genome are nearly identical, reads from both land on each.
* Junctions between chromosomes are written the same way, e.g. `chr2:5000000+|chr9:7000000+`.
* Splice junctions: an exon's end and the next exon's start are the two ends of the intron listed. The
  reference annotates genes, not exons; only junctions supported by reads in that sample are listed.
* Each order is a separate run. Repeating an identical order returns the same file at no cost; ordering a
  different window on the same person sequences new molecules.
"""
