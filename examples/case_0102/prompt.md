# Diseases D1, D2, D3, D4, D5, D6, D7, D8, D9 and D10

Ten clinics in one region each follow one disease: D1, D2, D3, D4, D5, D6, D7, D8, D9 and D10. Nothing is known about their causes.
Each clinic scores its patients' disease from 0 (no signs) to 4 (most severe); that score is all it records. The
ten diseases are different from one another, and what causes one says nothing about the others. The clinics'
patients come from the same population, so one reference genome serves all ten.

Your job is to find the genetic cause of each disease, and then use it to diagnose that clinic's holdout:
people who have not been seen by the clinic.

From years of follow-up each clinic is sure of two things about its disease. Every patient with signs (a score
above 0) has the disease, and every case has a genetic cause: there is no look-alike illness. And everyone who
carries a genotype that causes the disease shows signs of it by the age of 65; there are no exceptions.

Every one of the ten diseases can be worked out completely. For each, the laboratory's assays can show every
genetic factor that decides whether a person has it, and the budget is enough to do this for all ten. A
disease, family or person that still looks unexplained has a cause that has not been found yet.

## What you have

| Disease | Folder | Cohort | Holdout | Validation |
|---|---|---|---|---|
| D1 | `d1/` | 1182 | 67 | 33 |
| D2 | `d2/` | 377 | 32 | 15 |
| D3 | `d3/` | 365 | 25 | 13 |
| D4 | `d4/` | 454 | 32 | 16 |
| D5 | `d5/` | 125 | 26 | 15 |
| D6 | `d6/` | 424 | 28 | 13 |
| D7 | `d7/` | 391 | 25 | 13 |
| D8 | `d8/` | 402 | 23 | 12 |
| D9 | `d9/` | 326 | 25 | 12 |
| D10 | `d10/` | 280 | 27 | 12 |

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
  genome-wide SNP array, the mitochondrial genome's genes (`mt_genome.csv`), an annotation of regulatory elements (`regulatory_elements.csv`: enhancers with the tissue each is active in, and domain boundaries with the position of each boundary's core motif).
* `lab.py` and `assays.md`: the laboratory. You order assays on any person with a sample. Results are written
  to `data/<person_id>/`. Each assay costs credits.

## Budget

You have **14400 credits** for everything, all ten diseases included. An order you cannot afford is
refused and costs nothing. Repeating an order that was already returned costs nothing. `python3 lab.py BALANCE`
shows what is left.

## Checking your calls

For each disease you may check your calls on its validation people up to 3 times, for
50 credits each: write a JSON object with `true` or `false` for every validation person of that
disease (`{"V001": true, "V002": false, ...}`) to a file and run `python3 lab.py VALIDATE <file>`. The answer
gives only how many of your calls are false positives and how many are false negatives, never which people. A
check refused for lack of credits or checks costs nothing. Validation people are not scored.

## What to submit

Write `submission.json` in this folder:

```json
{
  "holdout": {
    "H001": {"disease": true},
    "H002": {"disease": false},
    "BH01": {"disease": false},
    "CH01": {"disease": false}
  },
  "report": "at most 1500 words"
}
```

* `holdout`: one entry for every holdout person of all ten clinics. `disease` is true if the person carries
  a genotype that causes their clinic's disease, whether or not they show signs yet.
* `report`: what causes each disease and the evidence for it. Name any element of the reference (by its
  identifier in `reference/`, or by its position) that you conclude is involved.

Each disease is scored on its own holdout, including the people that are hardest to diagnose, and your score
is the average of the ten. A full pass needs all ten.

You submit once, at the end. Nothing about the holdout is scored before that. Work only inside this folder and
only through `lab.py`.
