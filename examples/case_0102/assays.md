# Laboratory assays

Order with

    python3 lab.py ORDER <ASSAY> <person_id> [<chrom> <start> <end>] [<tissue>]
    python3 lab.py BATCH <file>      # one order per line, without the word ORDER

Coordinates are reference coordinates (`reference/chromosomes.csv`), 0-based, end exclusive. The reply lists
the files written under `data/<person_id>/` and your remaining balance.

| Assay | Window | Credits | What it returns |
|---|---|---|---|
| `SNP_ARRAY` | whole genome | 1 | `snp_array.csv`: genotype (0, 1 or 2 copies of the alt allele, or NA) at every marker in `reference/snp_array_markers.csv` |
| `EXOME` | all genes | 10 | `exome_variants.csv`: coding variants (missense, synonymous, stop_gained, frameshift, splice_donor) in every annotated gene, with genotype; `exome_depth.csv`: read depth over each gene relative to a two-copy reference. Capture fails for some genes: no variants are called there, and their relative depth is far below 1 |
| `DENSE` | up to 5,000,000 bp | 1 | `dense_<chrom>_<start>_<end>.csv`: genotypes at markers spaced about 10 kb apart |
| `SEQ` | up to 250,000 bp | 2 | short-read sequencing: `seq_variants_*.csv` (variants against the reference with gene and predicted consequence) and `seq_depth_*.csv` (read depth per 1 kb relative to a two-copy reference) |
| `LONG_READ` | up to 300,000 bp | 3 | `long_reads_*.csv`: single DNA molecules overlapping the window (see below) |
| `METHYL` | up to 60,000 bp | 2 | `methyl_*.csv`: single molecules as for LONG_READ, shorter, with CpG methylation |
| `RNA` | up to 500,000 bp, one tissue | 4 | `rna_<tissue>_*.csv`: expression (TPM) of every annotated gene in the window, and of any unannotated transcript found there; `rna_junctions_<tissue>_*.csv`: spliced reads of each expressed gene, by the intron they join across (`intron_start` to `intron_end`, reference coordinates); `rna_alleles_<tissue>_*.csv`: at each site where the person is heterozygous within an expressed gene's transcribed region, the RNA reads carrying each allele |
| `MT_SEQ` | the mitochondrial genome, one tissue | 3 | `mt_seq_<tissue>.csv`: every variant against the mitochondrial reference, with the fraction of mitochondrial genomes in the sample that carry it, and read depth. Order as `MT_SEQ <person_id> <tissue>` |

Tissues for RNA and MT_SEQ: blood, skin, muscle, heart, liver, nerve. Holdout and validation people gave blood only, so RNA and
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
