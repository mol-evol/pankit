# Genes associated with a trait

**Genes > Genes associated with a trait** scores every gene family against each value of a column of genome
information (host, say), one value against all the others. It is for the question Scoary (Brynildsrud et
al. 2016) is used for. It reproduces one part of Scoary and replaces the other; its p-values on the backbone
are not Scoary's.

## What is Scoary's and what is not

- **Fisher's exact test** of family against trait, two-sided, with the odds ratio, sensitivity and
  specificity: Scoary's first step. The p-values agree with R's `fisher.test`. This test counts each genome
  as a separate observation.
- **Scoary's pairwise comparisons test** on the tree is not reproduced. It is the slow step of Scoary, and
  its p-value is a bound from the best and worst pairings of genomes, not the p-value of a model.
- **In its place**, when there is a backbone with branch lengths, the trait is treated as one more character
  gained and lost along the tree, and its coupling to each family is tested exactly as two families are in
  *Attraction and avoidance (on the backbone)* (see `coincidence-tests.md`): one likelihood ratio for each
  family, the statistics divided by their inflation, and the false discovery rate over the families tested
  for that value. Families with one and the same pattern are one test.

A family is reported when it passes on the backbone. The exact test's p and q are in the table beside it,
and the notes say how many associations pass the exact test without passing on the backbone.

## How it does

From `tests/trait_genes.rs`:

- On the example, the six families planted as cattle-associated are the six found for cattle, and lead the
  table.
- A trait that follows the tree (about 6 changes on a random tree of 300 genomes) against 388 families that
  have nothing to do with it: the exact test calls 85% of them at p < 0.05, the test on the backbone 1.3%.
  One run.

Time: 145 seconds for four trait values and 7,570 distinct patterns in 1,000 genomes, on two cores. No
timing against Scoary was made: Scoary 1.6.16 did not install on the Python at hand.

## Limits

- Values are compared as present or absent; a numeric trait has to be put into classes first.
- As for pairs of families, the evidence is in the number of times family and trait were gained and lost.
  A trait that changed once or twice on the tree cannot be associated with anything by this test, and
  should not be.
- No comparison yet with Scoary's pairwise comparisons, with Scoary2 or with treeWAS on the same data.

## Reference

Brynildsrud O, Bohlin J, Scheffer L, Eldholm V (2016) Rapid scoring of genes in microbial pan-genome-wide
association studies with Scoary. Genome Biol 17:238.
