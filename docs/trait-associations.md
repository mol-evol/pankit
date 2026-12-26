# Genes associated with a trait

**Genes > Genes associated with a trait** scores every gene family against each value of a column of genome
information (host, say), one value against all the others. It is for the question Scoary (Brynildsrud et
al. 2016) is used for. It reproduces one part of Scoary and replaces the other; its p-values on the backbone
are not Scoary's.

## What is Scoary's and what is not

- **Fisher's exact test** of family against trait, two-sided, with the odds ratio, sensitivity and
  specificity: Scoary's first step. The p-values agree with R's `fisher.test`. This test counts each genome
  as a separate observation.
- **Scoary's pairwise comparisons test** on the tree is reproduced too (below). Its p-values are a bound
  from the best and worst pairings of genomes, not the p-value of a model.
- **Beside it**, when there is a backbone with branch lengths, the trait is treated as one more character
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

## treeWAS's three scores

With a backbone, the table also carries the three scores of treeWAS (Collins & Didelot 2018): terminal,
simultaneous and subsequent, each with the share of simulated families that score as high, and whether the
family passes treeWAS's own threshold (the upper tail of the simulated scores at 0.01, corrected for the
number of families and the three scores). Family and trait are reconstructed at the nodes by parsimony. Ten
families are simulated for each real one, with the real families' numbers of changes, placed on branches in
proportion to their lengths.

**They were written from the paper and have not been checked against the treeWAS program**, which could not
be installed where this was written. The score formulas are checked on a worked example of four genomes.
The points most in need of checking against the program: the state at the root of a simulated family, and
whether simulated families are reconstructed from their tips (as here) or keep their simulated states.

## Scoary's pairwise comparisons and pyseer's two models

With a backbone, the table also has, for every family:

- **Scoary's pairwise comparisons**: the greatest number of pairs of genomes that differ in both family
  and trait and share no branch, how many of them can support and how many oppose the association, and
  the best and worst p-values. Written from the description of the test. On a simulated pangenome of 300
  genomes and 720 families the number of pairs is Scoary 1.6.16's for every family, and the supporting
  and opposing numbers and both p-values for 719 (`tests/others.rs`). Over four such datasets Scoary
  counted one more supporting pair in 4 of 2,784 families; why is not known. Scoary's supporting and
  opposing numbers are not always from a way of picking the most pairs: at the root of the tree it takes
  the most of each kind over every way of ending there. Its numbers are followed.
- **pyseer's fixed-effects model**: logistic regression of the trait on the family and ten axes of
  population structure, with Firth's regression where pyseer falls back on it. Within 1% of pyseer
  1.4.2's p for 719 of the 720 families; the other is a Firth fit.
- **pyseer's mixed model**: the trait as family effect plus an effect shared by kin, the share fitted
  once by restricted maximum likelihood. Within 0.4% of pyseer's p for all 720.

pyseer leaves the population structure to the user. Here it is taken from the backbone: kinship as the
path two genomes share from the root, and the axes as a classical scaling of distances along the tree.
The mixed model takes a decomposition of the kinship matrix, which grows with the cube of the number of
genomes.

## A first comparison of methods

Nine simulated pangenomes of 300 genomes with 600 unrelated families each (`gwas_method_comparison.csv`).
Scenario A: the trait shifts the gain and loss rates of 120 planted families. Scenario B: the trait is a
threshold on the effects of 24 planted families plus a background that follows the tree. "Matched power" is
the share of planted families found when a method's threshold is set to call 5% of unrelated families.

| Method | A, trait changes about 8 times: false positives at p < 0.05, matched power | A, about 40 times | B |
|---|---|---|---|
| Fisher's exact test | 72.8%, 68.3% | 55.2%, 45.6% | 67.6%, 11.1% |
| Scoary 1.6.16 pairwise, worst p | 0.1%, 25.6% | 0.6%, 8.1% | 0.3%, 5.6% |
| pyseer 1.4.2 fixed effects | 33.3%, 13.6% | 42.1%, 33.1% | 15.7%, 13.9% |
| pyseer 1.4.2 mixed model | 6.4%, 18.9% | 6.4%, 12.8% | 4.7%, 19.4% |
| treeWAS terminal score (as written here) | 0.2%, 68.1% | 3.2%, 55.0% | 1.2%, 6.9% |
| treeWAS simultaneous score | 3.4%, 21.4% | 5.7%, 33.3% | 1.9%, 13.9% |
| treeWAS subsequent score | 0.3%, 65.0% | 3.5%, 51.9% | 2.1%, 4.2% |
| Coupling on the backbone | 1.3%, 63.1% | 1.3%, 59.4% | 2.8%, 8.3% |

Scenario A resembles the coupling model, and scenario B the mixed model; B has too few planted families
and too little power in every method to separate them. Three datasets for each scenario.

## Limits

- Values are compared as present or absent; a numeric trait has to be put into classes first.
- As for pairs of families, the evidence is in the number of times family and trait were gained and lost.
  A trait that changed once or twice on the tree cannot be associated with anything by this test, and
  should not be.
- The comparison above is a first one: one tree size, one rate of change, simulated data only, and treeWAS
  as written here, not the program. Scoary2 has not been compared.

## Reference

Collins C, Didelot X (2018) A phylogenetic method to perform genome-wide association studies in microbes
that accounts for population structure and recombination. PLoS Comput Biol 14:e1005958.

Brynildsrud O, Bohlin J, Scheffer L, Eldholm V (2016) Rapid scoring of genes in microbial pan-genome-wide
association studies with Scoary. Genome Biol 17:238.
