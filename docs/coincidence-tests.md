# Two ways of finding families that attract or avoid each other

panKit has two analyses in the Genes menu for pairs of gene families. They are different methods and they
will disagree.

- **Coincident families (Coinfinder)** is a reproduction of Coinfinder's tests (Whelan, Rusilowicz &
  McInerney 2020). It matches Coinfinder 1.2.1 pair for pair on the example data.
- **Attraction and avoidance (on the backbone)** is a new method, described below. It is not Coinfinder's
  and should not be cited as Coinfinder.

This note is the documentation of two issues with Coinfinder's tests, and the description of the new method.

## Coinfinder's tests

For families A and B in a fraction pA and pB of n genomes, Coinfinder asks whether the number of genomes
with both (association), or with exactly one (avoidance), is in the upper tail of a binomial distribution:

    association:  genomes with both         ~ Binomial(n, pA·pB)
    avoidance:    genomes with exactly one  ~ Binomial(n, pA(1 − pB) + pB(1 − pA))

### Issue 1: the binomial is the wrong distribution

pA and pB are measured on the same n genomes, so the number of genomes with each family is fixed. With the
margins fixed, the overlap follows the hypergeometric distribution (Fisher's exact test), which is narrower
than the binomial. The consequence for avoidance:

| n | A in | B in | overlap | Coinfinder's p | exact p |
|---|---|---|---|---|---|
| 1,000 | 100 | 100 | 0 | 0.056 | 1.5 × 10⁻⁵ |
| 1,000 | 250 | 250 | 0 | 6 × 10⁻¹⁶ | 1.4 × 10⁻³⁷ |
| 1,000 | 500 | 500 | 0 | 9 × 10⁻³⁰² | 4 × 10⁻³⁰⁰ |

The avoidance test is very conservative unless pA + pB is close to 1, where it turns slightly the other way
(up to 40 times too small in the far tail for evenly balanced pairs). On the example (60 genomes, with the
example's Bonferroni threshold), perfect avoidance can pass for 313 of the 1,653 possible pairs of
frequencies under Coinfinder's test and for 431 under the exact test; for neither when the two families
together are in fewer than 40 or in 80 or more genomes.

The remedy for this issue alone would be the exact test. It is not a remedy for the second issue.

### Issue 2: genomes are not independent observations

Both the binomial and the exact test count each genome as a separate draw. Genomes that share an ancestor
share its genes. A family gained once at the base of one clade and a family gained once at the base of
another "avoid" each other in every genome, on the evidence of two events.

Families simulated independently of each other along a tree, so that every pair called is a false positive,
after Bonferroni correction:

| Tree | Families | Pairs | Called by Coinfinder's avoidance | Called by the exact test |
|---|---|---|---|---|
| Example backbone, 60 genomes | slow | 73,920 | 4,761 (6.4%) | 7,180 (9.7%) |
| Example backbone, 60 genomes | fast | 123,753 | 2,012 (1.6%) | 2,587 (2.1%) |
| Random tree, 400 genomes | slow | 56,953 | 17,296 (30%) | 21,681 (38%) |
| Random tree, 400 genomes | fast | 124,750 | 16,314 (13%) | 19,646 (16%) |

With the same families shuffled among genomes, which removes the tree, no pair was called in any of the
four cases. Coinfinder reports the lineage dependence (D) of each family beside its results so that such
pairs can be recognised; it is not part of the p-value.

## The new method: a coupling on the backbone

The model is Pagel's (1994) for correlated evolution of two binary characters, with one change.

**Independent model.** Each family is gained at rate g and lost at rate l along the backbone, with the root
at the long-run frequency g/(g + l). The rates are fitted by maximum likelihood for each family alone.

**Dependent model.** Pagel's dependent model has four more rates. Here there is one more parameter, the
coupling θ:

    gain of A:  gA · e^(+θ) where B is present,  gA · e^(−θ) where B is absent
    loss of A:  lA · e^(−θ) where B is present,  lA · e^(+θ) where B is absent
    (and the same for B, given A)

θ > 0 is attraction, θ < 0 is avoidance, θ = 0 is Pagel's independent model. The long-run frequency of each
of the four states is proportional to (gA/lA)^a (gB/lB)^b e^(θ·sa·sb), with a, b = 1 for presence and 0 for
absence and s = +1 or −1; the chain is reversible, which makes the likelihood one symmetric 4 × 4
eigendecomposition per pair and value of θ.

The reasons for one parameter in place of four: a test with one degree of freedom has more power than one
with four; the sign of θ puts attraction and avoidance on a single scale, tested and displayed the same way;
and the fit is a search along one line.

**The test.** Each family keeps the rates it has alone, θ is fitted by maximum likelihood between −2 and 2
(at 2, a rate is 55 times higher with the other family than without it), and twice the
gain in log-likelihood over θ = 0 is compared with chi-squared on one degree of freedom.

**Allowance for rates that vary over the tree.** Maddison & FitzJohn (2015) showed that Pagel's test finds
correlation where there is none when the model of each character alone is wrong, in particular when rates
differ between parts of the tree. Most pairs of families in a pangenome are unrelated, so the bulk of the
statistics shows how inflated they are: the statistics are divided by the ratio of their upper quartile to
that of chi-squared, when it is above 1 (genomic control; Devlin & Roeder 1999). The assumption is that
fewer than a quarter of all pairs are truly coupled.

**Multiple tests.** The false discovery rate (Benjamini & Hochberg 1995) by default, Bonferroni as an
option, over every pair of families tested.

**Families with one and the same pattern** are one unit, as they cannot be told apart; a unit of several
families is also tested against itself.

**Large pangenomes.** When there are more pairs than the number to fit (200,000 by default), the pairs
with the smallest exact-test p are fitted, with 20,000 pairs taken at random for the inflation. All pairs
count as tests. A truly coupled pair with an unremarkable exact-test p would be missed; raising the number
fitted is the remedy.

## How it does on simulated families

The likelihoods agree with phytools (`fitMk` with a fixed rate matrix) to six decimal places on the example
(`tests/make_reference.R`). The following are from `tests/coupling.rs`: a random tree of 300 genomes, 50
unrelated families, 25 pairs with θ = +1 and 25 with θ = −1, one run for each row.

| Changes per family | Unrelated pairs with p < 0.05 | Attracting found (p < 0.001) | Avoiding found (p < 0.001) | Reported at 5% FDR (wrong) |
|---|---|---|---|---|
| about 15 | 2.8% | 0 of 25 | 6 of 25 | — |
| about 30 | 4.1% | 13 of 25 | 11 of 25 | 3 (1) |
| about 60 | 4.6% | 23 of 25 | 18 of 25 | 31 (0) |
| about 120 | 5.1% | 25 of 25 | 25 of 25 | 53 (3) |

With each family changing ten times faster in a clade of its own (300 genomes, 70 unrelated families), 8.9%
of pairs had p < 0.05 before the allowance for inflation (estimated at 1.36) and 4.5% after.

What follows from these:

- The share of unrelated pairs called stays at or below the level asked for. For families with few changes
  the test is conservative.
- **The power is in the number of gains and losses, not in the number of genomes.** Two families that each
  changed three times cannot pass, however complete their avoidance. This is the right answer to the
  question asked, and it means the method finds little among families that are inherited down the tree
  with few transfers, and in small collections.
- On the example, Coinfinder's avoidance test passes 3,427 pairs after Bonferroni correction. This method
  passes no avoiding pair and 20 attracting pairs: all 15 pairs among the six families planted as
  cattle-associated, and 5 among the families of one genomic island.

## What has not been done

- No comparison yet with Goldfinder (Gavriilidou et al. 2024), which simulates on the tree, or with EvolCCM
  (Liu et al. 2023), which is also a coupling model. Both should be read in full and run on the same data
  before any claim of novelty or of better performance.
- Each family's rates are held at their values from the independent fit while θ is fitted. Re-fitting them
  with θ has not been tested; it would cost time and might gain a little power.
- The backbone and its branch lengths are taken as given. Errors in the tree are not propagated.
- Gains and losses shown in the tables are by parsimony, for the reader; the test does not use them.
- The simulations are of the model itself, plus one kind of departure from it (faster change in a clade).
  Real pangenomes depart from it in other ways: genes transferred together on one element, for instance,
  are attracting pairs by this test and by any other.

## References

- Benjamini Y, Hochberg Y (1995) Controlling the false discovery rate. J R Stat Soc B 57:289–300.
- Devlin B, Roeder K (1999) Genomic control for association studies. Biometrics 55:997–1004.
- Fritz SA, Purvis A (2010) Selectivity in mammalian extinction risk and threat types: a new measure of
  phylogenetic signal strength in binary traits. Conserv Biol 24:1042–1051.
- Maddison WP, FitzJohn RG (2015) The unsolved challenge to phylogenetic correlation tests for categorical
  characters. Syst Biol 64:127–136.
- Pagel M (1994) Detecting correlated evolution on phylogenies: a general method for the comparative
  analysis of discrete characters. Proc R Soc B 255:37–45.
- Whelan FJ, Rusilowicz M, McInerney JO (2020) Coinfinder: detecting significant associations and
  dissociations in pangenomes. Microb Genom 6:e000338.
