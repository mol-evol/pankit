# Answers from the original programs, for panKit's tests to agree with.
# Run from the panKit folder:  Rscript tests/make_reference.R
# Needs vegan, ape, phangorn, micropan and jsonlite.
suppressMessages({ library(vegan); library(ape); library(phangorn); library(jsonlite) })

M     <- as.matrix(read.csv("example/matrices/presence_absence_matrix.csv", row.names = 1))
meta  <- read.delim("example/genomes.tsv", row.names = 1)[rownames(M), ]
tree  <- read.tree("example/backbone.nwk")
host  <- factor(meta$host)
first <- function(d) as.matrix(d)[1, 2:9]
r     <- list()

# distances (vegan)
jac <- vegdist(M, "jaccard", binary = TRUE)
r$jaccard <- first(jac)
r$dice    <- first(vegdist(M, "bray", binary = TRUE))
r$ochiai  <- first(designdist(M, "1-a/sqrt((a+b)*(a+c))", abcd = TRUE))
r$simple  <- first(designdist(M, "(b+c)/(a+b+c+d)", abcd = TRUE))

# ordination (stats, ape)
p <- cmdscale(jac, k = 3, eig = TRUE)
r$pcoa_eig  <- p$eig[1:5]
r$pcoa_axes <- unname(abs(p$points[1:8, 1:3]))
r$pcoa_rel  <- pcoa(jac)$values$Relative_eig[1:3]

# group differences (vegan)
set.seed(1)
a <- adonis2(jac ~ host, permutations = 9999)
r$permanova <- list(F = a$F[1], R2 = a$R2[1], SS = a$SumOfSqs[1:3], p = a$`Pr(>F)`[1])
b <- betadisper(jac, host, type = "centroid")
r$dispersion <- list(distances = unname(b$distances), means = as.list(tapply(b$distances, host, mean)),
                     F = anova(b)$`F value`[1], p = permutest(b, permutations = 9999)$tab$`Pr(>F)`[1])

# accumulation (vegan exact curve, micropan openness)
s <- specaccum(M, method = "exact")
r$accumulation <- s$richness
invisible(capture.output(h <- micropan::heaps(M, n.perm = 3000)))
r$heaps <- as.list(h)
r$fluidity <- mean(vegdist(M, "bray", binary = TRUE))

# trees (ape, phangorn)
nj_tree <- nj(jac); up <- upgma(jac)
r$nj    <- write.tree(nj_tree); r$upgma <- write.tree(up)
r$rf_nj <- RF.dist(nj_tree, unroot(tree)); r$rf_upgma <- RF.dist(unroot(up), unroot(tree))
r$rf_nj_normalised <- RF.dist(nj_tree, unroot(tree), normalize = TRUE)

# gains and losses (phangorn)
varies <- colSums(M) > 0 & colSums(M) < nrow(M)
dat    <- phyDat(ifelse(M[, varies] == 1, "1", "0"), type = "USER", levels = c("0", "1"))
idx    <- attr(dat, "index")
# parsimony() answers once per distinct pattern, CI() and RI() once per family
r$changes <- as.list(setNames(parsimony(unroot(tree), dat, site = "site")[idx], colnames(M)[varies]))
r$ci      <- as.list(setNames(CI(unroot(tree), dat, sitewise = TRUE), colnames(M)[varies]))
r$ri      <- as.list(setNames(RI(unroot(tree), dat, sitewise = TRUE), colnames(M)[varies]))

r$versions <- as.list(sapply(c("vegan", "ape", "phangorn", "micropan"), function(x) as.character(packageVersion(x))))
write_json(r, "tests/reference.json", auto_unbox = TRUE, digits = 10, na = "null")
cat("F", r$permanova$F, "R2", r$permanova$R2, "p", r$permanova$p, "| disp F", r$dispersion$F, "p", r$dispersion$p,
    "| heaps", unlist(h), "| fluidity", r$fluidity, "| RF nj", r$rf_nj, r$rf_nj_normalised, "upgma", r$rf_upgma,
    "| changes total", sum(unlist(r$changes)), "\n")
