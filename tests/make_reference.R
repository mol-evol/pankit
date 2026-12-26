# Answers from the original programs, for panKit's tests to agree with.
# Run from the panKit folder:  Rscript tests/make_reference.R
# Needs vegan, ape, phangorn, micropan, caper and jsonlite.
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

# PCA (stats) and correspondence analysis (vegan), for eight genomes and eight families that vary
vary <- colnames(M)[colSums(M) > 0 & colSums(M) < nrow(M)][1:8]
pc <- prcomp(M)
r$ord_families <- vary
r$pca <- list(variance = pc$sdev[1:5]^2, total = sum(pc$sdev^2), genomes = unname(abs(pc$x[1:8, 1:3])),
              families = unname(abs(pc$rotation[vary, 1:3])))
ca <- cca(M[, colSums(M) > 0])
ev <- ca$CA$eig[1:3]
r$ca <- list(inertia = unname(ca$CA$eig[1:5]), total = ca$tot.chi,
             genomes = unname(abs(ca$CA$u[1:8, 1:3] %*% diag(sqrt(ev)))),
             families = unname(abs(ca$CA$v[vary, 1:3] %*% diag(sqrt(ev)))))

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

# lineage dependence (caper): the D of Fritz & Purvis, for six families from rare to common
suppressMessages(library(caper))
counts <- colSums(M)
ks <- sort(unique(counts[counts >= 3 & counts < nrow(M)]))
dfam <- sapply(ks[round(seq(1, length(ks), length.out = 6))], function(k) colnames(M)[which(counts == k)[1]])
set.seed(1)
r$lineage <- lapply(setNames(dfam, dfam), function(f) {
  x <- phylo.d(data.frame(name = rownames(M), x = M[, f]), tree, names.col = name, binvar = x, permut = 5000)
  list(count = sum(M[, f]), d = unname(x$DEstimate), observed = unname(x$Parameters$Observed),
       random = x$Parameters$MeanRandom, brownian = x$Parameters$MeanBrownian)
})

# attraction and avoidance on the backbone (phytools): the likelihoods of one family and of a coupled pair
suppressMessages(library(phytools))
cfam <- sapply(c(12, 22, 33, 45), function(k) colnames(M)[which.min(abs(counts - k) + 1000 * (counts %in% c(0, nrow(M))))])
mk <- function(x, Q, pi) {
  X <- to.matrix(as.character(x), colnames(Q)); rownames(X) <- rownames(M)
  as.numeric(logLik(fitMk(tree, X, fixedQ = Q, pi = pi)))
}
one <- function(g, l) matrix(c(-g, g, l, -l), 2, 2, byrow = TRUE, dimnames = list(c("0", "1"), c("0", "1")))
two <- function(a, b, th) {
  Q <- matrix(0, 4, 4, dimnames = list(0:3, 0:3)); sg <- function(z) if (z) 1 else -1
  for (s in 0:3) {
    f <- s %% 2 == 1; g <- s >= 2
    Q[s + 1, bitwXor(s, 1) + 1] <- if (f) a[2] * exp(-th * sg(g)) else a[1] * exp(th * sg(g))
    Q[s + 1, bitwXor(s, 2) + 1] <- if (g) b[2] * exp(-th * sg(f)) else b[1] * exp(th * sg(f))
  }
  diag(Q) <- -rowSums(Q)
  pi <- sapply(0:3, function(s) { f <- s %% 2 == 1; g <- s >= 2
    (if (f) a[1] / a[2] else 1) * (if (g) b[1] / b[2] else 1) * exp(th * sg(f) * sg(g)) })
  list(Q = Q, pi = pi / sum(pi))
}
total <- sum(tree$edge.length)
ra <- c(3, 5) / total; rb <- c(8, 2) / total
r$coupling <- list(
  families = cfam, gain_a = ra[1], loss_a = ra[2], gain_b = rb[1], loss_b = rb[2],
  single = sapply(cfam, function(f) mk(M[, f], one(ra[1], ra[2]), c(ra[2], ra[1]) / sum(ra))),
  best = lapply(setNames(cfam, cfam), function(f) {
    # phytools gives the likelihood; optim finds the rates at which it is highest
    fit <- optim(log(c(5, 5) / total), function(p) -mk(M[, f], one(exp(p[1]), exp(p[2])), exp(p[2:1]) / sum(exp(p))),
                 control = list(reltol = 1e-12, maxit = 2000))
    list(loglik = -fit$value, gain = exp(fit$par[1]), loss = exp(fit$par[2]))
  }),
  pairs = lapply(list(c(1, 2), c(2, 3), c(3, 4), c(1, 4)), function(ij) {
    s <- M[, cfam[ij[1]]] + 2 * M[, cfam[ij[2]]]
    list(a = cfam[ij[1]], b = cfam[ij[2]],
         loglik = sapply(c(-1.3, -0.4, 0, 0.7, 1.8), function(th) { m <- two(ra, rb, th); mk(s, m$Q, m$pi) }))
  }),
  thetas = c(-1.3, -0.4, 0, 0.7, 1.8),
  # phyper: 60 genomes, families in 20 and 30 of them, sharing 0..20
  at_least = phyper(0:20 - 1, 20, 40, 30, lower.tail = FALSE), at_most = phyper(0:20, 20, 40, 30),
  # fisher.test: 60 genomes, a family in 20 and a trait in 30 of them, sharing 0..20
  fisher = sapply(0:20, function(k) fisher.test(matrix(c(k, 20 - k, 30 - k, 10 + k), 2))$p.value),
  chi = pchisq(c(0, 0.5, 1.3233, 3.841459, 10, 30, 80, 400), 1, lower.tail = FALSE)
)

r$versions <- as.list(sapply(c("vegan", "ape", "phangorn", "micropan", "caper", "phytools"), function(x) as.character(packageVersion(x))))
write_json(r, "tests/reference.json", auto_unbox = TRUE, digits = 10, na = "null")
cat("F", r$permanova$F, "R2", r$permanova$R2, "p", r$permanova$p, "| disp F", r$dispersion$F, "p", r$dispersion$p,
    "| heaps", unlist(h), "| fluidity", r$fluidity, "| RF nj", r$rf_nj, r$rf_nj_normalised, "upgma", r$rf_upgma,
    "| changes total", sum(unlist(r$changes)), "\n")
