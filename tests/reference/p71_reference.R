# Reference values for tests/testthat/test-p71-reference.R (B2 / paper P71 defects 1-3).
#
# Run from the repository root:   Rscript --vanilla tests/reference/p71_reference.R
# Writes tests/testthat/fixtures/p71_reference.json. Needs metafor and clubSandwich; calls NO metaverse code.
#
# Inputs: tests/testthat/fixtures/p71/*.csv, copied byte-for-byte from the P71 validation archive's fixtures/
#   R1-R8  metadat 1.6.0 (dat.bcg, dat.hackshaw1998, dat.li2007, dat.normand1999, dat.raudenbush1985,
#          dat.molloy2014, dat.bangertdrowns2004, dat.lee2004) via metafor::escalc where needed
#   E1     this package's bundled metaverse_eval_data (60 studies, 6 contaminated)
#   C1-C8  constructed inputs (two studies, three studies, five identical effects, ten studies, ten with one gross
#          outlier, 20 with 30% shifted, 40 heterogeneous, ten rescaled by 1000)
#   G1-G3  clustered: metadat dat.assink2016 (cluster = study), dat.konstantopoulos2011 (cluster = district),
#          and a constructed set of 20 effects in 8 clusters; x = moderator
#
# Targets:
#   main / mods : metafor::rma.uni(method = "REML" / "ML", test = "z") with tightened convergence
#                 (tol 1e-15, threshold 1e-14 * max(1, var(yi)), maxiter 10000; the archive's amendment A2)
#   cr          : clubSandwich::vcovCR(lm fit, cluster, type = "CR2") with clubSandwich's DEFAULT target for an lm
#                 fit, which is the identity matrix (also for a weighted lm: targetVariance.default), and
#                 type = "CR1p" (factor m / (m - p)) for CR1.
#   cr_target   : vcovCR(type = "CR2", target = ave(vi, cluster)), the target the archive found reproduces
#                 robumeta's CR2 with user weights (archive self-check S2, 36 of 36 at 1e-10).
suppressPackageStartupMessages({ library(metafor); library(clubSandwich); library(jsonlite) })
if (!file.exists("DESCRIPTION")) stop("run from the repository root")
fx <- file.path("tests", "testthat", "fixtures", "p71")
rd <- function(id) read.csv(file.path(fx, paste0(id, ".csv")), stringsAsFactors = FALSE)
num17 <- function(x) sprintf("%.17g", unname(as.vector(x)))
ctrl <- function(y) list(tol = 1e-15, threshold = 1e-14 * max(1, var(y)), maxiter = 10000)
fit_vals <- function(f) list(tau2 = num17(f$tau2), estimate = num17(f$beta[, 1]), se = num17(f$se),
                             ci.lower = num17(f$ci.lb), ci.upper = num17(f$ci.ub), p_value = num17(f$pval),
                             QE = num17(f$QE), I2 = num17(f$I2), H2 = num17(f$H2))

MAIN <- c(paste0("R", 1:8), "E1", paste0("C", 1:8)); CLUS <- c("G1", "G2", "G3")
main <- list()
for (id in MAIN) {
  d <- rd(id)
  main[[id]] <- list(REML = fit_vals(rma.uni(d$yi, d$vi, method = "REML", test = "z", control = ctrl(d$yi))),
                     ML   = fit_vals(rma.uni(d$yi, d$vi, method = "ML",   test = "z", control = ctrl(d$yi))))
}
mods <- list(); cr <- list(); crt <- list()
for (id in CLUS) {
  d <- rd(id)
  mods[[id]] <- list(REML = fit_vals(rma.uni(d$yi, d$vi, mods = ~ x, data = d, method = "REML", test = "z", control = ctrl(d$yi))),
                     ML   = fit_vals(rma.uni(d$yi, d$vi, mods = ~ x, data = d, method = "ML",   test = "z", control = ctrl(d$yi))))
  d$uw <- 1 / d$vi
  for (wt in c("unweighted", "weighted")) for (model in c("int", "mod")) {
    fo <- if (model == "int") yi ~ 1 else yi ~ x
    f <- if (wt == "weighted") lm(fo, data = d, weights = uw) else lm(fo, data = d)
    key <- paste(id, wt, model, sep = "_")
    cr[[key]] <- list(CR2 = num17(as.matrix(vcovCR(f, cluster = d$cl, type = "CR2"))),
                      CR1 = num17(as.matrix(vcovCR(f, cluster = d$cl, type = "CR1p"))))
    crt[[key]] <- num17(as.matrix(vcovCR(f, cluster = d$cl, type = "CR2", target = ave(d$vi, d$cl))))
  }
}
out <- list(info = list(R = as.character(getRversion()), metafor = as.character(packageVersion("metafor")),
                        clubSandwich = as.character(packageVersion("clubSandwich")),
                        note = "numbers stored as %.17g strings; vcov matrices column-major"),
            main = main, mods = mods, cr = cr, cr_target = crt)
writeLines(toJSON(out, auto_unbox = TRUE, pretty = TRUE), file.path("tests", "testthat", "fixtures", "p71_reference.json"))
cat("wrote tests/testthat/fixtures/p71_reference.json:", length(main), "main,", length(mods), "mods,", length(cr), "cr fits\n")
