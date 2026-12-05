# tests/testthat/test-p71-reference.R
# B2 / paper P71: the defects found by the pre-registered validation of commit 9146926.
# Reference values come from metafor 5.2.1 and clubSandwich 0.7.0 (R 4.6.0), written by
# tests/reference/p71_reference.R into fixtures/p71_reference.json; the inputs are the validation
# archive's fixtures (fixtures/p71/*.csv). Agreement rule (the archive's): |x - ref| <= 1e-8 * max(1, |ref|).

context("P71: REML/ML vs metafor, CR1/CR2 vs clubSandwich, refusals")

p71_ref <- function() {
  skip_if_not_installed("jsonlite")
  jsonlite::fromJSON(test_path("fixtures", "p71_reference.json"), simplifyVector = FALSE)
}
p71_fx <- function(id) read.csv(test_path("fixtures", "p71", paste0(id, ".csv")), stringsAsFactors = FALSE)
p71_num <- function(x) as.numeric(unlist(x))
p71_agree <- function(x, ref, tol = 1e-8) {
  length(x) == length(ref) && all(is.finite(x)) && all(abs(x - ref) <= tol * pmax(1, abs(ref)))
}
P71_MAIN <- c(paste0("R", 1:8), "E1", paste0("C", 1:8))
P71_CLUS <- c("G1", "G2", "G3")
P71_Q <- c("tau2", "estimate", "se", "ci.lower", "ci.upper", "p_value")

for (meth in c("REML", "ML")) {
  test_that(paste0("method = '", meth, "' matches metafor rma(method = '", meth, "') on the 17 P71 datasets (1e-8)"), {
    ref <- p71_ref()
    for (id in P71_MAIN) {
      d <- p71_fx(id)
      fit <- meta_robust(d$yi, d$vi, method = meth)
      for (q in P71_Q) {
        expect_true(p71_agree(fit[[q]], p71_num(ref$main[[id]][[meth]][[q]])),
                    info = sprintf("%s %s %s: package %.17g, metafor %s", id, meth, q,
                                   as.numeric(fit[[q]])[1], ref$main[[id]][[meth]][[q]]))
      }
      # the estimate and its SE must be computed with the tau2 that is reported
      w <- 1 / (d$vi + fit$tau2)
      expect_true(p71_agree(fit$estimate, sum(w * d$yi) / sum(w)), info = paste(id, meth, "estimate uses reported tau2"))
      expect_true(p71_agree(fit$se, sqrt(1 / sum(w))), info = paste(id, meth, "se uses reported tau2"))
    }
  })

  test_that(paste0("method = '", meth, "' with one moderator matches metafor (G1-G3, 1e-8)"), {
    ref <- p71_ref()
    for (id in P71_CLUS) {
      d <- p71_fx(id)
      fit <- meta_robust(d$yi, d$vi, mods = d$x, method = meth)
      r <- ref$mods[[id]][[meth]]
      expect_true(p71_agree(fit$tau2, p71_num(r$tau2)), info = paste(id, meth, "tau2"))
      expect_true(p71_agree(as.numeric(fit$coefficients), p71_num(r$estimate)), info = paste(id, meth, "coefficients"))
      expect_true(p71_agree(as.numeric(sqrt(diag(fit$vcov))), p71_num(r$se)), info = paste(id, meth, "se"))
      expect_true(p71_agree(fit$estimate, p71_num(r$estimate)[1]), info = paste(id, meth, "intercept"))
    }
  })
}

test_that("tau2_reml() (used by method = 'tau', tau_method = 'REML') is the REML root, not a coarse optimum", {
  ref <- p71_ref()
  for (id in P71_MAIN) {
    d <- p71_fx(id)
    expect_true(p71_agree(tau2_reml(d$yi, d$vi), p71_num(ref$main[[id]]$REML$tau2)), info = id)
  }
  # negative: five identical effects have a REML tau2 of exactly 0 (the old optimize() returned 8.1e-5)
  d <- p71_fx("C3")
  expect_identical(tau2_reml(d$yi, d$vi), 0)
})

p71_cr_fits <- function(id, wt, model) {
  d <- p71_fx(id); d$uw <- 1 / d$vi
  fo <- if (model == "int") yi ~ 1 else yi ~ x
  list(d = d, fit = if (wt == "weighted") lm(fo, data = d, weights = uw) else lm(fo, data = d))
}

test_that("cluster_robust_vcov(type = 'CR2') matches clubSandwich vcovCR(type = 'CR2') (identity target, 12 fits)", {
  ref <- p71_ref()
  for (id in P71_CLUS) for (wt in c("unweighted", "weighted")) for (model in c("int", "mod")) {
    f <- p71_cr_fits(id, wt, model)
    V <- cluster_robust_vcov(f$fit, f$d$cl, type = "CR2")
    expect_true(p71_agree(as.numeric(as.matrix(V)), p71_num(ref$cr[[paste(id, wt, model, sep = "_")]]$CR2)),
                info = paste(id, wt, model, "CR2"))
  }
})

test_that("cluster_robust_vcov(type = 'CR2', target = ave(vi, cluster)) matches clubSandwich with that target", {
  ref <- p71_ref()
  for (id in P71_CLUS) for (wt in c("unweighted", "weighted")) for (model in c("int", "mod")) {
    f <- p71_cr_fits(id, wt, model)
    V <- cluster_robust_vcov(f$fit, f$d$cl, type = "CR2", target = ave(f$d$vi, f$d$cl))
    expect_true(p71_agree(as.numeric(as.matrix(V)), p71_num(ref$cr_target[[paste(id, wt, model, sep = "_")]])),
                info = paste(id, wt, model, "CR2 target"))
  }
})

test_that("cluster_robust_vcov(type = 'CR1') uses the model weights and m/(m - p) (= clubSandwich CR1p, 12 fits)", {
  ref <- p71_ref()
  for (id in P71_CLUS) for (wt in c("unweighted", "weighted")) for (model in c("int", "mod")) {
    f <- p71_cr_fits(id, wt, model)
    V <- cluster_robust_vcov(f$fit, f$d$cl, type = "CR1")
    expect_true(p71_agree(as.numeric(as.matrix(V)), p71_num(ref$cr[[paste(id, wt, model, sep = "_")]]$CR1)),
                info = paste(id, wt, model, "CR1"))
  }
})

test_that("MM and S estimators refuse: they are not implemented (P71: MM equalled M, S was the median)", {
  d <- p71_fx("R1")
  expect_error(meta_robust(d$yi, d$vi, method = "MM"), "not implemented")
  expect_error(meta_robust(d$yi, d$vi, method = "S"), "not implemented")
  expect_error(mm_estimator(d$yi, d$vi, 1 / d$vi), "not implemented")
  expect_error(s_estimator(d$yi, d$vi, 1 / d$vi), "not implemented")
  # the default method is one that is implemented, and is the M-estimator
  expect_identical(meta_robust(d$yi, d$vi)$method, "M")
  expect_equal(meta_robust(d$yi, d$vi)$estimate, meta_robust(d$yi, d$vi, method = "M")$estimate)
})

test_that("a missing effect or variance gives a clear message, not a linear-algebra error code", {
  expect_error(meta_robust(c(0.1, NA, 0.3), c(0.1, 0.1, 0.1), method = "M"), "missing")
  expect_error(meta_robust(c(0.1, 0.2, 0.3), c(0.1, NA, 0.1), method = "M"), "missing")
  err <- tryCatch(meta_robust(c(0.1, NA, 0.3), c(0.1, 0.1, 0.1), method = "M"), error = conditionMessage)
  expect_false(grepl("Lapack|dgecon", err))
})

test_that("meta_multilevel(cluster = ) gives a clear message instead of an S4 assignment error", {
  skip_if_not_installed("lme4")
  d <- p71_fx("G1")
  err <- tryCatch(meta_multilevel(yi ~ 1 + (1 | cl), data = d, robust = FALSE, cluster = d$cl),
                  error = conditionMessage)
  expect_true(is.character(err))
  expect_match(err, "not implemented")
  expect_false(grepl("S4 class", err))
})
