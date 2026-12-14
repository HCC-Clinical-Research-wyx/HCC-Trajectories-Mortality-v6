here <- dirname(normalizePath(sub("^--file=","",grep("^--file=",commandArgs(FALSE),value=TRUE)[1])))
source(file.path(here,"inputs.R"))
output("clinical")
# Uses only base R and the recommended splines package. No identifiers are exported.
dir.create("summary", showWarnings = FALSE)
options(contrasts = c("contr.treatment", "contr.poly"))
M <- 500L
seed <- 2604936L
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(seed)
cohort <- read_data("analytic_strict_hcc_dynamic_features")
assignments <- read_data("trajectory_class_assignments_accepted")
candidates <- candidates_table()
selected <- subset(candidates, selected)
selected$selected_classes <- selected$k
markers <- c("bilirubin_total", "inr", "creatinine", "sodium", "wbc", "platelet", "meld_na")
covariates <- ~ age + gender + cirrhosis + viral_hepatitis + alcohol_liver +
                 diabetes + chronic_kidney + metastatic_cancer
stopifnot(!anyDuplicated(cohort$hadm_id), !anyDuplicated(cohort$subject_id),
          nrow(cohort) == 997L, setequal(cohort$death_90d, 0:1),
          setequal(markers, selected$marker), !anyDuplicated(selected$marker),
          nrow(assignments) == sum(selected$n_patients),
          !anyDuplicated(assignments[c("hadm_id", "marker")]),
          setequal(markers, unique(assignments$marker)),
          all(complete.cases(cohort[c(all.vars(covariates), "death_90d")])))
export <- function(d, name) {
  write.csv(d, file.path("summary", paste0(name, ".csv")), row.names = FALSE, na = "")
}
stack <- function(lst) {x <- do.call(rbind, lst); rownames(x) <- NULL; x}
bh <- function(p, group) ave(p, group, FUN = function(x) p.adjust(x, method = "BH"))
auc_rank <- function(y, score) {
  n1 <- sum(y == 1); n0 <- sum(y == 0)
  (sum(rank(score)[y == 1]) - n1 * (n1 + 1)/2)/(n1 * n0)
}
fit_model <- function(x, y, nc = 0L) {
  mod <- glm.fit(x = x, y = y, family = binomial(), control = glm.control(maxit = 50))
  stopifnot(mod$converged, !mod$boundary, mod$rank == ncol(x), all(is.finite(mod$coefficients)))
  result <- list(deviance = mod$deviance, auc = auc_rank(y, mod$linear.predictors))
  if (nc > 0L) {
    # glm.fit stores the pivoted weighted QR. Restore the coefficient order.
    J <- tail(seq_len(ncol(x)), nc)
    qq <- mod$qr
    ord <- match(J, qq$pivot)
    V <- chol2inv(qq$qr, size = mod$rank)[ord, ord, drop = FALSE]
    result$b <- unname(mod$coefficients[J])
    result$V <- unname(V)
  }
  result
}
coef_rows <- function(b, V, df = Inf) {
  s <- sqrt(diag(V))
  critical <- ifelse(is.infinite(df), 1.96, qt(.975, df))
  data.frame(reference_class = 1L, trajectory_class = seq_along(b) + 1L,
             log_or = b, se = s, odds_ratio = exp(b), ci_low = exp(b-critical*s),
             ci_high = exp(b+critical*s), p_raw = 2*pt(-abs(b/s), df = df))
}
class_x <- function(z, k) outer(z, 2:k, FUN = "==") * 1

# A conditional sensitivity analysis: fixed LCMM parameters, posterior class draws.
# Every model for one marker uses the same simulated labels in the same replicate.
pool_draws <- function(x, y, draws, k) {
  nc <- k - 1L
  Bmat <- matrix(NA_real_, nrow = ncol(draws), ncol = nc)
  Usum <- matrix(0, nc, nc)
  for (j in seq_len(ncol(draws))) {
    fit <- fit_model(cbind(x, class_x(draws[, j], k)), y, nc)
    Bmat[j, ] <- fit$b
    Usum <- Usum + fit$V
  }
  m <- nrow(Bmat)
  mu <- colMeans(Bmat)
  U <- Usum/m
  B <- cov(Bmat)
  V <- U + (1 + 1/m)*B
  df <- (m - 1)*(1 + diag(U)/((1 + 1/m)*diag(B)))^2
  Wald <- as.numeric(crossprod(mu, solve(V, mu)))
  list(global = data.frame(draws = m, wald_chisq = Wald, df = nc,
                         p_approx = pchisq(Wald, nc, lower.tail = FALSE)),
       coefficients = cbind(coef_rows(mu, V, df), draws = m, within_variance = diag(U),
                            between_variance = diag(B), total_variance = diag(V),
                            mcse_log_or = sqrt(diag(B)/m), rubin_df = df))
}

# Check source-derived diagnostics and assignment probabilities.
candidates <- candidates[order(match(candidates$marker, markers), candidates$classes), ]
candidates$converged <- candidates$convergence == 1L
candidates$passes_size <- candidates$smallest_class_pct >= 5
candidates$passes_probability <- candidates$mean_assigned_probability >= .65
candidates$selected <- candidates$classes == selected$selected_classes[match(candidates$marker, selected$marker)]
candidates$role <- with(candidates, ifelse(classes == 1, "single_class_reference",
                           ifelse(selected, "selected", ifelse(valid_solution, "higher_eligible_BIC",
                           ifelse(!converged & !passes_size, "nonconvergence_and_size",
                           ifelse(!passes_size, "class_under_5pct", "other_failure"))))))
stopifnot(with(candidates, all(valid_solution == (converged & passes_size & passes_probability))),
          nrow(candidates) == 4 * length(markers))
candidate_key <- function(m, k) paste(m, k, sep = "/")
candidates$normalized_entropy_selected_only <- NA_real_
classes <- quality <- globals <- effects <- pseudo_g <- pseudo_b <- checks <- list()
treat <- read.csv(file.path(extra_files,"liver.csv"))
pk<-function(d) paste(d$subject_id,d$hadm_id)
j <- match(pk(cohort),pk(treat))
stopifnot(nrow(treat)==nrow(cohort),!anyNA(j),!anyDuplicated(j),all(treat$liver72 %in% 0:1))
cohort$liver72 <- treat$liver72[j]
for (m in markers) {
  message("Trajectory: ", m)
  cnd <- subset(candidates, marker == m & valid_solution & classes > 1L)
  k <- cnd$classes[which.min(cnd$BIC)]
  stopifnot(cnd$selected[which.min(cnd$BIC)], sum(cnd$selected) == 1L)
  a <- subset(assignments, marker == m)
  o <- get_fit(m,k)
  pp <- o[["pprob"]]
  idx <- match(a$hadm_num, pp$hadm_num)
  idx_cohort <- match(a$hadm_id, cohort$hadm_id)
  stopifnot(nrow(a) == nrow(pp), nrow(a) == cnd$n_patients[1L],
            !anyNA(idx), !anyNA(idx_cohort), !anyDuplicated(idx), !anyDuplicated(idx_cohort),
            all(pp$class[idx] == a$original_class), o$ng == k, o$conv == 1L,
            abs(o$BIC - cnd$BIC[cnd$selected]) < 1e-6)
  map <- unique(a[c("trajectory_class", "original_class", "mean_z")])
  map <- map[order(map$trajectory_class), ]
  stopifnot(nrow(map) == k, all(map$trajectory_class == 1:k), all(diff(map$mean_z) > 0),
            setequal(map$original_class, 1:k))
  P <- as.matrix(pp[idx, paste0("prob", map$original_class), drop = FALSE])
  z <- a$trajectory_class
  max_sum_error <- max(abs(rowSums(P)-1))
  max_prob_error <- max(abs(P[cbind(seq_len(nrow(P)), z)] - a$assigned_probability))
  stopifnot(all(is.finite(P)), all(P >= 0), all(P <= 1), max_sum_error < 1e-6,
            max_prob_error < 1e-7, all(max.col(P, ties.method = "first") == z))
  P <- P/rowSums(P)
  d <- cohort[idx_cohort, ]
  y <- d$death_90d
  first_name <- paste0(m, "_w0_24", if (m == "meld_na") "" else "_median")
  first <- d[[first_name]]
  keep <- is.finite(first)
  n <- nrow(d)
  H <- -sum(P[P > 0]*log(P[P > 0]))
  normalized <- 1 - H/(n*log(k))
  candidates$normalized_entropy_selected_only[candidates$marker == m & candidates$selected] <- normalized
  # Draw each patient's class from that patient's ordered posterior vector.
  cutpoints <- t(apply(P, 1, cumsum))
  draws <- replicate(M, 1L + rowSums(runif(n) > cutpoints[, seq_len(k-1L), drop = FALSE]))
  stopifnot(all(draws %in% 1:k))
  X <- cbind(model.matrix(covariates, d), liver72=d$liver72)
  b <- first[keep]
  specs <- list(original = X,
                first_linear = cbind(X[keep, ], first = b),
                first_spline3 = cbind(X[keep, ], splines::ns(b, df = 3L)))
  for (s in names(specs)) {
    w <- if (s == "original") rep(TRUE, n) else keep
    x <- specs[[s]]
    stopifnot(nrow(x) == sum(w), all(is.finite(x)))
    fit0 <- fit_model(x, y[w])
    fit1 <- fit_model(cbind(x, class_x(z[w], k)), y[w], k - 1L)
    lr <- fit0$deviance - fit1$deviance
    info <- data.frame(marker = m, specification = s, n = sum(w), events = sum(y[w]), classes = k)
    key <- candidate_key(m,s)
    globals[[key]] <- cbind(info, lr_chisq = lr, df = k - 1L,
         p_raw = pchisq(lr, k-1L, lower.tail = FALSE), apparent_auc_base = fit0$auc,
         apparent_auc_plus_class = fit1$auc, apparent_delta_auc = fit1$auc - fit0$auc)
    effects[[key]] <- cbind(info, coef_rows(fit1$b, fit1$V))
    if (s != "first_subset_covariates_only") {
      pooled <- pool_draws(x, y[w], draws[w, , drop = FALSE], k)
      pseudo_g[[key]] <- cbind(info, pooled$global)
      pseudo_b[[key]] <- cbind(info, pooled$coefficients)
    }
  }
}

globals <- stack(globals)
pseudo_g <- stack(pseudo_g)
pseudo_b <- stack(pseudo_b)
globals$q_BH_7_global <- bh(globals$p_raw, globals$specification)
pseudo_g$q_BH_7_global_approx <- bh(pseudo_g$p_approx, pseudo_g$specification)
pseudo_b$q_BH_12_contrasts <- bh(pseudo_b$p_raw, pseudo_b$specification)
first <- read.csv("summary/first_value_treatment.csv")
liver <- read.csv("summary/liver_sensitivity.csv")
for(i in seq_len(nrow(globals))) {
 m<-globals$marker[i];s<-globals$specification[i]
 u<-if(s=="original")subset(liver,scenario=="adjust_liver" & marker==m & class==2) else
 subset(first,marker==m & class==2 & adjusted_liver & !excluded_early_rrt & first_value==sub("first_","",s))
 stopifnot(nrow(u)==1,globals$n[i]==u$n,globals$events[i]==u$events,
           abs(globals$q_BH_7_global[i]-u$q_global_BH)<1e-7)
}
names(globals)[names(globals)=="specification"]<-"initial_adjustment"
globals$initial_adjustment[globals$initial_adjustment=="original"]<-"none"
for(z in c("pseudo_g","pseudo_b")){
 tmp<-get(z);names(tmp)[names(tmp)=="specification"]<-"initial_adjustment"
 tmp$initial_adjustment[tmp$initial_adjustment=="original"]<-"none";assign(z,tmp)
}
export(globals,"liver_modal_global")
export(pseudo_g,"liver_draws_global")
export(pseudo_b,"liver_draws_contrasts")
message("Completed paired liver-adjusted posterior sensitivities.")
