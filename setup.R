# Data, predictors, helper functions and the activation network.
# Sourced by main_analyses.R and SI_analyses.R; run those from this folder.

suppressPackageStartupMessages({
  library(lme4)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(parallel)
})

if (!file.exists("binomials_all_trials.csv")) stop("Set the working directory to the folder with the scripts and data.")
OUT <- "output"
dir.create(OUT, showWarnings = FALSE)
N_CORES <- max(1, min(4, detectCores() - 1))
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 3e5))


# ---- Data ----

raw_trials <- read_csv("binomials_all_trials.csv", show_col_types = FALSE, guess_max = 1e5)
ml_trials <- read_csv("Morgan_Levy_2024_data_osf.csv", show_col_types = FALSE)
stopifnot(nrow(raw_trials) == 18280, n_distinct(raw_trials$pid) == 914, n_distinct(raw_trials$item_AB) == 389)

items <- raw_trials %>%
  distinct(item_AB, .keep_all = TRUE) %>%
  arrange(item_number) %>%
  select(-pid, -condition, -primed_word, -chose_AB)
is_ml <- items$item_set == "Morgan_Levy_2024_items"

counts <- raw_trials %>%
  group_by(item_AB, condition) %>%
  summarise(n = n(), k = sum(chose_AB), .groups = "drop") %>%
  pivot_wider(names_from = condition, values_from = c(n, k), values_fill = 0)
counts <- counts[match(items$item_AB, counts$item_AB), ]

items <- items %>% mutate(
  n_nc = counts$n_neutral,  k_nc = counts$k_neutral,
  n_c1 = counts$n_A_primed, k_c1 = counts$k_A_primed,
  n_c2 = counts$n_B_primed, k_c2 = counts$k_B_primed,
  p_nc = k_nc / n_nc, p_c1 = k_c1 / n_c1, p_c2 = k_c2 / n_c2,
  expAB = est_exposure_per300mil_AB,
  expBA = est_exposure_per300mil_BA,
  exp_tot = est_exposure_per300mil_total,
  logexp = log(exp_tot + 1),
  Corpus_bias = (expAB + 1) / (expAB + expBA + 2) - .5,
  WordFreqDiff = log10(COCA_freq_WordA) - log10(COCA_freq_WordB),
  type = ifelse(exp_tot < 10, "novel", "conventional"),
  Novel = as.numeric(type == "novel"))
stopifnot(all(items$type == items$item_type))

# BinomialFreq on Morgan & Levy's LogOverallFreq.scaled scale
freq_map <- lm(ML_LogBinomialFreq.scaled ~ logexp, data = items[is_ml, ])
items$BinomialFreq <- predict(freq_map, newdata = items)

# Morgan & Levy's ProdPref is the logistic of a weighted sum of ten constraints, so this recovers their weights (R^2 = 1)
w <- coef(lm(qlogis(ML_ProdPrefAB) ~ constraint_LenAB + constraint_FinalStressAB + constraint_LapseAB +
               constraint_FreqAB + constraint_FormAB + constraint_PerceptAB + constraint_PowerAB +
               constraint_IconAB + constraint_CultureAB + constraint_IntenseAB,
             data = items[is_ml, ]))
sem_codes <- paste0("constraint_", c("Form", "Percept", "Power", "Icon", "Culture", "Intense"), "AB")
sem_logodds <- drop(as.matrix(items[, sem_codes]) %*% w[sem_codes])
items$Sem_acc <- plogis(sem_logodds) - .5
items$Length <- items$constraint_LenAB
items$L_acc <- w[["(Intercept)"]] + sem_logodds + w[["constraint_LenAB"]] * items$Length   # network input
stopifnot(!anyNA(items$Sem_acc), !anyNA(items$Length))

trials <- raw_trials %>%
  mutate(Prime = case_when(condition == "A_primed" ~ .5, condition == "B_primed" ~ -.5, TRUE ~ 0)) %>%
  select(pid, item_AB, condition, chose_AB, Prime) %>%
  left_join(select(items, item_AB, BinomialFreq, WordFreqDiff, Corpus_bias, Novel, Sem_acc, Length), by = "item_AB") %>%
  mutate(PrimedWordFreqDiff = sign(Prime) * WordFreqDiff, pid = factor(pid), item_AB = factor(item_AB))
neutral_trials <- filter(trials, condition == "neutral") %>% droplevels()

# Our neutral trials on Morgan & Levy's items, their data, and both together (predictors from their file)
ml_ours <- raw_trials %>%
  filter(condition == "neutral", item_set == "Morgan_Levy_2024_items") %>%
  mutate(ProdPref = ML_ProdPrefAB - .5, Corpus_bias = ML_Corpus_biasAB - .5,
         BinomialFreq = ML_LogBinomialFreq.scaled, pid = factor(pid), item = factor(item_AB))
ml_theirs <- ml_trials %>%
  filter(item %in% ml_ours$ML_item) %>%
  transmute(subj = factor(subj), item = factor(item), chose_AB = response,
            BinomialFreq = LogOverallFreq.scaled, ProdPref = ProdPref.center, Corpus_bias = RelFreq.center)
ml_item_preds <- distinct(ml_trials, item, BinomialFreq = LogOverallFreq.scaled,
                          ProdPref = ProdPref.center, Corpus_bias = RelFreq.center)
pooled <- bind_rows(
    ml_trials %>% filter(item %in% ml_ours$ML_item) %>% transmute(ds = "ML", subj = paste0("ml", subj), item, y = response),
    ml_ours %>% transmute(ds = "ours", subj = paste0("us", pid), item = ML_item, y = chose_AB)) %>%
  left_join(ml_item_preds, by = "item") %>%
  mutate(Dataset = ifelse(ds == "ours", .5, -.5), subj = factor(subj), item = factor(item))


# ---- Regression helpers ----

# Standard errors from the full Hessian, as lme4 computed them before version 1.1-38 (the SI used these).
# Newer lme4 skips this for singular fits and for more than 10,000 trials.
coefs <- function(m) {
  b <- fixef(m)
  V <- as.matrix(vcov(m))
  if (m@devcomp$dims[["nAGQ"]] > 0) {
    dev <- glmer(formula(m), data = m@frame, family = family(m), control = ctrl, devFunOnly = TRUE)
    theta <- getME(m, "theta")
    H <- lme4:::deriv12(dev, c(theta, b), fx = dev(c(theta, b)))$Hessian
    Vh <- tryCatch(solve(H), error = function(e) NULL)
    if (!is.null(Vh)) {
      Vh <- Vh + t(Vh)
      fixed <- length(theta) + seq_along(b)
      if (!anyNA(Vh) && min(eigen(Vh, symmetric = TRUE, only.values = TRUE)$values) > 0) V <- Vh[fixed, fixed, drop = FALSE]
    }
  }
  se <- sqrt(diag(V))
  cbind(estimate = b, SE = se, z = b / se, p = 2 * pnorm(-abs(b / se)))
}

pretty_term <- function(term) gsub(":", " x ", term)
term_vars <- function(term) strsplit(term, ":")[[1]]
canonical <- function(term) paste(sort(term_vars(term)), collapse = ":")

tidy_glmer <- function(m, table) {
  s <- coefs(m)
  vc <- as.data.frame(VarCorr(m))
  groups <- names(m@flist)
  people <- groups[grepl("pid|subj", groups)][1]
  item_group <- groups[groups %in% c("item", "item_AB")][1]
  bind_rows(
    tibble(table, part = "fixed", term = pretty_term(rownames(s)),
           estimate = s[, "estimate"], SE = s[, "SE"], z = s[, "z"], p = s[, "p"]),
    tibble(table, part = ifelse(is.na(vc$var2), "random-effect SD", "random-effect correlation"),
           term = paste(sub("\\.[0-9]+$", "", vc$grp), pretty_term(vc$var1),
                        ifelse(is.na(vc$var2), "", paste("x", pretty_term(vc$var2)))),
           estimate = vc$sdcor),
    tibble(table, part = "info", term = c("trials", "participants", "items", "logLik", "AIC", "singular"),
           estimate = c(nobs(m), nlevels(m@flist[[people]]), nlevels(m@flist[[item_group]]),
                        as.numeric(logLik(m)), AIC(m), isSingular(m))))
}

save_table <- function(x, file) {
  write_csv(x, file.path(OUT, file))
  print(as.data.frame(x), digits = 4)
}

# Uncorrelated by-participant slopes for every term, by-item intercepts (model (3) and the build-down model)
fit_all_slopes <- function(terms, data) {
  rhs <- paste(terms, collapse = " + ")
  glmer(as.formula(paste("chose_AB ~", rhs, "+ (1 +", rhs, "|| pid) + (1 | item_AB)")),
        data = droplevels(data), family = binomial, control = ctrl)
}
M3_TERMS_NO_SEM_LEN <- c("Prime", "Corpus_bias", "WordFreqDiff", "BinomialFreq", "Corpus_bias:BinomialFreq",
                         "WordFreqDiff:BinomialFreq", "Prime:PrimedWordFreqDiff")
M3_TERMS <- c(M3_TERMS_NO_SEM_LEN, "Sem_acc", "Length")
M3_FIXED <- as.formula(paste("chose_AB ~", paste(M3_TERMS, collapse = " + ")))

# Predictors of the items in x when the prime is P (+.5, -.5 or 0)
condition_frame <- function(x, P) {
  data.frame(Prime = P, Corpus_bias = x$Corpus_bias, WordFreqDiff = x$WordFreqDiff, BinomialFreq = x$BinomialFreq,
             Novel = x$Novel, PrimedWordFreqDiff = sign(P) * x$WordFreqDiff, Sem_acc = x$Sem_acc,
             Length = x$Length, chose_AB = 0)
}

# Item-level predictions of a glmer: fixed effects averaged over the participant and item random effects
normal_grid <- qnorm(seq(0.005, 0.995, by = 0.01))
pred_reg <- function(m, x) {
  b <- fixef(m)
  vc <- as.data.frame(VarCorr(m))
  sd_part <- vc[vc$grp != "item_AB" & is.na(vc$var2), ]
  sd_part$var1 <- sapply(sd_part$var1, canonical)
  sd_item <- vc$sdcor[vc$grp == "item_AB" & vc$var1 == "(Intercept)"]
  one <- function(P) {
    X <- model.matrix(formula(m, fixed.only = TRUE), condition_frame(x, P))
    eta <- drop(X[, names(b)] %*% b)
    cols <- sapply(colnames(X), function(col) if (col == "(Intercept)") col else canonical(col))
    v <- sd_item^2 + rowSums(sapply(seq_len(nrow(sd_part)), function(j) {
      col <- match(sd_part$var1[j], cols)
      if (is.na(col)) rep(0, nrow(X)) else (X[, col] * sd_part$sdcor[j])^2
    }))
    sapply(seq_along(eta), function(i) mean(plogis(eta[i] + sqrt(v[i]) * normal_grid)))
  }
  list(nc = one(0), c1 = one(.5), c2 = one(-.5))
}

# Predictions from fixed effects only (b = fixef() of a glmer or coef() of a glm)
pred_fixed <- function(b, f, x) {
  one <- function(P) plogis(drop(model.matrix(f, condition_frame(x, P))[, names(b)] %*% b))
  list(nc = one(0), c1 = one(.5), c2 = one(-.5))
}


# ---- Activation network ----

NET <- list(amax = 1, amin = -0.2, decay = 0.1, cycles = 120, dt = 0.25, rest = -0.05,
            task_in = 0.15, w_wb = 0.15, w_bw = 0.10)

log_exp <- log(c(items$expAB, items$expBA) + 1)
items$zAB <- (log(items$expAB + 1) - mean(log_exp)) / sd(log_exp)
items$zBA <- (log(items$expBA + 1) - mean(log_exp)) / sd(log_exp)
items$FA <- items$COCA_freq_WordA
items$FB <- items$COCA_freq_WordB

# Let the three units settle; rest = resting levels (word A, word B, phrase), supA/supB = phrase-to-word support
settle <- function(rest, supA, supB, interactive = TRUE) {
  input <- cbind(rep(NET$task_in, nrow(rest)), rep(NET$task_in, nrow(rest)), 0)
  act <- rest
  for (cycle in seq_len(NET$cycles)) {
    out <- pmax(act, 0)
    net <- input
    if (interactive) {
      net[, 1] <- net[, 1] + (NET$w_bw + supA) * out[, 3]
      net[, 2] <- net[, 2] + (NET$w_bw + supB) * out[, 3]
      net[, 3] <- NET$w_wb * (out[, 1] + out[, 2])
    }
    up <- net > 0
    change <- net * (up * (NET$amax - act) + (!up) * (act - NET$amin)) - NET$decay * (act - rest)
    act <- pmin(pmax(act + NET$dt * change, NET$amin), NET$amax)
  }
  act
}

# th = c(f, b0, log b1, log q, log k, a); a = 0 if th has five values.
# interactive = FALSE: no links between phrase and words; the phrase's support is added at the choice (SI A.11).
# idiom = TRUE: the first word of an idiom gets the prime's extra uses in every condition (Table 4).
run_net <- function(x, th, prime, interactive = TRUE, idiom = FALSE) {
  f <- th[1]; b0 <- th[2]; b1 <- exp(th[3]); q <- exp(th[4]); k <- exp(th[5])
  a <- if (length(th) > 5) th[6] else 0
  boost <- q * (x$FA + x$FB)
  idA <- if (idiom) boost * x$idiom_A else 0
  idB <- if (idiom) boost * x$idiom_B else 0
  D <- log10(x$FA + idA + boost * (prime == "A")) - log10(x$FB + idB + boost * (prime == "B"))
  rest <- cbind(NET$rest + f * D / 2 + a * x$L_acc / 2, NET$rest - f * D / 2 - a * x$L_acc / 2, NET$rest)
  supA <- exp(b0 + b1 * x$zAB)
  supB <- exp(b0 + b1 * x$zBA)
  act <- settle(rest, supA, supB, interactive)
  margin <- k * (act[, 1] - act[, 2])
  if (!interactive) margin <- margin + supA - supB
  plogis(margin)
}

# Predictions in the three conditions; ... goes to run (e.g. interactive, idiom)
pred_net <- function(th, x, ..., run = run_net) {
  n <- nrow(x)
  p <- run(x[rep(seq_len(n), 3), ], th, rep(c("none", "A", "B"), each = n), ...)
  list(nc = p[1:n], c1 = p[n + 1:n], c2 = p[2 * n + 1:n])
}

binom_ll <- function(k, n, p) dbinom(k, n, pmin(pmax(p, 1e-6), 1 - 1e-6), log = TRUE)
item_loglik <- function(p, x) binom_ll(x$k_nc, x$n_nc, p$nc) + binom_ll(x$k_c1, x$n_c1, p$c1) + binom_ll(x$k_c2, x$n_c2, p$c2)
heldout_ll <- function(p, x) sum(item_loglik(p, x))

net_nll <- function(th, x, ...) {
  v <- -sum(item_loglik(pred_net(th, x, ...), x))
  if (is.finite(v)) v else 1e10
}

fit_net_from <- function(starts, x, ...) {
  fits <- lapply(starts, function(s) {
    nm <- optim(s, net_nll, x = x, ..., control = list(maxit = 3000))
    optim(nm$par, net_nll, x = x, ..., method = "BFGS", control = list(maxit = 300))
  })
  fits[[which.min(sapply(fits, `[[`, "value"))]]
}

fit_net5 <- function(x) {     # without Sem_acc and Length
  fit_net_from(list(c(.027, -1.8, log(.33), log(50), log(45)),
                    c(.03, -1.6, log(.4), log(1), log(37)),
                    c(.02, -1.8, log(.3), log(.1), log(50))), x)
}
fit_net6 <- function(x, base = fit_net5(x)) {
  fit_net_from(list(c(base$par, 0), c(base$par, 0.05), c(base$par, 0.15)), x)
}


# ---- Held-out splits ----

split_items <- function(seed) {    # the 78 test items of one 80/20 split
  set.seed(seed)
  sample(nrow(items), round(0.2 * nrow(items)))
}

vs_network <- function(heldout, net) {
  heldout %>%
    left_join(select(net, seed, net = test_LL), by = "seed") %>%
    group_by(model) %>%
    summarise(mean_heldout_LL = mean(test_LL), network_minus_this = mean(net - test_LL),
              splits_network_better = sum(net > test_LL), .groups = "drop")
}

# Socket workers (forked ones can crash glmer on macOS)
par_lapply <- function(X, FUN) {
  if (N_CORES <= 1) return(lapply(X, FUN))
  cl <- makePSOCKcluster(N_CORES)
  on.exit(stopCluster(cl))
  clusterEvalQ(cl, suppressPackageStartupMessages({ library(lme4); library(dplyr); library(tidyr) }))
  clusterExport(cl, ls(globalenv()), envir = globalenv())
  clusterApplyLB(cl, X, FUN)
}
