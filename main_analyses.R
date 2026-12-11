# Analyses reported in the paper, in the order they appear.
# SI table numbers are given where the SI shows the full model.
# Results are printed and saved in output/. Takes 1-2 hours.

source("setup.R")


# ---- Comparison with Morgan & Levy (2024): Figure 2, model (1), SI Tables A.1-A.2 ----

fig2 <- ml_ours %>% group_by(item_AB) %>% summarise(ours = mean(chose_AB), theirs = first(ML_prop.chosenAB))
cat("Figure 2: r =", round(cor(fig2$ours, fig2$theirs), 3), "over", nrow(fig2), "items\n")

m1_all_slopes <- glmer(chose_AB ~ Corpus_bias * BinomialFreq + ProdPref * BinomialFreq +
                         (1 + Corpus_bias * BinomialFreq + ProdPref * BinomialFreq || pid) + (1 | item),
                       ml_ours, binomial, control = ctrl)
cat("Model (1) with all five by-participant slopes is singular:", isSingular(m1_all_slopes), "\n")

m1_ours <- glmer(chose_AB ~ Corpus_bias * BinomialFreq + ProdPref * BinomialFreq +
                   (1 + ProdPref + Corpus_bias || pid) + (1 | item),
                 ml_ours, binomial, control = ctrl)
m1_theirs <- glmer(chose_AB ~ BinomialFreq * (ProdPref + Corpus_bias) +
                     (BinomialFreq * (ProdPref + Corpus_bias) || subj) + (1 | item),
                   ml_theirs, binomial, control = ctrl)
save_table(bind_rows(tidy_glmer(m1_ours, "our data"), tidy_glmer(m1_theirs, "Morgan & Levy's data")),
           "Table_A1_model1.csv")

m_pooled <- glmer(y ~ Dataset * BinomialFreq * (ProdPref + Corpus_bias) +
                    (BinomialFreq * (ProdPref + Corpus_bias) || subj) + (1 | item),
                  pooled, binomial, control = ctrl)
save_table(tidy_glmer(m_pooled, "both data sets"), "Table_A2_pooled.csv")


# ---- Model (2): neutral condition, all 389 items (SI Table A.3) ----

m2 <- glmer(chose_AB ~ BinomialFreq * (WordFreqDiff + Corpus_bias) + Sem_acc + Length +
              (BinomialFreq * (WordFreqDiff + Corpus_bias) + Sem_acc + Length || pid) + (1 | item_AB),
            neutral_trials, binomial, control = ctrl)
save_table(tidy_glmer(m2, "model (2)"), "Table_A3_model2.csv")


# ---- Model (3): all trials (SI Table A.4) ----

m3 <- fit_all_slopes(M3_TERMS, trials)
save_table(tidy_glmer(m3, "model (3)"), "Table_A4_model3.csv")

added <- bind_rows(par_lapply(c("Prime:BinomialFreq", "Prime:Sem_acc", "Prime:Length"), function(term) {
  s <- coefs(fit_all_slopes(c(M3_TERMS, term), trials))
  tibble(added_to_model3 = pretty_term(term), estimate = s[term, "estimate"], SE = s[term, "SE"], p = s[term, "p"])
}))
save_table(added, "model3_added_interactions.csv")


# ---- Priming the preferred vs. dispreferred order (SI Tables A.5-A.8, Figure 3) ----

# Preferred order = the one chosen more often in the neutral condition. Of the 12 items split 50/50,
# a coin toss made "A and B" preferred for these four and "B and A" for the other eight.
TIES_AB <- c("Christmas and Easter", "concrete and steel", "location and size", "Kansas and Texas")

preferred <- raw_trials %>%
  filter(condition == "neutral") %>%
  group_by(item_AB) %>%
  summarise(p_AB = mean(chose_AB), .groups = "drop") %>%
  mutate(pref_AB = if_else(p_AB == .5, item_AB %in% TIES_AB, p_AB > .5))
stopifnot(sum(preferred$p_AB == .5) == 12, all(TIES_AB %in% preferred$item_AB[preferred$p_AB == .5]))

pref_trials <- raw_trials %>%
  inner_join(select(preferred, item_AB, pref_AB), by = "item_AB") %>%
  mutate(y = ifelse(pref_AB, chose_AB, 1 - chose_AB),
         cond = case_when(condition == "neutral" ~ "neutral",
                          (condition == "A_primed") == pref_AB ~ "congruent",
                          TRUE ~ "incongruent"),
         type = factor(item_type, c("conventional", "novel")),
         item = item_AB,
         lexpo = log10(est_exposure_per300mil_total + 1),
         prime = case_when(cond == "congruent" ~ .5, cond == "incongruent" ~ -.5, TRUE ~ 0),
         novel = as.numeric(type == "novel"))
primed <- filter(pref_trials, cond != "neutral") %>%
  mutate(primeA = if_else(condition == "A_primed", .5, -.5))

m_exposure <- glmer(y ~ prime * lexpo + (1 + prime | pid) + (1 + prime | item), primed, binomial, control = ctrl)
m_a5 <- glmer(y ~ prime * (lexpo + novel) + (1 + prime | pid) + (1 + prime | item), primed, binomial, control = ctrl)
m_a6 <- glmer(y ~ prime * novel + (1 + prime | pid) + (1 + prime | item), primed, binomial, control = ctrl)
m_a7 <- glmer(chose_AB ~ primeA * novel + (1 + primeA || pid) + (1 + primeA || item), primed, binomial, control = ctrl)
save_table(tidy_glmer(m_exposure, "Prime x exposure"), "priming_by_exposure.csv")
save_table(tidy_glmer(m_a5, "Prime x (exposure + item type)"), "Table_A5_priming_exposure_and_type.csv")
save_table(tidy_glmer(m_a6, "Prime x item type"), "Table_A6_priming_by_type.csv")
save_table(tidy_glmer(m_a7, "Prime x item type, alphabetical coding"), "Table_A7_priming_by_type_alphabetical.csv")

# Item means (%) with all neutral responses as the baseline, with 95% CIs over items
item_means <- pref_trials %>%
  group_by(type, item, cond) %>%
  summarise(p = 100 * mean(y), .groups = "drop") %>%
  pivot_wider(names_from = cond, values_from = p) %>%
  mutate(rise = congruent - neutral, drop = neutral - incongruent)
means_full <- item_means %>%
  pivot_longer(c(neutral, congruent, incongruent, rise, drop), names_to = "measure") %>%
  group_by(type, measure) %>%
  summarise(items = n(), mean = mean(value), lower = t.test(value)$conf.int[1], upper = t.test(value)$conf.int[2],
            .groups = "drop")
save_table(means_full, "item_means_full_baseline.csv")

# Split-half baseline: a random half of the neutral participants defines each item's preferred order and
# the other half gives its baseline, averaged over 500 random splits
primed_rates <- primed %>%
  group_by(type, item) %>%
  summarise(pA = mean(chose_AB[condition == "A_primed"]), pB = mean(chose_AB[condition == "B_primed"]), .groups = "drop")
neutral_resp <- filter(pref_trials, cond == "neutral") %>% arrange(type, pid, item)
neutral_people <- distinct(neutral_resp, type, pid)

set.seed(20261113)
one_split <- function(s) {
  halves <- neutral_people %>%
    group_by(type) %>%
    mutate(h = sample(rep(1:2, length.out = n()))) %>%
    ungroup()
  by_item <- neutral_resp %>%
    inner_join(halves, by = c("type", "pid")) %>%
    group_by(type, item) %>%
    summarise(def = mean(chose_AB[h == 1]), base = mean(chose_AB[h == 2]), .groups = "drop") %>%
    filter(!is.na(def), !is.na(base)) %>%
    mutate(prefA = if_else(def == .5, runif(n()) < .5, def > .5))
  primed_rates %>%
    inner_join(by_item, by = c("type", "item")) %>%
    mutate(neutral = if_else(prefA, base, 1 - base),
           congruent = if_else(prefA, pA, 1 - pB),
           incongruent = if_else(prefA, pB, 1 - pA))
}
split_means <- bind_rows(lapply(1:500, one_split)) %>%
  group_by(type, item) %>%
  summarise(across(c(neutral, congruent, incongruent), ~ 100 * mean(.x)), .groups = "drop") %>%
  mutate(rise = congruent - neutral, drop = neutral - incongruent)
means_split <- split_means %>%
  group_by(type) %>%
  summarise(across(c(neutral, congruent, incongruent, rise, drop), mean))
save_table(means_split, "item_means_split_half_baseline.csv")

t_tests <- list(
  rise_novel_vs_conventional = t.test(rise ~ type, data = split_means),
  drop_novel_vs_conventional = t.test(drop ~ type, data = split_means),
  drop_vs_rise_conventional = with(filter(split_means, type == "conventional"), t.test(drop, rise, paired = TRUE)),
  drop_vs_rise_novel = with(filter(split_means, type == "novel"), t.test(drop, rise, paired = TRUE)))
save_table(tibble(test = names(t_tests),
                  t = sapply(t_tests, function(x) unname(x$statistic)),
                  df = sapply(t_tests, function(x) unname(x$parameter)),
                  p = sapply(t_tests, function(x) x$p.value)),
           "Table_A8_t_tests.csv")

# Preferred order after incongruent priming, against 50%
incongruent_vs_50 <- bind_rows(lapply(c("novel", "conventional"), function(ty) {
  x <- filter(pref_trials, type == ty, cond == "incongruent")
  m <- glmer(y ~ 1 + (1 | pid) + (1 | item), x, binomial, control = ctrl)
  if (any(!grepl("singular", m@optinfo$conv$lme4$messages))) m <- glmer(y ~ 1 + (1 | pid) + (1 | item), x, binomial, nAGQ = 0)
  tidy_glmer(m, ty)
}))
save_table(incongruent_vs_50, "Table_A8_incongruent_vs_50.csv")


# ---- Activation model (Tables 1-3; SI Table A.9) ----

net <- fit_net6(items)
th <- net$par
save_table(tibble(parameter = c("f", "b0", "b1", "q", "k", "a"),
                  value = c(th[1], th[2], exp(th[3]), exp(th[4]), exp(th[5]), th[6])),
           "Table1_network_parameters.csv")

# 5-fold cross-validated correlations with the item proportions (seed 2027)
set.seed(2027)
fold <- sample(rep(1:5, length.out = nrow(items)))
folds <- par_lapply(1:5, function(k) {
  test <- fold == k
  train <- filter(trials, !item_AB %in% items$item_AB[test])
  list(net = pred_net(fit_net6(items[!test, ])$par, items[test, ]),
       reg = pred_reg(fit_all_slopes(M3_TERMS, train), items[test, ]))
})
cv <- list(net = list(nc = numeric(nrow(items)), c1 = numeric(nrow(items)), c2 = numeric(nrow(items))))
cv$reg <- cv$net
for (k in 1:5) for (mod in c("net", "reg")) for (cnd in c("nc", "c1", "c2")) {
  cv[[mod]][[cnd]][fold == k] <- folds[[k]][[mod]][[cnd]]
}
cv_r <- function(p) c(cor(p$nc, items$p_nc), cor(p$c1, items$p_c1), cor(p$c2, items$p_c2))

# Held-out log-likelihood over 10 random 80/20 splits
heldout <- bind_rows(par_lapply(1:10, function(seed) {
  test_i <- split_items(seed)
  test <- items[test_i, ]
  train <- filter(trials, !item_AB %in% test$item_AB)
  n <- fit_net6(items[-test_i, ])
  m <- fit_all_slopes(M3_TERMS, train)
  g <- glm(M3_FIXED, data = train, family = binomial)
  tibble(seed,
         model = c("network", "regression (3)", "regression (3), fixed effects only", "regression (3), refit as glm"),
         test_LL = c(heldout_ll(pred_net(n$par, test), test),
                     heldout_ll(pred_reg(m, test), test),
                     heldout_ll(pred_fixed(fixef(m), M3_FIXED, test), test),
                     heldout_ll(pred_fixed(coef(g), M3_FIXED, test), test)))
}))
save_table(pivot_wider(heldout, names_from = model, values_from = test_LL), "Table_A9_heldout_by_split.csv")

table3 <- vs_network(heldout, filter(heldout, model == "network")) %>%
  left_join(tibble(model = c("network", "regression (3)"),
                   logLik_all_items = c(-net$value, heldout_ll(pred_reg(m3, items), items)),
                   r_5fold_neutral = c(cv_r(cv$net)[1], cv_r(cv$reg)[1]),
                   r_5fold_A_primed = c(cv_r(cv$net)[2], cv_r(cv$reg)[2]),
                   r_5fold_B_primed = c(cv_r(cv$net)[3], cv_r(cv$reg)[3])),
            by = "model")
save_table(table3, "Table3_network_vs_regression.csv")


# ---- Word frequency folded into one term, as in Morgan & Levy's ProdPref ----
# ProdPref (log-odds) = L_acc + c x WordFreqDiff, with c from Morgan & Levy's Freq weight or from our neutral choices.
# Network: the prime shifts ProdPref by p log-odds (5 parameters). Regression (3): ProdPref replaces WordFreqDiff,
# Sem_acc and Length. Same 10 splits; compared with the models that keep word frequency separate.

ml_c <- w[["constraint_FreqAB"]] * coef(lm(constraint_FreqAB ~ WordFreqDiff, data = items[is_ml, ]))[[2]]
our_c <- function(train) {
  x <- filter(train, condition == "neutral") %>% mutate(L_acc = items$L_acc[match(item_AB, items$item_AB)])
  b <- coef(glm(chose_AB ~ L_acc + WordFreqDiff, data = x, family = binomial))
  b[["WordFreqDiff"]] / b[["L_acc"]]
}
fold_freq <- function(x, cc) {
  x$PP <- items$L_acc[match(x$item_AB, items$item_AB)] + cc * x$WordFreqDiff
  x$WordFreqDiff <- plogis(x$PP) - .5
  if ("Prime" %in% names(x)) x$PrimedWordFreqDiff <- sign(x$Prime) * x$WordFreqDiff
  x
}
run_folded <- function(x, th, prime) {    # th = c(s, b0, log b1, p, log k)
  s <- th[1]; b0 <- th[2]; b1 <- exp(th[3]); p <- th[4]; k <- exp(th[5])
  pp <- x$PP + p * (prime == "A") - p * (prime == "B")
  act <- settle(cbind(NET$rest + s * pp / 2, NET$rest - s * pp / 2, NET$rest), exp(b0 + b1 * x$zAB), exp(b0 + b1 * x$zBA))
  plogis(k * (act[, 1] - act[, 2]))
}
fit_folded <- function(x, cc) {
  fit_net_from(lapply(c(.5, 1.5, 4), function(m) c(net$par[1] / cc, net$par[2:3], m * cc, net$par[5])), x, run = run_folded)
}

jobs <- expand.grid(seed = 1:10, weight = c("Morgan & Levy's weight", "weight from our data"), stringsAsFactors = FALSE)
folded <- bind_rows(par_lapply(seq_len(nrow(jobs)), function(j) {
  seed <- jobs$seed[j]
  test_i <- split_items(seed)
  test <- items[test_i, ]
  train <- filter(trials, !item_AB %in% test$item_AB)
  cc <- if (jobs$weight[j] == "Morgan & Levy's weight") ml_c else our_c(train)
  n <- fit_folded(fold_freq(items[-test_i, ], cc), cc)
  m <- fit_all_slopes(M3_TERMS_NO_SEM_LEN, fold_freq(train, cc))
  tibble(seed, weight = jobs$weight[j], c = cc, model = c("network", "regression (3)"),
         test_LL = c(heldout_ll(pred_net(n$par, fold_freq(test, cc), run = run_folded), test),
                     heldout_ll(pred_reg(m, fold_freq(test, cc)), test)))
}))
save_table(folded %>%
             left_join(select(heldout, seed, model, separate = test_LL), by = c("seed", "model")) %>%
             group_by(weight, model) %>%
             summarise(mean_heldout_LL = mean(test_LL), folded_minus_separate = mean(test_LL - separate),
                       splits_folded_worse = sum(test_LL < separate), .groups = "drop"),
           "word_frequency_folded_heldout.csv")


# ---- Idioms (Table 4) ----
# The idiom's first word gets the prime's extra uses in every condition; no new parameter.

IDIOMS <- c("day and age", "arts and crafts", "flesh and blood", "odds and ends", "trial and error",
            "law and order", "rock and roll", "twists and turns")
reversed <- sub("(.*) and (.*)", "\\2 and \\1", IDIOMS)
items$idiom_A <- as.numeric(items$item_AB %in% IDIOMS)
items$idiom_B <- as.numeric(items$item_AB %in% reversed)
stopifnot(sum(items$idiom_A + items$idiom_B) == 8)

net_idiom <- fit_net_from(lapply(c(0, -.5, .5), function(d) net$par + c(0, 0, 0, d, 0, 0)), items, idiom = TRUE)

i <- which(items$idiom_A + items$idiom_B > 0)
first <- items$idiom_A[i] == 1
in_idiom_order <- function(p) {
  100 * tibble(neutral = ifelse(first, p$nc[i], 1 - p$nc[i]),
               first_word_primed = ifelse(first, p$c1[i], 1 - p$c2[i]),
               second_word_primed = ifelse(first, p$c2[i], 1 - p$c1[i]))
}
table4 <- bind_rows(lapply(list(people = list(nc = items$p_nc, c1 = items$p_c1, c2 = items$p_c2),
                                `activation model` = pred_net(net$par, items),
                                `with idiom boost` = pred_net(net_idiom$par, items, idiom = TRUE)),
                           function(p) tibble(idiom = coalesce(IDIOMS[match(items$item_AB[i], IDIOMS)],
                                                               IDIOMS[match(items$item_AB[i], reversed)]),
                                              in_idiom_order(p))),
                    .id = "source") %>%
  arrange(match(idiom, IDIOMS))
save_table(table4, "Table4_idioms.csv")
save_table(tibble(model = c("activation model", "with idiom boost"), logLik_all_items = -c(net$value, net_idiom$value)),
           "idiom_boost_fit.csv")
