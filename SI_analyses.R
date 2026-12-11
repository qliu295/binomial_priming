# Analyses that appear only in the SI. The SI tables for the models in the paper come from main_analyses.R.
# Results are printed and saved in output/. Takes 1-2 hours.

source("setup.R")


# ---- Table A.2, note: adding by-item-by-dataset intercepts ----

m_pooled_items <- glmer(y ~ Dataset * BinomialFreq * (ProdPref + Corpus_bias) +
                          (BinomialFreq * (ProdPref + Corpus_bias) || subj) + (1 | item) + (1 | item:ds),
                        pooled, binomial, control = ctrl)
save_table(tidy_glmer(m_pooled_items, "both data sets, + (1 | item:dataset)"), "Table_A2_robustness.csv")


# ---- Table A.10: regression built down from all interactions ----
# Drop the least reliable term while its p > .05, never one that is part of a remaining interaction;
# then refit the selected terms with a by-participant slope for each.

main4 <- c("Prime", "Corpus_bias", "WordFreqDiff", "BinomialFreq")
kept <- c(unlist(lapply(1:4, function(k) apply(combn(main4, k), 2, paste, collapse = ":"))),
        "Prime:PrimedWordFreqDiff", "Novel", "Prime:Novel", "Sem_acc", "Length",
        "Sem_acc:BinomialFreq", "Length:BinomialFreq", "Prime:Sem_acc", "Prime:Length")
steps <- list()
repeat {
  m <- glmer(as.formula(paste("chose_AB ~", paste(kept, collapse = " + "), "+ (1 + Prime || pid) + (1 | item_AB)")),
             data = trials, family = binomial, control = ctrl)
  s <- coefs(m)
  pvals <- setNames(s[, "p"], sapply(rownames(s), canonical))[sapply(kept, canonical)]
  names(pvals) <- kept
  removable <- kept[sapply(kept, function(x) {
    !any(sapply(setdiff(kept, x), function(y) all(term_vars(x) %in% term_vars(y))))
  })]
  worst <- removable[which.max(pvals[removable])]
  steps[[length(steps) + 1]] <- tibble(step = length(steps) + 1, terms = length(kept), least_reliable = pretty_term(worst),
                                       p = pvals[[worst]], removed = pvals[[worst]] > .05)
  cat("step", length(steps), ":", pretty_term(worst), "p =", round(pvals[[worst]], 3), "\n")
  if (pvals[[worst]] <= .05) break
  kept <- setdiff(kept, worst)
}
builddown_terms <- kept
save_table(bind_rows(steps), "Table_A10_selection_steps.csv")

m_builddown <- fit_all_slopes(builddown_terms, trials)
save_table(tidy_glmer(m_builddown, "build-down regression"), "Table_A10_builddown.csv")


# ---- Table A.11: non-interactive network ----
# Its likelihood has many local optima, so it gets five starts.

starts_ni <- list(c(.75, 1.6, log(.17), log(44), 0, .3),
                  c(.027, -0.1, log(.39), log(100), log(39), .013),
                  c(.03, -1.0, log(.4), log(50), log(20), .02),
                  c(.05, 0.5, log(.3), log(20), log(60), .01),
                  c(.02, -0.5, log(.5), log(200), log(10), .03))
fit_ni <- function(x) fit_net_from(starts_ni, x, interactive = FALSE)

net <- fit_net6(items)
ni <- fit_ni(items)
th <- ni$par
save_table(tibble(parameter = c("f", "b0", "b1", "q", "k", "a"),
                  value = c(th[1], th[2], exp(th[3]), exp(th[4]), exp(th[5]), th[6])),
           "Table_A11_noninteractive_parameters.csv")

# Priming effect = mean over items of P("A and B" | A primed) - P("A and B" | B primed), in points
describe <- function(model, p, logLik) {
  priming <- function(ty) 100 * mean((p$c1 - p$c2)[items$type == ty])
  tibble(model, logLik, r_neutral = cor(p$nc, items$p_nc), r_A_primed = cor(p$c1, items$p_c1),
         r_B_primed = cor(p$c2, items$p_c2), priming_conventional = priming("conventional"),
         priming_novel = priming("novel"), novel_minus_conventional = priming_novel - priming_conventional)
}
save_table(bind_rows(describe("people", list(nc = items$p_nc, c1 = items$p_c1, c2 = items$p_c2), NA),
                     describe("interactive network", pred_net(net$par, items), -net$value),
                     describe("non-interactive network", pred_net(ni$par, items, interactive = FALSE), -ni$value)),
           "Table_A11_noninteractive_all_items.csv")


# ---- Held out, same 10 splits as in main_analyses.R: text under Table A.9, and Table A.11 ----

heldout <- bind_rows(par_lapply(1:10, function(seed) {
  test_i <- split_items(seed)
  test <- items[test_i, ]
  train <- filter(trials, !item_AB %in% test$item_AB)
  n5 <- fit_net5(items[-test_i, ])
  n6 <- fit_net6(items[-test_i, ], n5)
  tibble(seed,
         model = c("network", "network without Sem_acc and Length", "non-interactive network",
                   "regression (3) without Sem_acc and Length", "build-down regression"),
         test_LL = c(heldout_ll(pred_net(n6$par, test), test),
                     heldout_ll(pred_net(n5$par, test), test),
                     heldout_ll(pred_net(fit_ni(items[-test_i, ])$par, test, interactive = FALSE), test),
                     heldout_ll(pred_reg(fit_all_slopes(M3_TERMS_NO_SEM_LEN, train), test), test),
                     heldout_ll(pred_reg(fit_all_slopes(builddown_terms, train), test), test)))
}))
save_table(pivot_wider(heldout, names_from = model, values_from = test_LL), "heldout_SI_by_split.csv")

network <- filter(heldout, model == "network")
without <- filter(heldout, model == "network without Sem_acc and Length")
save_table(bind_rows(
  vs_network(filter(heldout, model != "regression (3) without Sem_acc and Length"), network),
  vs_network(filter(heldout, model == "regression (3) without Sem_acc and Length"), without) %>%
    mutate(model = paste(model, "(vs. network without them)"))),
  "heldout_SI_summary.csv")
