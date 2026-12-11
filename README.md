# Binomial order: data and code

Materials for "A familiar activation model of binomials predicts word order, including effects of priming".

- `binomials_all_trials.csv`: our data, one row per trial (914 participants, 389 binomials, 18,280 trials)
- `Morgan_Levy_2024_data_osf.csv`: Morgan & Levy's (2024) trial data, an unchanged copy of `data_osf.csv` from https://osf.io/82g7b/
- `main_analyses.R`: the analyses reported in the paper
- `SI_analyses.R`: the analyses that appear only in the Supplementary Information
- `setup.R`: data preparation and functions used by both scripts
- `Binomial_order_SI.docx`: Supplementary Information
- `Binomial_Order_Network.html`: the activation model to explore item by item; open it in a web browser

## Running the code

Set R's working directory to this folder (in RStudio: Session > Set Working Directory > To Source File Location), then
`source("main_analyses.R")` or `source("SI_analyses.R")`. Each takes one to two hours. Results are printed and saved in
`output/`. You need the packages lme4, dplyr, tidyr and readr. Tested with R 4.5.2 and lme4 2.0.1.

## Data

Participants were recruited on Prolific and are identified only by arbitrary numbers (P001 to P914). Each judged 20
binomials, either all in the neutral condition or all after a context sentence that mentioned one of the two words.

Columns: `pid`; `item_set` (Morgan & Levy's 325 items or our 64 new ones); `item_AB`, `WordA`, `WordB` (A is the
alphabetically first word); `item_number` (fixes the item order for the random held-out splits); `condition` (neutral,
A_primed, B_primed); `primed_word`; `chose_AB` (1 = chose "A and B"); `item_type` (novel = fewer than 10 estimated
lifetime exposures, conventional); `est_exposure_per300mil_AB`, `_BA`, `_total` (estimated lifetime exposures to each
order); `COCA_freq_WordA`, `COCA_freq_WordB`; `ML_item`, `ML_Corpus_biasAB`, `ML_ProdPrefAB`,
`ML_LogBinomialFreq.scaled`, `ML_n`, `ML_prop.chosenAB` (Morgan & Levy's item values, their items only);
`constraints_coded_by`; and the ten constraint codes `constraint_*AB` (Morgan & Levy's coding for their items, ours for
the new items; `constraint_LenAB` is Length, syllables of word B minus word A).

Morgan, E., & Levy, R. (2024). Productive knowledge and item-specific knowledge trade off as a function of frequency in
multiword expression processing. *Language, 100*(4), e195-e224.
