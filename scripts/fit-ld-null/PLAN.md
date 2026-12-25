# fit-ld-null: item fit and local dependence under the Rasch model

Planned chapter for a new "Local dependence" part of rasch_book (part is
commented out in `_quarto.yml` until the chapter is promoted). Requested
2026-12-18 for the rasch_discrLD paper (`paper_writing/rasch_discrLD`), which
cites the chapter for the joint null instead of carrying it in the paper.

## Question

When the data follow the Rasch (partial credit) model, are an item's fit
statistic and the strength of its local dependence associated within a
dataset? If so, an observed association in real data has to be referred to a
null that carries it, not to independence.

## Theory (to be checked, not assumed)

With maximum-likelihood person estimates the raw residuals of each person sum
to zero, so for any item the sum of its residual covariances with the other
items is about minus its own residual variance. An item that overfits by chance
has a smaller residual variance and so less negative residual correlations (Q3)
with the others. Prediction: a negative infit-Q3 association under the null,
strongest for the item's MEAN Q3, carried into its maximum Q3, and not lost as
n grows because a rank correlation is scale-free. Partial gamma conditions on
the rest score instead of theta and should be less exposed.

## Statistics (functions.R)

Same computation as the easyRasch2 functions: infit (iarm::out_infit on
psychotools::pcmodel), item-restscore observed minus expected gamma
(iarm::item_restscore), Q3 (easyRasch2:::.q3_residual_matrix, CML), partial
gamma in both rest-score directions (easyRasch2:::.partgam_ld_gamma).
Association per dataset = Spearman correlation across items of the fit
statistic with the item's largest pair statistic, raw and centred on each
item's and pair's null mean. Primary pair: infit x Q3 (the paper's primary
statistics). Sensitivity: infit x PG, item-restscore x Q3, item-restscore x PG.

## Study 1: the null itself

12 cells: k (5, 10, 20) x n (300, 800) x person mean (0, 1.5), 4 categories,
item locations on [-1.5, 1.5], thresholds at location +/- 0.8, persons N(mu, 1).
2000 replications per cell, no inner bootstrap. Raw statistics are kept per
replication, so summaries can change without a re-run. Also gives the null of
the partial gamma direction asymmetry (gA - gB) per pair.

## Study 2: calibration of the per-dataset joint bootstrap test

4 cells: k (5, 10) x n = 800 x person mean (0, 1.5). 500 replications, each with
a joint bootstrap of 500 simulated datasets from that dataset's own estimates
(CML thresholds, resampled WLE person locations: the "resample" DGP). One-sided
and two-sided p-values, rejection rate at alpha = .05 with Monte Carlo SEs.

## Running

Smoke tests passed in the container on 2026-12-18 (easyRasch2 1.5.0.9001):
Study 1 at 20 replications per cell (23 s), Study 2 at 8 replications x B = 50
(1 min). Timing per replication: about 0.05 s (k = 5), 0.16 s (k = 10),
0.7 s (k = 20) on one core.

Host, from the rasch_book folder:

```
LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript scripts/fit-ld-null/study1_null.R --cores=10 \
  > results/fit-ld-null/study1_run.log 2>&1 &
# about 45 min
LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 Rscript scripts/fit-ld-null/summarise_study1.R

LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript scripts/fit-ld-null/study2_calibration.R --cores=10 \
  > results/fit-ld-null/study2_run.log 2>&1 &
# about 4 h
LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 Rscript scripts/fit-ld-null/summarise_study2.R
```

Per-cell folders, smoke files and logs are ignored by `.gitignore`; the
summaries (`study1_summary.rds`, `study2_summary.rds` and dated copies) are
tracked. Both runs skip finished cells on restart.

## Log

- 2026-12-18: design agreed with the user (Study 1 + Study 2), scripts written,
  smoke tests passed. Not yet run on the host. Write-up (.qmd) not started.
- 2026-12-18: Study 1 run on the host (easyRasch2 1.4.0.9019), 2000
  replications per cell, all 12 cells. Checked in the container: max Monte
  Carlo SE of a cell mean .011. 19 replications lost in k = 20, n = 300,
  mu = 1.5 (a category still empty after 20 redraws); in the mistargeted
  n = 300 cells the mean number of draws was 2.0-4.4, so the kept datasets
  are selected on all categories being observed (state in the chapter).
  Fixed summarise_study1.R: attempts are in stats$attempts (was NA).
  First reading: the null infit-LD correlation is negative in every cell, for
  Q3 and for partial gamma alike (the prediction that partial gamma is less
  exposed is not supported); it shrinks with k, not with n. Study 2 not run.
- 2026-12-18: both machines to use the CRAN release easyRasch2 1.5.0
  (user). functions.R now stops on any other version. Container switched
  from 1.5.0.9001 to 1.5.0. Study 1 (host, 1.4.0.9019) stands: git diff
  1.4.0.9019 -> 1.5.0 touches only R/person_change.R and R/reliability.R,
  none of the code used here.
- 2026-12-19: Study 2 done on the host (500 reps, B = 500, easyRasch2 1.5.0:
  the version guard in functions.R predates the run start). 11 of 500 outer
  replications failed in k05_n800_mu15: .wle_theta_pool() stops when a
  category is used only by extreme scorers, so the bootstrap test is
  undefined for 2.2% of such datasets (state in the chapter). Summarised to
  study2_summary.rds (+ dated). Two-sided rejection rates 1.4-6.2% (MCSE
  0.5-1.1 pp): conservative at k = 5 (8 of 9 statistics below 5 - 2 MCSE in
  both targeting cells), within 2 MCSE of 5% in all 18 at k = 10. One-sided
  1.2-7.4%; two above 5 + 2 MCSE, both k = 10, mu = 1.5. Mean observed rho
  within .05 of the mean bootstrap rho in every cell. Likely cause of the
  k = 5 conservatism, not yet checked: Spearman over 5 items takes 21
  values, so ties between observed and bootstrap rho are common and the
  (1 + #)/(B + 1) p-values count them on both sides.
- 2026-12-19: tie explanation checked from the saved p-values (no new
  simulation): #ties = (p_lower + p_upper)(B + 1) - 2 - B. Bootstrap rho tied
  with the observed rho: 2.6-6.5% of B at k = 5 (0-36 of 500 per replication),
  0.2-1.1% at k = 10. With mid-p (ties counted half), two-sided rejection at
  k = 5 goes from 1.4-4.6% to 3.0-6.2% (mu 0) and 1.8-3.9% to 3.9-5.3%
  (mu 1.5); k = 10 barely moves. Ties explain the k = 5 conservatism.
  Check script: session scratchpad ties.R (not kept); logic is three lines.
- 2026-12-19: mid-p adopted as the primary p-value for the fit-LD test,
  Spearman kept (user). Refs: Agresti 2001 (Stat Med), Agresti & Gottard
  2007 (CSDA), Agresti, Giordano & Gottard 2022 (JQE), all in articles/.
  functions.R: mc_p_from_counts() (observed value counts as half a tie, so
  the one-sided mid-p values sum to 1) and mc_counts_from_p() (exact
  reconstruction from the saved ordinary p-values; checked against stored
  mid-p on a fresh smoke run: max difference 0). study2_calibration.R now
  saves p_mid_lower/p_mid_upper; the host cells need no rerun.
  summarise_study2.R reports mid_* (primary), ord_* and tie_pct.
  Mid-p two-sided rates: k = 5 3.2-6.4% (ordinary 1.4-4.6%), k = 10
  3.6-6.8% (ordinary 3.4-6.2%), MCSE about 1 pp. One-sided mid-p 2.0-7.6%.
  Chapter: report both, with the tie share; cite Agresti for mid-p and
  state that the Monte Carlo form is ours. The 11 undefined datasets
  (k5 mu1.5) stay as noted above.
- 2026-12-19: chapter written, chapters/fit-ld-null.qmd, added to
  _quarto.yml under a new "Local dependence" part. Every number in the text
  is computed inline from study1_summary.rds / study2_summary.rds. New
  references in references.bib (checked against the PDFs in articles/):
  yen1984, christensen2017, kreiner2004, agresti2001, agresti2007.
  Rendered in the container (C.UTF-8): the freeze holds container output, so
  render the file on its own on the host before committing. Checks made while
  writing: partial gamma is more negative than uncentred Q3 in 11 of 12 cells
  but LESS negative than centred Q3 at k = 5; partial gamma moves with
  targeting by up to .07 and centring does not remove it; equal Spearman
  values compare equal in floating point (k = 5: 21 distinct values, k = 10:
  154, more when the data have ties, e.g. two items sharing their max pair),
  so the tie shares are exact. Not added: a NEWS.md entry (book NEWS is
  written per release).
- 2026-12-22: chapter reviewed and set to status preliminary (user). Numbers agreed
  with the summary files. Text changes: statistics share the responses, not the
  residuals (partial gamma and item-restscore use none); the summary no
  longer says sample size matters less than the number of items (untrue for
  uncentred Q3 in the mistargeted cells); partial gamma named as dependent on
  targeting; one-sided mid-p rates outside the Monte Carlo range reported
  (9 of 72); bootstrap means compared with Study 1 (max difference .02);
  "only data CML can fit" removed; new interpretation paragraph: rejection does
  not separate LD from unequal discrimination, which was not simulated.
  Open for rasch_discrLD: how often the test rejects under a 2PL/GPCM without
  LD.
- 2026-12-25: chapter audited. Study 1 and 2 summaries recomputed from the cell
  files with separate code (agree to rounding error). Corrected here: Spearman
  over k = 5 items takes 50-59 distinct values per Study 1 cell (infit x max
  Q3), not 21 as noted on 2026-12-19, because the two items in the pair with
  the largest value always tie. Study 1 took about 35 minutes, not 45. Wording
  and alt text corrected, and Q3 is written $Q_3$ in the chapter. No result
  changed.
