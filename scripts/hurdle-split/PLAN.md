# hurdle-split: CML for a presence/severity split of a polytomous scale

Requested 2026-12-19 from the rasch_discrLD work (zero-inflated symptom
scales). Scope decided by the user the same day:

- **rasch_discrLD paper:** no hurdle modelling. The per-item and per-scale
  share of zero responses is reported, used as a covariate in the concordance
  model, and named as a limitation (zero inflation as a third explanation of
  over- and underfit, besides local dependence and discrimination).
- **Separate paper:** the hurdle split as a method. This study is its first
  step: verify the claim below before putting any weight on the split.

## Claim being checked

Split each item into presence (0 vs > 0, Rasch model) and severity (the
responses above 0 minus 1, partial credit model, zeros set to missing). Under
a hurdle PCM, given the person, which items are positive does not depend on
the severity responses, so conditioning on that pattern leaves a PCM for the
severity part. CML estimates of both parts are then consistent whatever the
correlation between the presence and severity traits. The same factorisation
holds for an ordinary PCM, where P(Y = y | Y > 0) is a PCM in categories 1..m
with thresholds 2..m (the presence part then has no Rasch truth).

## Design (hurdle_split_sim.R)

36 cells: DGP (hurdle rho = .5, hurdle rho = .9, ordinary PCM) × k (6, 9) ×
n (500, 1000) × zero share (about 10%, 30%, 55% of all responses), 4
categories. 1000 replications per cell.

Why these zero shares: in the 70 rasch_discrLD datasets the share of
responses in the lowest category (after keying) has median 14.4% and mean
25.7%, but it is bimodal. The symptom scales (BDI, EPDS, BDI-II, BAI, CES-D,
GAD-7, ISI, PHQ-9) have 43-60% at scale level and about 18-90% per item; the
other scales have 2-17%, and there the lowest category means disagreement, not
absence, so a hurdle split is not meaningful for them. 30% and 55% bracket the
symptom scales; 10% checks the presence part with few zeros.

- Hurdle: presence locations on [-2, 2] (at 55% about 19-88% zeros per item),
  P(Y > 0) = plogis(theta_p - delta); severity locations on [-1, 1],
  thresholds loc -/+ 0.6; (theta_p, theta_s) bivariate normal, SD 1, means
  (mu, 0), mu = 3.09, 1.26, -0.30.
- PCM: locations on [-2, 2], thresholds loc - 0.8, loc, loc + 0.8,
  theta ~ N(mu, 1), mu = 1.42, -0.10, -1.49.
- mu found by root finding on the expected zero share (9 items).
- Severity fit drops persons with fewer than two positive responses (no CML
  information, and psychotools::pcmodel errors on them).

Outcomes: item locations (itempar, mean 0) of both parts with bias, empirical
SE, model SE, SE ratio (Morris et al. 2019) and 95% Wald coverage, and bias of
the severity thresholds.

Not covered: item fit or local dependence in the split. iarm::out_infit()
refits a model with missing responses on complete cases only (persons with
every item above zero), so infit and Q3 for the severity part need an
implementation that handles missing responses. That is a task for the
separate paper.

## Running

Smoke passed in the container on 2026-12-19 for the 36-cell design (20
replications per cell, 1.3 min on 4 cores). Full run on the host, from the rasch_book folder:

```
LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript scripts/hurdle-split/hurdle_split_sim.R --cores=10 \
  > results/hurdle-split/run.log 2>&1 &
# about 30-45 min
LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 Rscript scripts/hurdle-split/summarise_hurdle_split.R
```

Per-cell folders, smoke files and the log are ignored by `.gitignore`;
`hurdle_split_summary.rds` and its dated copy are tracked.

## Log

- 2026-12-19: scripts written, smoke passed. PCM person means changed to 0
  and -1.6 so the control's zero shares (about 24% and 59%) match the hurdle
  cells (about 31% and 60%). Not yet run on the host.
- 2026-12-19: design widened (user): three zero-share levels (10/30/55%)
  instead of two, presence and PCM locations on [-2, 2] so per-item zero
  shares vary as in real symptom scales. 36 cells. Smoke: realised shares
  within 1 percentage point of target; hurdle cells never redrawn; PCM cells
  at 10% and 55% need redraws (mean up to 3.5, max 13 draws) because extreme
  items leave a category unused, so those cells describe datasets with every
  category used. Presence-part bias at 10% looked larger in the smoke (max
  .23, MCSE .11, 20 reps): watch in the full run.
- 2026-12-19: full run done on the host (36 cells, 1000 replications;
  997-1000 usable). Read in the container from hurdle_split_summary.rds.
  - Hurdle cells, severity part (locations and thresholds): max |bias| .03
    (locations) and .07 (thresholds, hurdle50 at 55%); SE ratio 0.94-1.08;
    coverage 92.9-96.8%. Results do not depend on rho (.5 or .9).
  - Hurdle cells, presence part: max |bias| .03 at 30% and 55%. At 10% the
    easiest item (truth -2, about 5 zeros expected at n = 500) has mean bias
    down to -.09 (median estimate -2.00): a skewed sampling distribution from
    few zeros, shrinking with n. SE ratio 0.91-1.04 except one item (1.96,
    hurdle90 k6 n500, one replication with SE > 5).
  - PCM control, severity part: fine at 10% and 30% after dropping 0-3
    degenerate replications (max SE > 5): |bias| <= .05, SE ratio .95-1.05.
    At 55% it fails: 8-76 degenerate replications per cell, |bias| up to .32
    (all replications) and SE ratios up to 75. Cause: the control's thresholds
    sit far above the persons (mu = -1.49, item 9 thresholds 1.2/2/2.8), so
    the top category gets about 0.4 expected responses per 500. That is a
    sparse-category problem of the control design, which probably also hits a full
    PCM fit of the same data (not checked); it is not evidence against the split.
- 2026-12-22: full-data PCM check (check_full_pcm.R, run in the container,
  about 9 min on 4 cores; results/hurdle-split/check_full_pcm.rds plus dated
  copy). Replays the exact control datasets of the main run (verified: same
  attempts, zero share and n_sev for a replayed replication) and fits an
  ordinary PCM to the full 0-3 data.
  - 55%: the full-data PCM fails too. Degenerate replications (max SE > 5)
    6-45 per cell (severity part 8-76), max |bias| .05-.20 (severity
    .08-.32), worst on the hardest item. Its top category has a median of 1
    response per dataset at n = 500 and at n = 1000. So the failure is
    the sparse top category, which the split makes somewhat worse (fewer
    persons, the same single top response).
  - 10%: the full-data PCM is worse than the severity part (4-38 degenerate
    replications against 0-3, |bias| up to .24; one cell has non-finite SEs,
    so its SE ratio and coverage are NA), because the bottom category is
    sparse on the easiest items and the severity part does not use that category.
  - 30%, n = 1000: both fits recover the locations (|bias| <= .025, SE
    ratio .94-1.04).
  - Conclusion: the control at 55% (and the full fit at 10%) describes
    sparse categories, not the split. For the hurdle paper, either redesign
    the control so every category is filled (e.g. thresholds centred on the
    persons) or report it as the sparse-category case.
