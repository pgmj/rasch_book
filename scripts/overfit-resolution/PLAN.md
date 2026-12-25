# overfit-resolution: can overfit caused by LD be told from a steep item?

Status: stage A run on the host 2026-12-23, results in the log.
Stage B has no code. Written for `paper_writing/rasch_discrLD/PLAN.md`, which
defines the procedure (superitems), its two paths (O: overfit and LD first, U:
underfit first) and the outcomes.

## Questions

1. When LD is the only cause of overfit, how often does the item wrongly end as
   "Remains"?
2. When the item is steeper than the others and has no LD, how often does it
   end as "Remains"?
3. When both are true, or several items are steep, what happens?
4. When an underfitting item is the cause, does the procedure notice?
5. Which path is right more often, and what is gained by requiring both to
   agree?

## Data generation

Partial credit model with four categories, item locations evenly spaced on
[-1.5, 1.5], thresholds at location -0.8, 0, +0.8, as in `fit-ld-null`.
Persons N(0, 1), n = 800. The focal item is the one closest to the middle, and
partners are its nearest neighbours in location.

- **Steep item:** generalized partial credit model with slope a > 1 for that
  item, thresholds unchanged.
- **Flat item:** the same with slope a < 1.
- **LD, uniform:** loglinear Rasch model in which every pair in the group gets the
  term lambda * x * y. The main form, also used for clusters of three.
- **LD, ridge:** loglinear, with extra agreement on the same category, the shape
  fitted to a real PHQ-9 pair in `rasch_q3fwer`.
- **LD, directed:** the location of the focal item is shifted by the response to
  its partner (Marais & Andrich, 2008).

In the two loglinear forms the total score is sufficient, so a superitem fits the
partial credit model. In the directed form it does not, which tests how much the
result depends on that. The loglinear forms keep each item's marginal
distribution as it is without LD.

Two forms are not used because they do not give overfit in a pair: a shared trait
(testlet, see Log) and a copula, which leaves each item's own response model
unchanged.

**Equal overfit across causes.** Slope and LD strength are set
so that the focal item's mean infit in the full scale is the same whatever the
cause: 0.85 (moderate) or 0.75 (strong). These are close to the quartiles of
the 51 overfitting items in the test run (0.75 and 0.84, median 0.81). The
calibration is repeated for each scale length. If a target cannot be reached,
that is reported. The slope of a flat item is set from its own infit, 1.25, the
median of the underfitting items in the test run.

## Scenarios

| # | Scenario | Correct outcome for the focal item |
|---|---|---|
| 0 | Rasch model holds | No overfit in the original scale |
| 1 | One dependent pair (uniform, ridge or directed) | Resolved, LD |
| 2 | Cluster of three dependent items | Resolved, LD |
| 3 | One steep item | Remains |
| 4 | Two steep items, no LD | Remains |
| 5 | Steep item that is also in a dependent pair | Remains |
| 6 | Steep item, and a dependent pair among the others | Remains |
| 7 | All slopes vary (SD of log slope 0.15 or 0.30) | Remains for the steepest item |
| 8 | One flat item, no LD | No item remains |
| 9 | A dependent pair and a flat item | Resolved, LD |
| 10 | Two separate dependent pairs | Resolved, LD |

Scenario 4 tests whether two steep items are flagged as dependent on each
other. In scenario 5 the slope alone gives the target infit, and LD is added.
In scenario 7 the infit targets do not apply. Scenario 8 tests whether a flat
item alone makes other items overfit. Scenarios 9 and 10 test the two paths
and the handling of several misfitting items. In scenarios 5, 6, 9 and 10 the LD
and slope values come from scenarios 1 and 3, so the focal item's infit differs
somewhat from the target.

## Stage A: signatures (small)

No bootstrap. 38 cells (19 per scale length, k = 7 and 10), 200 replications per
cell and 1000 in the Rasch scenario, which supplies the null distribution of
every statistic in every set. Each dataset is analyzed as the original scale and
after these changes (`make_sets()` in `functions.R`):

- focal item and its partners summed to a superitem, and for the cluster also with
  only one of the two partners
- focal item summed with an unrelated item
- partners removed, and unrelated items removed
- all LD absorbed and the flat item removed, in scenarios with other misfit

Questions:

1. Does a superitem bring overfit from LD back to fit in all three forms, while
   steep items keep overfitting?
2. How much does summing with an unrelated item weaken a steep item's overfit?
3. Does the direction of partial gamma tell a steep item from a dependent one?
4. How often does a steep item get a false Q3 partner?
5. How do LD and a flat item change the infit of the other items?

In scenario 7 the focal item varies between replications, so limits from the
Rasch scenario are available for the original scale only.

## Stage B: the full procedure

Each replication draws a dataset and applies both paths of the paper's
procedure with the joint bootstrap (299 iterations). Content is taken as known:
truly dependent items share content and others do not. The version that sums all
flagged pairs is run on the same datasets. Only the focal item is
followed. In scenarios 0 and 8 every overfitting item is followed, and in
scenario 7 the steepest item. 300 replications per cell, 1000 in scenario 0.

| Part | Cells | Estimated time, 10 cores |
|---|---|---|
| Core: k = 7 and 10, all scenarios | 38 | 40 h |
| Length: k = 5 and 20, scenarios 0, 1 (uniform), 3, 9 | 8 | 24 h |
| Floor: person mean -1.5, k = 7 and 10, same four scenarios | 8 | 8 h |

Core cells per k: scenario 0 has 1, scenario 1 has 6 (three forms, two
strengths), scenarios 2, 3 and 7 have 2 each, and scenarios 4, 5, 6, 8, 9 and
10 have 1 each (moderate strength). The other parts use moderate strength.

The floor part matters because the symptom scales in the paper have 43-60% of
responses in the lowest category.

Times come from a benchmark on 2026-12-22 (one infit and Q3 step on one core:
0.03, 0.05, 0.10 and 0.34 s for k = 5, 7, 10 and 20) and assume three changes
per path (one for k = 5) and one comparison in every replication. They leave
out the extra replications in scenario 0. An item set reached by both paths is
computed once, which lowers the time. The version that sums all flagged pairs is
not included in these times. The smoke test will give better figures. Finished
cells are skipped on restart, so the run can be split over nights.

## Results to report

- % of replications in which the focal item overfits in the original scale.
- Of those, % in each outcome for path O, path U and both combined, with
  Monte Carlo SEs. With 300 overfitting replications the largest SE is 2.9
  percentage points. It is larger where fewer overfit.
- % of replications in which the two paths agree, and the outcomes when they do
  not.
- % of dependent partners correctly summed, and % of unrelated items summed when
  content is ignored.
- Mean change in standardized infit after summing with a partner and with an
  unrelated item.
- Scenario 0: "Remains" items per dataset, which gives the number expected by
  chance in the paper.

No pass mark is set in advance. The two rates that matter are "Remains" under
causes other than a steep item (scenarios 1, 2, 8, 9 and 10) and "Remains" under
a steep item (3 to 7). The paper's count can be interpreted only to the extent
that these differ, and both are reported next to it.

## Not covered

- One item weakly dependent on all the others. This may look the same as a
  steep item, and is stated in the paper as a limit of what can be concluded.
- Other category numbers and sample sizes below 800.
- Multidimensional scales and wording factors.

## Files and running

- `functions.R`: generators, item roles, superitems and calibration. Reuses
  `fit-ld-null/functions.R`.
- `stage_a_signatures.R`, `summarise_stage_a.R`: stage A.
- `check_resolution.R`: mean infit in large samples, using the calibrated values.
- Planned: `procedure.R` (sourced by the paper too, so what is tested is what is
  used), `stage_b_procedure.R`, `summarise_stage_b.R`.

Stage A on the host, from the rasch_book folder, about 20-30 minutes on ten cores
(extrapolated from the smoke test):

```
LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 nohup Rscript scripts/overfit-resolution/stage_a_signatures.R --cores=10 \
  > results/overfit-resolution/stage_a_run.log 2>&1 &
LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 Rscript scripts/overfit-resolution/summarise_stage_a.R
```

Finished cells are skipped on restart. Cell files, smoke files and logs are
ignored by git, the summary is tracked.

## Log

- 2026-12-22: design written, awaiting review.
- 2026-12-23: two removal paths, the background condition and scenarios 8 to 10
  added after discussion with the user. Second strength kept only in scenarios
  1, 2, 3 and 7 to limit the run time.
- 2026-12-23: first stage A code, with partner removal as the main test and a
  shared trait as one LD form. The smoke test and a large-sample check
  (n = 40000, k = 7 / k = 10) showed that both had to go.
  - A pair with a shared trait does not overfit. Infit stayed at 1.01 or above
    for every strength tried (SD up to 4).
  - Removing the partner does not resolve LD, see the next entry. Given the
    person location, each item of a uniform pair has a steeper response function
    (local slopes 1.25-1.32 at lambda .47 and 1.41-1.60 at 1.2, against 1).
- 2026-12-23: code revised (three LD forms, superitems, a null distribution for
  every set) and smoke-tested: 20 replications per cell, 100 for the Rasch
  scenario, no failures. 36 of 38 cells ran. The ridge form with k = 7 and the
  directed form with k = 10 do not reach infit .75 (lowest .78 in both).
  Large-sample infit of the focal unit from `check_resolution.R --smoke`:

  | k | Cause | Original | Superitem with partner | Partner removed | Superitem with unrelated item |
  |---|---|---|---|---|---|
  | 7 | LD uniform, moderate | .85 | 1.00 | .91 | .91 |
  | 7 | LD ridge, moderate | .85 | 1.00 | .91 | .90 |
  | 7 | LD directed, moderate | .85 | 1.05 | .94 | .90 |
  | 7 | LD uniform, strong | .75 | 1.00 | .86 | .84 |
  | 7 | LD directed, strong | .75 | 1.12 | .93 | .82 |
  | 7 | LD cluster, strong | .75 | 1.00 | .86 | .89 |
  | 7 | One steep item, moderate | .85 | | | .94 |
  | 7 | One steep item, strong | .75 | | | .89 |
  | 7 | Two steep items, moderate | .85 | .86 | .85 | .94 |
  | 7 | Two steep items, strong | .74 | .78 | .75 | .90 |
  | 10 | LD uniform, strong | .74 | 1.00 | .83 | .84 |
  | 10 | LD ridge, strong | .74 | 1.00 | .83 | .84 |
  | 10 | One steep item, strong | .76 | | | .88 |
  | 10 | Two steep items, strong | .76 | .75 | .75 | .89 |

  For two steep items, "partner" is the other steep item. For a cluster, both
  partners are summed or removed. Smoke-test rates (20 replications, imprecise),
  as % still overfitting among those that overfitted in the original scale:
  - superitem with partner: 0-15% for pairs and clusters, 89-100% for two steep
    items
  - a steep item in a dependent pair: 20% (k = 7) and 50% (k = 10), so such items
    are often missed
  - a moderately steep item summed with an unrelated item: 25% and 60%, which is
    the cost of a false partner
  - a single steep item was beyond the 95th percentile of Q3 with 9-31% of the
    other items, each pair tested by itself
  - partial gamma, steep item with others (k = 7, strong): .13 with the steep item
    in the rest score, .00 without. Dependent pair: .67 in both directions.
    Dependent item with others: .01 and -.14
- 2026-12-23: stage A run on the host. 36 of 38 cells, all replications usable,
  none redrawn. The same two cells as in the smoke test cannot reach infit .75.
  Overfit = below the 2.5th percentile of the same statistic in the Rasch
  scenario, one item at a time. % still overfitting, of those that overfitted in
  the original scale:

  | Cause | Superitem with partner, k = 7 / 10 | Partner removed | Superitem with unrelated item |
  |---|---|---|---|
  | LD uniform, moderate | 3 / 2 | 57 / 80 | 60 / 61 |
  | LD uniform, strong | 5 / 1 | 94 / 99 | 98 / 99 |
  | LD ridge, moderate | 3 / 2 | 56 / 75 | 61 / 62 |
  | LD directed, moderate | 0 / 0 | 37 / 59 | 68 / 65 |
  | LD cluster, moderate | 3 / 2 | 60 / 83 | 33 / 45 |
  | LD cluster, strong | 5 / 2 | 90 / 100 | 78 / 86 |
  | One steep item, moderate | | | 43 / 43 |
  | One steep item, strong | | | 74 / 86 |
  | Two steep items, moderate | 93 / 99 | 98 / 99 | 24 / 33 |
  | Steep item in an LD pair | 40 / 41 | 100 / 100 | 86 / 94 |
  | LD pair and a flat item | 24 / 15 | 86 / 94 | 96 / 86 |

  - Superitems separate LD from steepness in all three forms. A flat item left in
    the scale keeps some superitems overfitting. With the flat item removed too,
    the rate is 3 / 4%.
  - With only one of the two partners summed, a cluster keeps overfitting in
    65-100%. The procedure must continue to the second partner.
  - The comparison superitem loses the overfit in about 40% of moderate LD pairs.
    Under the paper's rule those become "Unclear" and not "Resolved, LD". It does
    not affect "Remains".
  - Q3 of a single steep item with each other item was beyond the 95th percentile
    in 11-26% of pairs (5% expected), and with a second steep item in 87 / 47%.
  - Partial gamma, steep item (strong) with others: .13 / .09 with the steep item
    in the rest score, .00 without. The difference between directions was beyond
    its 95th percentile in 99 / 94% of pairs (moderate: 65 / 49%). A dependent item
    also differs between directions with unrelated items (uniform, moderate: 76 /
    61%), but there the value with the item in the rest score is about 0 and the
    other is negative. The sign must be used, not only the size of the
    difference.
