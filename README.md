# Rasch Measurement Explorations

Simulation studies and methods notes on Rasch measurement, written while
developing the R packages [easyRasch2](https://pgmj.github.io/easyRasch2/) and
[easyRaschBayes](https://pgmj.github.io/easyRaschBayes/). Each chapter starts
from a question that came up when choosing a default, a cutoff or a statistic
for the packages, and reports what the simulations showed.

Read the book at <https://pgmj.github.io/rasch_book/>.

## Contents

The parts follow the order of a Rasch analysis, and the last part covers
Bayesian Rasch models. They are preceded by
**Reading a simulation study**, which explains the terms the chapters share
(replication, coverage, SE ratio, Monte Carlo SE) and ends with a glossary.

- **Item fit**
  - Calibration of the asymptotic item-restscore test
  - Generalized S-X2 and conditional infit
  - Conditional infit after multiple imputation
- **Ordered response categories**
  - Do the response categories work as scored?
- **Dimensionality**
  - An exact null for the PCA/t-test unidimensionality protocol
- **Local dependence**
  - Item fit and local dependence under the Rasch model
- **Differential item functioning**
  - Anchored DIF tests for two groups
  - The practical impact of DIF
- **Person-level change**
  - An exact null for the Rasch change index
- **Bayesian Rasch models**
  - Item fit in Bayesian Rasch models
  - Calibration plots for Bayesian Rasch models
  - DIF in Bayesian Rasch models
  - Fit statistics in many-facet Rasch models
  - Rater bias toward items and groups in many-facet Rasch models
  - Many-facet Rasch models in TAM and easyRaschBayes

Slides presenting some of the findings are on the book's Presentations page.

Each chapter opens with a box giving its status (complete, preliminary or
superseded), the package and R versions it was computed with, and a
suggested citation. Chapters are revised in place. A revision that changes a
result is listed in the chapter's revision history, and the full history is in
this repository.

## Reproducing the results

The code behind every table and figure is in the chapter, folded by default.
Simulations that take more than a few minutes are in `scripts/<topic>/`, and
their saved results in `results/<topic>/`. Each chapter says which script
produced which result. Rendering the book needs R, Quarto and the package
versions given in the chapter's opening box. Some chapters and scripts call
internal functions with `easyRasch2:::` or `easyRaschBayes:::`, which may change
between package versions.

## Citing

Cite a chapter as a chapter in this book, with its last revised date. Each
chapter's opening box gives the suggested citation, and `CITATION.cff` gives
the citation for the book as a whole.

Each release is archived on Zenodo. The DOI
[10.5281/zenodo.25189608](https://doi.org/10.5281/zenodo.25189608) always
resolves to the latest release, and each release also has its own DOI, listed on
that page.

## Feedback

Corrections and questions are welcome as
[GitHub issues](https://github.com/pgmj/rasch_book/issues). The "Report an
issue" button on each chapter page opens one for that chapter.

## License

The text and figures are licensed under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/): you may share and
adapt them for any purpose, provided you give appropriate credit. The code, in
the chapters and in `scripts/`, is licensed under the
[GNU General Public License, version 3 or later](https://www.gnu.org/licenses/gpl-3.0.html),
the same license as easyRasch2 and easyRaschBayes.
