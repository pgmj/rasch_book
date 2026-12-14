# Maintaining the book

Notes for building and updating the book. The reader-facing description is in
README.md.

## Layout

- `index.qmd`: preface, including the status and versioning conventions.
- `chapters/`: one `.qmd` per study.
- `scripts/<topic>/`: simulations too slow to run at render time.
- `results/<topic>/`: saved simulation results that chapters read with
  `readRDS()`. A chapter whose simulation runs inline caches its results here.
- `_common.R`: sourced by every chapter's setup chunk.
- `references.bib`: shared bibliography.
- `_freeze/`: stored chapter output. Commit it.
- `slides/`: prebuilt revealjs decks and PDFs, listed on `presentations.qmd`.
  The sources live in `presentations/` outside this repo. Re-render a deck
  there and copy the self-contained `.html` (and `.pdf`) here to update it.

## Rendering

```bash
LANG=en_US.UTF-8 LC_ALL=en_US.UTF-8 quarto render
```

Chapters are frozen (`freeze: auto`). The GitHub Pages workflow has no R and
publishes from `_freeze/`. Any edit to a chapter, prose included, makes its
freeze stale, and the workflow then tries to run R and fails. Render the
chapter locally after every edit, and commit the `.qmd` together with its
`_freeze/chapters/<name>/` folder.

A full `quarto render` runs a chapter's R code only when the chapter's hash
differs from the one stored in its freeze. It never refreshes a freeze that
already matches its source, even if that freeze was computed elsewhere, for
example in a container with another easyRasch2 version. Rendering a single file
always runs its code. To refresh freezes, render each chapter on its own and
then run a full render to rebuild the navigation:

```bash
for f in chapters/*.qmd reading-simulations.qmd; do quarto render "$f"; done
quarto render
```

To list stale freezes before pushing (macOS: replace `md5sum "$f" | cut -c1-32`
with `md5 -q "$f"`):

```bash
for f in chapters/*.qmd; do c=$(basename "$f" .qmd)
  h=$(python3 -c "import json;print(json.load(open('_freeze/chapters/$c/execute-results/html.json'))['hash'])")
  [ "$h" = "$(md5sum "$f" | cut -c1-32)" ] || echo "stale: $c"
done
```

## Adding a study from easyRasch2/dev

1. Copy the `.qmd` into `chapters/` and its scripts into `scripts/<topic>/`.
2. Replace the setup chunk with `source("_common.R")`.
3. Add the "About this chapter" box (status, `computed_with()`, citation line
   with `modified_note()`) and summary, copied from an existing chapter.
4. Label sections (`{#sec-...}`) and figures (`#| label: fig-...`), and turn
   references to other studies into cross-references.
5. Move references into `references.bib`.
6. Save results with a dated and an undated `saveRDS()`. Per-cell, smoke and log
   files are ignored by `.gitignore` when named by the existing patterns.
7. Add the chapter to `_quarto.yml`, render, and commit the freeze.
8. If a deck covers the chapter, list it on `presentations.qmd`.
9. Leave a one-line pointer in `easyRasch2/dev` to the book chapter.

## Revising a chapter

- Revise in place. Do not add update or correction callouts.
- Set `date-modified` in the front matter. The citation line picks it up.
- Add an entry to the chapter's revision history when a result, a figure or a
  claim changes.
- Render and commit the freeze (see Rendering).

## Releases and DOIs

Zenodo archives each published GitHub release (a tag alone is not enough) and
mints a DOI for it. Cite the concept DOI, which resolves to the latest release,
in `CITATION.cff`, the README, the preface and each chapter's "Cite as" line.
The concept DOI is 10.5281/zenodo.25189608. Each release also gets a version
DOI of its own, which is not the one to cite.

Zenodo reads `CITATION.cff` from the commit the release tag points to, and
rejects a file it cannot parse. `license` must be a single SPDX string, not a
list, although the CFF format allows one. To retry a failed release, fix the
file, push, delete the release together with its tag, and create the release
again on the new commit (`gh release create <tag> --target main`). Re-creating
the release on the old tag reads the old file and fails again.

- Version numbers are calendar based: `vYYYY.MM.N`, with N counting releases
  within the month from 0 (`v2026.12.0`, `v2026.12.1`).
- Release when a chapter is added or a result changes. Wording fixes wait for
  the next release.
- Before tagging, add an entry to `NEWS.md`: chapters added, chapters whose
  results changed (one line each, pointing to the revision history),
  structural changes and new decks. No entries for wording. Copy the entry into
  the GitHub release notes, which Zenodo shows for the version.
- `NEWS.md` is shown in the book as the Changelog page through `news.qmd`, so
  it has no top-level heading of its own. Start each entry with `## vYYYY.MM.N
  (YYYY-MM-DD)`.
