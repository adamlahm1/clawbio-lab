# P1 deliverables for the hackathon submission

| File | What it is | What to do with it |
|---|---|---|
| [`SUBMISSION.md`](SUBMISSION.md) | The submission write-up | P2's parts are filled in. Fill in the remaining `[[ ]]` placeholders (P3's results, issue links), then paste it into the form |
| [`SHOWCASE.md`](SHOWCASE.md) | **The page to present from:** every plot plus recorded command output, in demo order, with speaker notes. Nothing runs live | Open it on GitHub during the talk and scroll |
| [`DEMO.md`](DEMO.md) | 3-minute demo script, with likely questions | Rehearse once with a timer |
| [`figures/`](figures/), [`make_figures.py`](make_figures.py) | Before/after Manhattan plots, redrawn from the result tables (ClawBio's own plot mislabels the chromosome axis) | `.venv/bin/python submission/make_figures.py` to regenerate |
| [`recorded/`](recorded/) | Real output of `check_done.sh`, the skill's `--demo` and the CI run | Shown in `SHOWCASE.md` |
| [`issues/`](issues/) | Two ClawBio bug reports, ready to file | Paste each into https://github.com/ClawBio/ClawBio/issues/new and add the links to `SUBMISSION.md` |

The BED-input crash in issue 1 was reproduced on unpatched ClawBio 0.7.1 with `ancestry_pcs/example_data/`.
We searched ClawBio's existing issues before filing and found no duplicates.
