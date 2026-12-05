# Hackathon plan: 3 people × 3 hours, submission tomorrow

**Goal for tomorrow:** submit what we already have, which works (see [`PROJECT.md`](PROJECT.md)). Add three things that make the submission stronger for Track 3:

1. **Proof that another team gets the same numbers.** This is the challenge itself. So far we have only rerun it on our own machine.
2. **A real ClawBio skill.** The judges should be able to run `--demo`.
3. **One new result:** how many PCs are needed. It answers the obvious judge question "why 10?"

Everything else waits until after the hackathon (see the end of this file). **No new methods tonight.**

---

## Who does what

| Person | Role | 3-hour deliverable |
|---|---|---|
| **P1 (you, lead)** | Submission and story | The submission text, a 3-minute demo, the final merge, two ClawBio bug reports |
| **P2** | Engineering | `ancestry-gwas` packaged as a ClawBio skill with `--demo`, plus CI |
| **P3** | Validation | An independent rerun in a fresh environment, plus the number-of-PCs result |

### P1: submission and story (you)

| Time | Task | Done when |
|---|---|---|
| 0:00–0:15 | **Kick-off.** Everyone reads `PROJECT.md` and this plan. Delete the old branches `ancestry-pcs` and `real-data-1000g` on GitHub. Give P2 and P3 access to the repo and the `clawbio-lab` cloud environment | P2 and P3 have each started a session |
| 0:15–1:30 | **Submission write-up**, built from the `PROJECT.md` sections:<br>• problem, in 2 sentences<br>• results table (both datasets)<br>• the KING finding (748 vs 14 people removed)<br>• how to rerun<br>• definition of done<br>• limitations<br>Leave placeholders for P3's two results | A draft is ready to paste into the submission form |
| 1:30–1:45 | **Mid-point check** with P2 and P3: what's working, and what to cut | Scope is frozen |
| 1:45–2:30 | **Demo script and figures:**<br>• `pca.png`<br>• `qq.png`<br>• the results table<br>• the one-line rerun<br>Record or rehearse a 3-minute walkthrough | Demo rehearsed once, under 3 minutes |
| 2:30–2:45 | **File 2 issues on ClawBio**, using `README.md` → "Issues found":<br>• `gwas-pipe` BED-input crash<br>• no ancestry PCs and pooled HWE filtering<br>Link them in the submission | Issue links in the submission |
| 2:45–3:00 | **Code freeze, merge, submit.** Merge P2's and P3's pull requests (squash), fill in P3's numbers, run the final check | Submitted ✅ |

### P2: ClawBio skill and CI

| Time | Task | Done when |
|---|---|---|
| 0:15–0:45 | Run `./setup.sh` and `ancestry_pcs/check_done.sh`. Read ClawBio's skill template (`clawbio:new-skill` or `skill-builder`) and one existing skill, e.g. `gwas-pipeline` | You can run the existing pipeline |
| 0:45–2:00 | **Package the skill** in `skills/ancestry-gwas/`:<br>• `SKILL.md`, from the template: what it does, inputs, outputs, limits<br>• one entry script that runs `ancestry_pcs.py` and then `compare.py`<br>• `--demo` runs on `ancestry_pcs/example_data/`<br>Don't rewrite the science: call the existing scripts | `--demo` runs end to end and writes the report folder |
| 2:00–2:30 | **CI:** add `.github/workflows/check.yml` that runs `./setup.sh` and `ancestry_pcs/check_done.sh` on every pull request (simulation only, about 5 minutes) | The CI check is green on your pull request |
| 2:30–2:45 | Open the pull request, and add the skill's run command to `README.md` → Quick start | Pull request ready for P1 |

**Cut if short on time:** cut CI first; the skill matters more. If the skill's `--demo` doesn't work by 2:00, ship `SKILL.md` plus a wrapper script and say so.

### P3: independent rerun and number of PCs

| Time | Task | Done when |
|---|---|---|
| 0:15–0:30 | **Start the independent rerun first, because it runs in the background.** Start a **new** cloud session on the `clawbio-lab` environment, so nothing is shared with our earlier runs. In it, run `./setup.sh`, then `ancestry_pcs/check_done.sh`, then `ancestry_pcs/run_1000g.sh` (about 40 minutes, about 3 GB download) | Runs started |
| 0:30–1:45 | **Number-of-PCs sweep:** write `ancestry_pcs/pc_sweep.py`. For k = 0 to 10, run the PLINK2 `--glm` with PC1 to PCk; reuse `covar_subset()`, `plink_glm()` and `score()` from `compare.py`. Write `pc_sweep.tsv` (k, λGC, false positives, causal variants found) and `pc_sweep.png` (λ against k). Run it on the simulation (seconds) | Table and plot for the simulation |
| 1:45–2:30 | Run the sweep on the 1000 Genomes data from the fresh session (PLINK2 only, a few minutes per k). If short on time, run k = 0, 2, 4, 6 and 10 | Table and plot for 1000 Genomes |
| 2:30–2:45 | Compare the fresh session's `checksums.sha256` with the committed ones (`sha256sum -c`) for both datasets. Write 3 lines in `ancestry_pcs/README.md`: "Independent rerun: X of 14 files identical". Add the sweep result as well, e.g. "λ reaches about 1 at k = 2 (simulation) and k = 4 (1000 Genomes)". Open the pull request | Pull request ready for P1 |

**If the checksums don't match**, that's still a result. Use `diff` on `comparison.tsv`: if the numbers agree to 4 decimal places, report "numerically identical, not byte-identical", and why. Don't hide it.

**Cut if short on time:** cut the 1000 Genomes sweep first. The fresh-session rerun on the simulation is the must-have.

---

## Rules for tonight

1. **One branch and one pull request per person.** P1 squash merges at 2:45. Don't push to `main`.
2. **Don't change existing results.** `results/` and its checksums stay as committed. New outputs go into new files.
3. **Code freeze at 2:30.** After that, only docs and fixes to the submission.
4. **No patient data.** Synthetic data or 1000 Genomes only.
5. **Stuck for 20 minutes? Say so** in the team chat, and P1 decides whether to cut the task.

## What we submit

| Item | Where |
|---|---|
| Short brief | `PROJECT.md` §1 plus the submission text |
| Example data | `ancestry_pcs/example_data/` (synthetic) and 1000 Genomes (public, checksum-pinned) |
| ClawBio skill | `skills/ancestry-gwas/` (P2), built on `gwas-pipe` plus our 3 fixes |
| Definition of done | `PROJECT.md` §4. All criteria pass, plus P3's independent rerun |
| Rerun | `./setup.sh && ancestry_pcs/check_done.sh` |

## After the hackathon (not tonight)

- Get the 3 `gwas-pipe` patches accepted into ClawBio, then drop `patches/`.
- Choose the number of PCs automatically, using P3's sweep as the starting point.
- Explain the λ = 0.95 deflation on 1000 Genomes with REGENIE + PCs.
- Iterative relatedness (PC-AiR + PC-Relate).
- Case-control traits; HWE filtering per population.
- Whole genome; HGDP + 1000 Genomes; PCs projected onto a reference panel.
- Per-ancestry reporting; a container, so reruns don't depend on our cloud environment.
- Unit tests for `read_bed`, `pcrelate_kinship`, `greedy_remove` and the REGENIE parser.
