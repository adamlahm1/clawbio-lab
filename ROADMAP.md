# Roadmap: from hackathon project to a ClawBio skill

**Goal:** turn `ancestry_pcs/` into an ancestry-aware GWAS skill that ClawBio ships, that works on real cohorts with under-represented and admixed groups, and whose numbers another team can reproduce on any machine.

**Where we are now** (see [`PROJECT.md`](PROJECT.md)):
- The method works. On simulated data and on real 1000 Genomes genotypes, ancestry PCs take ClawBio `gwas-pipe` from 11 and 3,368 false genome-wide hits respectively to 0.
- Relatedness uses an ancestry-adjusted estimator, because KING flagged 30% of 1000 Genomes as relatives.
- Three patches fix `gwas-pipe` problems: BED input, memory, and timeout.
- All 9 definition-of-done criteria pass. Results reproduce byte for byte, but only on one machine type so far.

**What isn't done yet:**
- It's a set of scripts plus patches to an installed package, not a ClawBio skill.
- It has no unit tests and no CI.
- It has only been tested on chromosomes 15–22, with a simulated trait.
- Reproducibility across different machines hasn't been tested.

---

## Who does what

| | **You (project lead)** | **The team** |
|---|---|---|
| Role | Own the scientific direction, the definition of done and the relationship with ClawBio upstream | Build, test and validate |
| Decides | Which phase comes next, what "done" means, what gets proposed upstream | How to implement, within the definition of done |
| Reviews | Every PR that changes a number in `results/` or a definition-of-done criterion | Each other's code PRs |

Suggested split for a team of 3–5:
- **A, skill and engineering:** packaging, CI, tests, upstream PRs.
- **B, methods:** relatedness, number of PCs, reference projection, binary traits.
- **C, data and validation:** 1000 Genomes whole genome, a second public dataset, cross-machine reproducibility.
- **D, report and docs** (optional): per-ancestry reporting and the plain-language output.

---

## Ground rules (from day one)

1. **Every change goes through a PR.** Use one branch per task and **squash merge** into `main`.
2. **CI must pass before merging.** Phase 0 sets up CI to run the simulation, `check_done.py` and the unit tests.
3. **A PR that changes any number** in `results/` must:
   - regenerate the results with the run script;
   - commit the new `checksums.sha256`;
   - explain in the PR description why the numbers moved.
4. **No patient data in the repository, ever.** Use synthetic or open-access data only. Large or generated files stay out of git: the run scripts regenerate them and checksums pin them.
5. **Report failures as findings.** If a method fails on a population, that's a Track 3 result. Write it up; don't tune it away.

---

## Phase 0: Set up the team (week 1, mostly you)

| Task | Owner | Done when |
|---|---|---|
| Delete the merged branches `ancestry-pcs` and `real-data-1000g` on GitHub | You | Only `main` remains |
| Give the team access to the repo and the `clawbio-lab` cloud environment (it can reach 1000 Genomes, and its setup script runs `./setup.sh`) | You | A teammate starts a fresh session and `ancestry_pcs/check_done.sh` passes, which also proves the setup script |
| Turn this roadmap into GitHub issues, one per task, labelled by phase | You | Issues exist, each with an owner |
| **CI:** a GitHub Actions workflow that runs `setup.sh` and `ancestry_pcs/check_done.sh` on every PR (simulation only, about 3 minutes) | A | A PR that breaks a criterion turns red |
| `CONTRIBUTING.md`: how to run, the branch and PR rules above, how to regenerate results | A | Merged |

---

## Phase 1: Make it a real ClawBio skill (weeks 1–3)

The goal is that `clawbio run ancestry-gwas --demo` works from a plain `pip install`.

| Task | Owner | Done when |
|---|---|---|
| **Report the bugs upstream** to ClawBio/ClawBio, one issue each with a minimal reproduction:<br>• `gwas-pipe` BED-input crash<br>• `gwas-pipe` out of memory at cohort scale (fixed step-1 block size)<br>• `gwas-pipe` 600 s timeout<br>• `gwas-pipe` step 2 tests the raw, not QC-filtered, genotypes<br>• `gwas-pipe` pooled HWE filter (removes 36% of 1000 Genomes)<br>• missing demo files in the pip package<br>• `claw-ancestry-pca` documentation doesn't match its code<br>• pharmgx MTHFR mislabel and count mismatches | You | Issues filed and linked from `README.md` |
| **Upstream the three patches** as PRs to ClawBio, each with a test. That lets us delete `patches/` | A | PRs open; `patches/` removed once released |
| **Package `ancestry_pcs` as a ClawBio skill:** `SKILL.md`, a script, a demo using `example_data/`, and an entry in ClawBio's catalog. Start from ClawBio's skill template (`clawbio:new-skill` / `skill-builder`) | A | `clawbio run ancestry-gwas --demo` runs and passes ClawBio's conformance checks |
| **One command for the whole flow:** `--auto-pcs` computes PCs, then runs `gwas-pipe` with them, so users can't forget the PC step | A + B | Demo and simulation results are identical to the current scripts' |
| **Unit tests (pytest):**<br>• `read_bed` round-trips `write_bed`<br>• `pcrelate_kinship` gives ≈0.25 for siblings and ≈0 for unrelated people, on a tiny fixture<br>• `greedy_remove` is deterministic<br>• the REGENIE parser handles BED and BGEN headers | A | Tests run in CI in under 1 minute |

**Phase 1 is done when** a fresh `pip install` plus one `clawbio run` command reproduces the simulation results, and CI is green.

---

## Phase 2: Make the method robust (weeks 2–5, in parallel with Phase 1)

These are listed in priority order.

| Task | Owner | Why | Done when |
|---|---|---|---|
| **1. Choose the number of PCs from the data** (Tracy-Widom test or scree, with a λGC check across 2–20 PCs) instead of fixing 10 | B | The simulation needs 2 PCs and 1000 Genomes about 4. Too many PCs costs power; too few leaves confounding | The chosen number is reported, and a table of λ and false positives against the number of PCs is in the report |
| **2. Explain and fix the λ = 0.95 deflation** seen with PCs + REGENIE on 1000 Genomes. Test whole genome, fewer PCs, and PCs in step 1 only | B + C | Deflation means lost power, and it currently sits on the edge of the 0.95–1.05 criterion | λ is inside 0.97–1.03, or the cause is documented |
| **3. Iterative relatedness (PC-AiR + PC-Relate):** fit PCs on unrelated people only, then re-estimate kinship. Today relatives are included in the first PCA | B | Large families or many relatives can bend the first PCs | Kinship estimates are unchanged or better on 1000 Genomes; the simulation's 40 pairs are still exact |
| **4. HWE per population** (or skipped), and REGENIE step 2 on the QC-filtered set | B | The pooled HWE filter deletes ancestry-informative variants; step 2 currently tests variants that failed QC | A switch in the skill, with the effect reported |
| **5. Binary traits** (case-control, Firth): simulate ascertainment that differs by site or ancestry | B | Most disease GWAS are case-control, and confounding behaves differently there | A binary version of the simulation and of 1000 Genomes, both meeting criterion 4 |
| **6. Exclude long-range LD regions** (HLA on chr6, the chr8 inversion, 17q21.31) before PCA | B | Needed once we run the whole genome; otherwise a PC can capture one region instead of ancestry | Applied automatically for GRCh37 and GRCh38 |

**Phase 2 is done when** every item is either merged with tests, or written up as a documented limitation.

---

## Phase 3: Validate on more real data (weeks 4–7)

| Task | Owner | Done when |
|---|---|---|
| **1000 Genomes, whole genome** (22 autosomes). Budget about 15 GB download, hours of compute and 15+ GB RAM; switch to PLINK 2 `.pgen` for speed | C | Results and checksums committed; runtime and memory documented |
| **A second, more diverse open panel:** HGDP + 1000 Genomes (gnomAD release). It adds Middle Eastern, Oceanian and Native American groups, which are under-represented in 1000 Genomes | C | Same comparison table, plus per-region results |
| **Project onto a reference panel:** compute PCs on the reference, then project the study cohort onto them, so PCs are comparable across studies. This is what `claw-ancestry-pca`'s documentation promises | B + C | A study cohort projected onto 1000 Genomes PCs; the GWAS results match within-cohort PCs |
| **Reproducibility across machines:** run on a second machine type (different CPU or BLAS). Floating-point results may differ in the last digits, so add a tolerance check (e.g. abs. diff < 1e-8 on effect sizes and P-values) alongside the exact checksums | C | Documented: exact on the same machine type, within tolerance across types, with the tolerance check in CI |
| **A real trait, if access allows.** Open options are limited; check what open-access cohorts with phenotypes the team can use. UK Biobank, All of Us and H3Africa need applications, so start early if wanted | You | A decision recorded: which dataset, or why none |

---

## Phase 4: Report for under-represented groups (weeks 6–8)

| Task | Owner | Done when |
|---|---|---|
| **Per-ancestry results in the report:** λ, false positives and power by super-population and for admixed groups, not just pooled | D | The report has a per-group table; differences are flagged automatically |
| **Plain-language summary** generated with each run (as in `ancestry_pcs/README.md`) | D | Every run produces one |
| **Portable environment:** a container (Docker or Apptainer) or `conda-lock` file, so the run doesn't depend on this cloud environment | A | A different team reproduces the 1000 Genomes checksums from the container |
| **Hackathon submission:** brief, demo, results, limitations | You | Submitted |

---

## Timeline at a glance

```
Week:      1    2    3    4    5    6    7    8
Phase 0  ████
Phase 1  ███████████████
Phase 2       ████████████████████
Phase 3                 ████████████████
Phase 4                           ███████████
```

## Risks

| Risk | Mitigation |
|---|---|
| ClawBio upstream is slow to accept patches | Keep `patches/` and `setup.sh` working until releases include the fixes; pin the ClawBio version |
| Whole-genome runs exceed memory or time on the cloud machines | Use `.pgen`, REGENIE `--lowmem`, and run chromosomes in parallel; budget runs before starting Phase 3 |
| Checksums differ across machines | Phase 3 adds tolerance checks; keep exact checksums for the same machine type |
| No open cohort with real traits | Report this clearly; the semi-synthetic design still tests confounding with known truth |
| Scope creep (local ancestry, Tractor, multi-ancestry meta-analysis) | Park these in a "Later" issue label; they belong to a next version |

## Later (not in this roadmap)

- Local-ancestry-aware association for admixed people (e.g. Tractor).
- Multi-ancestry meta-analysis across separately analysed groups.
- Polygenic-score transfer across ancestries. That's Track 3's other challenge, and it could reuse this data and these PCs.
