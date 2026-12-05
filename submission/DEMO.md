# 3-minute demo script

**Setup before you start:**
- A terminal in the repository, with `./setup.sh` already run.
- These figures open in tabs, in order:
  1. `results/ancestry_pcs_1000g/pcs/pca.png`
  2. `results/ancestry_pcs_1000g/compare/qq.png`
  3. `results/ancestry_pcs_1000g/compare/chisq_vs_fst.png`
  4. The results table in `SUBMISSION.md`.

**Timing:** about 130 words a minute. Rehearse once with a timer. If you run long, cut the parts marked *(optional)*.

---

### 0:00–0:30 · The problem *(no screen, or the title slide)*

> "A GWAS searches DNA for variants linked to a trait. When you pool people of different ancestries, variants that are just more common in one ancestry look linked to anything that also differs between groups, like diet or healthcare access. Those are false hits, and mixed-ancestry and under-represented groups get the worst of it. ClawBio's GWAS pipeline has no step to correct for this. We added one, and we made it rerun to the same numbers anywhere."

### 0:30–1:00 · The data *(show `pca.png`)*

> "We tested on two datasets where we know the truth. One is a synthetic cohort, so no real people. The other is real, open 1000 Genomes DNA: 2,504 people from 26 populations, with a simulated trait on top. This is the ancestry map our step computes. Each dot is a person, coloured by continent. The Latin American samples, in yellow, stretch between the European cluster and the others. The African samples have a tail towards Europe: those are the African-American and Caribbean samples. Mixed ancestry shows up as positions *between* clusters. The scree plot on the right shows about four meaningful ancestry axes."

### 1:00–1:45 · The result *(show the results table, then `qq.png`)*

> "Here's the headline. On real 1000 Genomes data, ClawBio's pipeline as shipped reports **3,368 false genome-wide hits**. Add our ancestry PCs and it's **zero**. The same holds on synthetic data, 11 down to zero.
> On the QQ plot, the diagonal is what you'd expect with no false signal. Red-orange is plain regression with no correction: off the chart. Yellow is ClawBio as shipped: better, but still well above the line. Green is with our PCs: on the line."

*(optional, show `chisq_vs_fst.png`)*
> "Without PCs, association strength tracks how much a variant differs between populations. With PCs, that link is gone."

### 1:45–2:15 · The second finding

> "Real data broke a standard step. The usual relatedness check, KING, called **30% of 1000 Genomes** 'relatives', 748 people. It assumes a single population. Our ancestry-adjusted version finds the 15 truly related pairs and removes just 14 people, mostly in the admixed and South Asian groups. A naive pipeline would have thrown out a third of a diverse cohort."

### 2:15–2:45 · Rerun it *(terminal)*

Run this live, about 60–90 seconds; otherwise show the finished output:

```bash
ancestry_pcs/check_done.sh
```

> "This is the challenge: another team gets the same numbers. One command rebuilds everything with pinned versions, runs it twice, and checks every output against committed checksums, byte for byte. [[P3: 'We reran it in a completely fresh environment and got X of 14 identical.']] It also checks our 8 done criteria. All pass."

*(optional, if P2's skill is merged:)* `clawbio run ancestry-gwas --demo`

### 2:45–3:00 · Close

> "We also found and fixed three bugs in ClawBio's GWAS pipeline, including a crash on the most common genotype format, and reported them upstream. Everything is open: synthetic or public data only. Thank you."

---

## Likely questions (keep answers to 15 s)

| Question | Answer |
|---|---|
| Why 10 PCs? | [[P3's sweep: "λ is ≈1 from k = … onwards; 10 is safe but more than needed."]] |
| Isn't REGENIE enough on its own? | It absorbs most confounding but not all: 3,368 false hits on real data, λ 2.19. |
| The trait is simulated. Does that matter? | It's deliberate: it's the only way to know which hits are false. The genotypes, and so the ancestry structure, are real. A real-trait cohort is the next step. |
| λ 0.95 with PCs: is that deflated? | Slightly conservative. It's likely the partial genome (chromosomes 15–22); a whole-genome run is next. |
| Byte-identical on any machine? | Byte-identical on the same machine type. [[P3 result]]. Different CPUs or maths libraries may differ in the last digits, so we'd add a tolerance check. |
| Why not the existing `claw-ancestry-pca` skill? | Its docs describe reference-panel PCA, but the code runs plain PCA without LD pruning or a relatedness filter, and it doesn't feed `gwas-pipe`. |
