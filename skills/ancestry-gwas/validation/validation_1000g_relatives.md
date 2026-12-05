# Validation: relatives in 1000 Genomes Phase 3 vs published results

**Published:** Gazal et al. (2015) *Sci Rep* 5:17453, doi:10.1038/srep17453. Same 2,504 individuals, different method (multi-point RELPAIR, per population).
**Ours:** ancestry-adjusted (PC-Relate-style) kinship on all 2,504 individuals at once, chromosomes 15-22, cutoff 0.0884.

| | Published | This skill | Match |
|---|---|---|---|
| Related pairs closer than first cousins | 15 | 15 | ✅ |
| Individuals removed | 14 | 14 | ✅ |
| First-degree pairs (parent/offspring, full sibs) | 11 | 12 | ≈ |
| Second-degree pairs (half-sib, avuncular) | 4 | 3 | ≈ |
| Trios | 1 | 1 | ✅ |

Trio(s) found: NA20882 + NA20891 + NA20900.

**Caveat:** 1 of our pairs span two populations (HG03873–HG03998 ITU/STU). Gazal et al. searched within each population only, so they could not report such pairs: the totals match, but the two lists cannot be identical pair for pair. Degree calls near the first/second-degree boundary (0.177) can also differ between methods.

## Our pairs

| IID1    | IID2    | population   |   KINSHIP | degree   | pedigree       |
|:--------|:--------|:-------------|----------:|:---------|:---------------|
| HG02429 | HG02479 | ACB          |    0.2337 | first    | not documented |
| HG03733 | HG03899 | STU          |    0.2852 | first    | not documented |
| HG03750 | HG03754 | STU          |    0.2153 | first    | not documented |
| HG03873 | HG03998 | ITU/STU      |    0.1967 | first    | not documented |
| NA19027 | NA19042 | LWK          |    0.1141 | second   | not documented |
| NA19331 | NA19334 | LWK          |    0.2326 | first    | third order    |
| NA19625 | NA20274 | ASW          |    0.1087 | second   | not documented |
| NA19904 | NA19913 | ASW          |    0.2042 | first    | not documented |
| NA20317 | NA20318 | ASW          |    0.2101 | first    | not documented |
| NA20320 | NA20321 | ASW          |    0.2096 | first    | not documented |
| NA20334 | NA20355 | ASW          |    0.2154 | first    | not documented |
| NA20359 | NA20362 | ASW          |    0.2144 | first    | not documented |
| NA20882 | NA20900 | GIH          |    0.2096 | first    | not documented |
| NA20891 | NA20900 | GIH          |    0.2158 | first    | not documented |
| NA21109 | NA21135 | GIH          |    0.0913 | second   | not documented |

## Cross-check with the 1000 Genomes pedigree file

The pedigree file (`20130606_g1k.ped`, sha256 `38687335d053…`) documents 23 relationships among the 2,504 released individuals, 0 of them closer than third order. The Project removed its known first- and second-degree relatives before release, so relatives found in the release are *cryptic*: absent from the pedigree, as Gazal et al. also report.

- NA19331–NA19334 (LWK): pedigree says *third order*, genotypes give kinship 0.2326 (first degree). The genetic estimate is much closer than the documented relationship.

## Not yet checked

Pair-by-pair identity against the paper's Supplementary Table S3: its host was not reachable from our build environment. Download Table S3 from the article page and compare its IDs with the table above.
