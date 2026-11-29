# GHIST 2026 Single-Sweep Challenge: Writeup

Nov 28, 2026 

## Summary

We located the single hard sweep on the Final chromosome 9 data at 104.59–104.67 Mb (peak 104,623,768), using a SweeD composite-likelihood scan confirmed by the deepest diversity dip on the chromosome. The same pipeline gave one unambiguous peak on the chromosome 7 Testing data at 38.28 Mb.

- **Challenge:** GHIST 2026, single sweep (one hard sweep; the rest of the chromosome neutral)
- **Final submission (BED):** `9  104593775  104670760` (77 kb)
- **Approach:** whole-chromosome then 1 kb SweeD scans in base-pair coordinates, an independent check with windowed π and Tajima's D, and a recombination-map rescan that we tested and rejected for chromosome 9
- **Tools:** SweeD 3.2.1, scikit-allel, cyvcf2, NumPy, Python; no external data

## Data

We used only the files GHIST provided; no external data.

| Input | Testing | Final | How we used it |
| --- | --- | --- | --- |
| Genotypes (VCF, tskit 0.6.2) | chr7: 25 phased diploids, 702,459 SNPs | chr9: 25 phased diploids, 629,667 SNPs | All scans |
| Mutation rate | 1.44e-8 | 1.29e-8 | Ne estimates; no effect on peak position |
| Recombination map (HapMap II, lifted to GRCh38) | `genetic_map_Hg38_chr7` | `genetic_map_Hg38_chr9` | Genetic-coordinate rescan; interpreting peak shape |
| Accessibility map | 35,326–159,345,973 | 40,910–138,394,717 | One continuous interval, so no masking needed |
| Exons (Ensembl 104, Havana) | provided | provided | Not used: all loci except the sweep are neutral in this challenge |

The VCFs carry no ancestral-allele field, so all frequency-based analyses used the folded spectrum.

## Methods

Our pipeline ran a SweeD composite-likelihood scan in base-pair coordinates and accepted a peak only if plain windowed diversity agreed with it. We developed it on the Testing data and ran it unchanged on the Final data, except for the recombination-map step described in step 4.

1. **Genome-wide summary.** We computed Watterson's θ and π directly from the VCF genotypes (all 50 haplotypes) and divided by 4μ, giving Ne of about 14,000–17,000 (chr7) and about 20,000 (chr9). Ne fed only the rough selection-coefficient estimate in Results, not the sweep call. An initial exploratory look at the folded SFS with dadi was not used in any later calculation.
2. **Whole-chromosome SweeD scan.** SweeD computes, at each grid point, the composite likelihood ratio (CLR) of a sweep at that point against the chromosome-wide background SFS (Nielsen et al. 2005; Pavlidis et al. 2013). We ran 2,000 grid points (about one per 80 kb), folded: `SweeD -name g2k -input data.vcf -grid 2000 -folded`
3. **Fine scan of the peak.** We saved the chromosome-wide SFS (`-osfs`), cut a 2.5 Mb region around the top peak, and rescanned it at 1 kb spacing against that SFS (`-isfs`), so the region was compared with the whole chromosome rather than with itself.
4. **Recombination-map rescan (tested, rejected for chr9).** To account for variable recombination we rewrote each SNP position as its genetic position (cM, interpolated from the HapMap map) and reran SweeD. On chr7 this shifted the peak by only 12 kb. On chr9 it produced false peaks at narrow hotspots of up to 46 cM/Mb, where the conversion stretches a short stretch into a long, SNP-poor one that SweeD scores as a sweep. We therefore used base-pair coordinates for the Final call.
5. **Independent diversity check.** We computed π, SNP count and Tajima's D in 100 kb windows. A true hard sweep should show a local loss of diversity and a strongly negative Tajima's D, independent of the map. We also checked SNP spacing at the peak to rule out a data gap.
6. **Interval choice.** We reported the contiguous stretch of fine-scan grid points within a fixed number of CLR units of the peak. Within 10, within 50 and above half the peak gave about 26 kb, 77 kb and 167 kb on chr9; we submitted the 77 kb interval. SweeD's CLR is not a calibrated likelihood, so this is a heuristic width, not a confidence interval.

We used the single-threaded SweeD build throughout: the multi-threaded build crashed on these data (Software and reproducibility).

## Results

Both chromosomes showed one sweep peak far above anything else, and on both the diversity check agreed with SweeD.

|  | Testing (chr7) | Final (chr9) |
| --- | --- | --- |
| Peak position (1 kb fine scan) | 38,284,972 | 104,623,768 |
| Peak CLR (whole-chromosome scan) | 324 | 418 |
| Highest CLR anywhere else | about 19 | 112 (92.3 Mb) |
| SNPs per 100 kb at the peak (chromosome typical) | 34 (about 440) | 41 (about 450) |
| Lowest-π window on the chromosome? | dip centred on the peak | yes, about 60× below the median |
| Tajima's D at the peak (100 kb) | not computed | −2.70, lowest on the chromosome |
| Submitted BED | `7  38204015  38333940` (130 kb) | `9  104593775  104670760` (77 kb) |

&#91;image: Chromosome 9: SweeD CLR in base-pair and genetic coordinates, windowed pi and Tajima's D\]

*Figure 1. Final data, chromosome 9. From top: SweeD CLR in base-pair coordinates; SweeD CLR in genetic coordinates (hotspot artifacts); π and Tajima's D in 100 kb windows. The dashed line marks 104.62 Mb. The flat stretch around 40–65 Mb has no SNPs.*

On chr9 the shape of the peak follows the recombination map. The footprint spreads left across a cold region (104.40–104.70 Mb, 0.04–0.4 cM/Mb) and stops at a hotspot at 104.75–104.95 Mb (3–5 cM/Mb). From SweeD's Alpha parameter, Ne and the local recombination rate, we estimate a selection coefficient of roughly s ≈ 0.01–0.02 under SweeD's model; treat it as an order of magnitude only.

&#91;image: Fine-scale SweeD CLR around 104.6 Mb with the recombination rate overlaid\]

*Figure 2. Fine scan (1 kb grid) of 103.5–106 Mb on chromosome 9, with the recombination rate (orange, cM/Mb). The red dashed line marks the peak at 104,623,768.*

The genetic-coordinate scan on chr9 ranked hotspot regions first (93.9 Mb, CLR 394; 104.785 Mb, 387; 123.3 Mb, 323). At 93.9 Mb and 123.3 Mb diversity was normal or only mildly reduced, which is how we identified them as artifacts.



### Where the AI went wrong, and how it was caught

- **Threaded crash.** The multi-threaded SweeD build failed with an assertion. The agent read the failing source line, tested the single-threaded build, and found the crash came from threading.
- **Stale build files.** The agent's first single-threaded build silently reused object files from the threaded build. It noticed when the program still demanded a `-threads` flag, cleaned and rebuilt.
- **A parsing bug.** A quick interval calculation compared the header row as text and reported an interval starting at position 0. The agent spotted the impossible value and fixed it.
- **A misleading method.** The genetic-map scan on chr9 ranked hotspot artifacts above the real sweep. The agent caught this only because it checked every candidate against windowed diversity, a statistic that does not depend on the map.
- **Over-narrow first interval.** Its first chr7 interval (130 kb, "above half the peak") cut off part of the footprint; the agent flagged this itself in a later turn.
- **A wrong answer in the other challenge.** In the soft-sweep Testing data, the agent's combined-statistic approach pointed to the wrong place (74.89 Mb; the truth was 16.58 Mb). The team only learned this when the answer was released, which shows the agent reports wrong results as fluently as right ones.

### What we learned about working with an AI agent

- **It removes tooling friction.** Building 2013-era C code on a current Mac, reading its PDF manual and debugging its crash took minutes instead of an afternoon.
- **Independent checks are essential.** Every result we trusted was confirmed by a second, unrelated statistic. The wrong ones were the cases where no such check existed or none disagreed.
- **Ask it about uncertainty.** When asked "what is the uncertainty?", the agent explained why SweeD's CLR is not a calibrated likelihood and why a confidence interval needs simulations it had not run.
- **It does not know the competition context.** It repeatedly asked how submissions were scored; we never answered, so interval width stayed a heuristic.
- **Humans keep the decisions.** The agent proposed, the team chose. Keeping data download and submission in human hands made every consequential step deliberate.

## Software and reproducibility

All code, SweeD outputs and submission files are in our GitHub repository, [hucklebarry/GHIST-COB-2026-Single-Sweep](https://github.com/hucklebarry/GHIST-COB-2026-Single-Sweep). The repository's `README.md` gives setup and run steps, and `SWEED_SETUP.md` covers building SweeD. We did not build a Docker image; the analysis ran on macOS 27 (Apple Silicon).

| Software | Version | Role |
| --- | --- | --- |
| [SweeD](https://cme.h-its.org/exelixis/web/software/sweed/) | 3.2.1 (source tarball; binary reports 3.1) | CLR sweep scans |
| Python | 3.13.7 | Analysis and notebook |
| dadi | 2.4.5 | Exploratory SFS only; not used in the pipeline |
| scikit-allel | 1.3.13 | Windowed π, Tajima's D, haplotype statistics |
| cyvcf2 | 0.35.0 | VCF reading |
| NumPy / SciPy / pandas / matplotlib | 2.5.5 / 1.18.1 / 3.1.1 / 3.11.2 | Numerics and figures |
| Claude Code (model Claude Opus 5.5) | session of 2026-11-20 | AI coding agent (Use of AI) |

To reproduce the Final call:

1. Build SweeD with `make -f Makefile.gcc` after deleting the tarball's prebuilt Linux objects (`rm -f *.o SweeD SweeD-P`). Do not use the multi-threaded `Makefile.PTHREADS.gcc` build: it crashes with `Assertion failed: (pr >= 0.)` on these data.
2. `gunzip -k onesweep.final.vcf.gz` (SweeD reads plain-text VCF only).
3. Coarse scan: `SweeD -name fin2k -input onesweep.final.vcf -grid 2000 -folded` (about 3 minutes).
4. Save the SFS (`-grid 2 -folded -osfs chr9_folded.sfs`), extract 103.5–106 Mb, and fine-scan it: `SweeD -name finfine -input fin_region.vcf -grid 2501 -folded -isfs chr9_folded.sfs`.
5. Run the "Final data (chromosome 9)" cells of `GHIST_2026.ipynb` for the diversity check, figures and BED file.

## Limitations and next steps

Our intervals have no calibrated error bars, and we did not test how high SweeD's CLR can go under neutrality with this demography.

- **No neutral calibration.** Simulating neutral chromosomes with msprime, under a fitted demography and the real recombination map, would show how often neutrality alone produces a CLR of 400.
- **No positional error estimate.** Simulating sweeps at known positions and rerunning the pipeline would give the distribution of peak-to-truth distances, and with it a principled interval width.
- **Folded spectrum only.** The VCFs are tskit output, where REF is usually the ancestral allele. If so, an unfolded scan would have more power; we did not verify this.
- **Genetic-map coordinates need care.** Converting positions to cM helps in principle, but with sharp hotspots it creates false peaks. A method that models recombination directly would be better than our coordinate transform.

## References

- Nielsen R, Williamson S, Kim Y, Hubisz MJ, Clark AG, Bustamante C (2005). Genomic scans for selective sweeps using SNP data. *Genome Research* 15:1566–1575.
- Pavlidis P, Živković D, Stamatakis A, Alachiotis N (2013). SweeD: likelihood-based detection of selective sweeps in thousands of genomes. *Molecular Biology and Evolution* 30:2224–2234. Software: [SweeD](https://cme.h-its.org/exelixis/web/software/sweed/).
- Gutenkunst RN, Hernandez RD, Williamson SH, Bustamante CD (2009). Inferring the joint demographic history of multiple populations from multidimensional SNP frequency data. *PLoS Genetics* 5:e1000695. (dadi; exploratory use only)
- Miles A et al. scikit-allel: explore and analyse genetic variation. Zenodo.
- Pedersen BS, Quinlan AR (2017). cyvcf2: fast, flexible variant analysis with Python. *Bioinformatics* 33:1867–1869.
- Anthropic. Claude Code, model Claude Opus 5.5.

## Authors statement

&#91;Team member names, affiliations and contributions.\] The analysis was carried out interactively with the Claude Code agent as described in Use of AI; the team supplied the data and rules, directed the analysis, and chose the submissions.
