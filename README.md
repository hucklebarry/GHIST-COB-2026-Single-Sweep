# GHIST 2026: selective sweep detection

This repo holds our work on two challenges from the GHIST (Genomic History Inference Strategies Tournament) competition:

- **Single sweep:** one hard selective sweep somewhere on the chromosome; everything else evolves neutrally.
- **Soft sweep:** one soft selective sweep, and exons evolve under background selection.

Each challenge has a **Testing** dataset (simulated on human chromosome 7) and a **Final** dataset (simulated on human chromosome 9). All the data is simulated with tskit (the VCF header says `##source=tskit`, and the samples are named `tsk_0`…`tsk_24`): 25 phased diploid individuals (50 haplotypes) per file. A submission is a BED file giving the region we think was swept.

## Results

| Challenge | Data | Our submission (BED) | Truth | Method |
|---|---|---|---|---|
| Single sweep | Testing (chr7) | `7  38204015  38333940` | not released to us | SweeD (base-pair coordinates) |
| Single sweep | Final (chr9) | `9  104593775  104670760` | — | SweeD, confirmed by a dip in diversity (π) |
| Soft sweep | Testing (chr7) | `7  74843552  74919913` ❌ | `7  16583787  16583788` | Combined SweeD / nSL / H12 / π score: **wrong** |
| Soft sweep | Final (chr9) | `9  115253000  115303000` | — | Lowest-π 50 kb window (calibrated on the Testing truth) |

The submission files are `onesweep_*_submission.bed` and `softsweep_*_submission.bed`.

## Repository layout

```
GHIST_2026.ipynb            main notebook: exploratory dadi SFS, SweeD results, plots, BED output
SWEED_SETUP.md              how to build and run SweeD on macOS
sweep_pipeline.py           reusable single-sweep pipeline (VCF in, BED + summary + figure out)
results/                    pipeline output for the Testing and Final data
single_sweep_commands.sh    every single-sweep command as actually run, in order (from the session log)
scripts/                    helper scripts used by those commands
popfile.txt                 sample → population map for dadi (all samples are "tsk")
onesweep.{testing,final}.vcf.gz     single-sweep data
softsweep.{testing,final}.vcf.gz    soft-sweep data
genetic_map_Hg38_chr{7,9}.txt       HapMap recombination maps (cM/Mb)
ensembl_havana_exons_{7,9}.txt      exon coordinates (start, end)
{7,9}.accessible.bed                accessible region (one continuous interval per chromosome)
sweed_out/                  SweeD reports (SweeD_Report.*), SFS files, window statistics
*_submission.bed            our submissions
```

Not committed (see `.gitignore`): `.venv/`, `tools/` (compiled SweeD), and uncompressed `*.vcf` files.

## Setup

You need macOS or Linux, Python 3.10+, and a C compiler (on macOS: `xcode-select --install`).

```bash
git clone <this repo> && cd GHIST

# 1. Python environment + Jupyter kernel
python3 -m venv .venv
.venv/bin/pip install numpy scipy matplotlib pandas nlopt dadi cyvcf2 scikit-allel ipykernel nbconvert
.venv/bin/python -m ipykernel install --user --name ghist --display-name "Python (GHIST)"

# 2. Uncompressed VCFs (SweeD can't read .gz)
gunzip -k *.vcf.gz

# 3. Build SweeD into tools/; full instructions and pitfalls in SWEED_SETUP.md
```

Then open `GHIST_2026.ipynb`, choose the **Python (GHIST)** kernel, and run all cells. Two cells near the top (`filename = …` and `popfile = …`) contain absolute paths. Change them to plain file names (`"onesweep.testing.vcf.gz"`, `"popfile.txt"`) if they still point at someone else's machine.

## Reusable pipeline (single sweep)

`sweep_pipeline.py` runs the whole single-sweep method on any one-chromosome VCF, with every choice made in code:

```bash
.venv/bin/python sweep_pipeline.py --vcf onesweep.final.vcf.gz --out results/final_chr9
```

1. Coarse SweeD scan of the whole chromosome (2,000 grid points, folded SFS), saving the chromosome-wide SFS.
2. Fine scan at 1 kb spacing over the coarse peak ± 1.25 Mb, against that SFS.
3. Interval = grid points within 50 CLR units of the fine-scan peak, written as a BED file.
4. Diversity check: π and Tajima's D in 100 kb windows. It reports PASS if the interval holds a window in the lowest 1% of π on the chromosome.
5. Writes `summary.txt` and `sweep.png` to the output folder.

Every setting is a flag (`--within`, `--half-width`, `--fine-step`, `--window`, `--coarse-grid`); `--help` lists them. It takes about 3 minutes per chromosome.

Results on the challenge data (in `results/`):

| Data | Pipeline interval | Diversity check | Our submission (made by hand before the pipeline existed) |
|---|---|---|---|
| Testing (chr7) | 38,252,984–38,296,980 (44 kb) | PASS (π rank 3 of 1,594) | 38,204,016–38,333,940 (130 kb, "above half the peak") |
| Final (chr9) | 104,594,568–104,668,560 (74 kb) | PASS (π rank 1 of 1,384) | 104,593,776–104,670,760 (77 kb, "within 50") |

The chr9 interval differs slightly because the pipeline's fine-scan region is centred on the coarse peak, so its grid points fall in slightly different places. `single_sweep_commands.sh` is the record of the commands we actually ran for the submissions.

## What we did

### 1. Genome-wide summary

The first notebook cells build a folded site frequency spectrum (SFS) with dadi (`projections=[25]`, `polarized=False`) and print Watterson's θ, π and Tajima's D. This was an initial exploration: **no later calculation uses the dadi output.** SweeD builds its own background spectrum from the VCF.

Effective population size (Ne) was instead estimated from Watterson's θ and π computed directly on the VCF (all 50 haplotypes), divided by 4μ (chr7: μ = 1.44e-8, chr9: μ = 1.29e-8). That gives roughly 14,000–17,000 for chr7 and about 20,000 for chr9. Ne is used only for the rough selection-coefficient estimate, not for locating the sweep.

### 2. Single sweep: SweeD

[SweeD](https://cme.h-its.org/exelixis/web/software/sweed/) computes a composite likelihood ratio (CLR) at grid points along the chromosome: how much better a sweep explains the local allele frequencies than the chromosome-wide background does.

```bash
cd sweed_out
# coarse scan of the whole chromosome (~80 kb grid, ~3 min)
../tools/SweeD -name g2kS -input ../onesweep.testing.vcf -grid 2000 -folded
# save the chromosome-wide SFS, then rescan the peak region at 1 kb against it
../tools/SweeD -name sfs  -input ../onesweep.testing.vcf -grid 2 -folded -osfs chr7_folded.sfs
../tools/SweeD -name fine -input region_37_39.6.vcf -grid 2601 -folded -isfs chr7_folded.sfs
```

(`region_*.vcf` is the VCF header plus the SNPs in that range, cut out with `awk`; see SWEED_SETUP.md.)

- **Testing (chr7):** a single peak, CLR 324 at 38,284,972 in the fine scan. Apart from one isolated grid point at 40.20 Mb (CLR 53, neighbours near 0), nothing else on the chromosome scored above about 19.
- **Final (chr9):** a single peak, CLR 418 at about 104.62 Mb. The 100 kb windows there have the lowest π on the chromosome (about 60× below the median) and the most negative Tajima's D (−2.7).

**Interval width:** we reported every grid point within N CLR units of the peak. N = 10, 50 or half the peak gives intervals of roughly 25 kb, 75 kb and 170 kb. SweeD's CLR is not a calibrated likelihood, so none of these is a true confidence interval.

**Genetic-map coordinates (tried, then dropped for chr9).** We also rewrote the VCF positions as genetic distance (cM, via `to_genetic()` in the notebook) so that SweeD would account for recombination. On chr7 this moved the peak by only 12 kb. On chr9 it produced false peaks at sharp recombination hotspots (up to 46 cM/Mb): the conversion stretches a hotspot into a long stretch with few SNPs, which SweeD reads as a sweep. **Use base-pair coordinates, and check the result against windowed π.**

### 3. Soft sweep: what failed and what worked

**What failed (our Testing submission).** We ran SweeD (10 kb grid), the haplotype statistics H12 and H2/H1 (Garud et al.) and nSL (both via scikit-allel), and π in windows of 200 SNPs, then combined their ranks into a single score. That score pointed to 74.89 Mb. The true site was 16.58 Mb. At the true site, SweeD, nSL and H12 showed nothing unusual (H12 was below average).

**What the truth showed.** In fixed **50 kb windows**, the true site had the **lowest π and the fewest SNPs on the whole chromosome** (42 SNPs against a median of 217), with a normal Tajima's D and few exons. That's what a very soft sweep looks like: diversity is lost, but no single haplotype dominates and the allele frequencies don't skew. Windows with a fixed number of SNPs had hidden exactly this "too few SNPs" signal.

**Final method:**
1. Compute π in 50 kb windows sliding by 12.5 kb. Drop windows that run outside the accessible region (the window at the end of the chromosome was an artifact).
2. Take the lowest-π window and check that it isn't exon-rich, so background selection can't explain it.
3. Locate the site by sliding a 50 kb window in 1 kb steps and taking the centre of the lowest-π window. On the Testing data this landed **2.8 kb** from the true site. 25 kb windows were noisier (11 kb off).

```python
import numpy as np, allel
cs = allel.read_vcf("softsweep.final.vcf.gz", fields=["variants/POS", "calldata/GT"])
P = cs["variants/POS"]
H = allel.GenotypeArray(cs["calldata/GT"]).to_haplotypes()
n = H.shape[1]; c = H.count_alleles()[:, 1].astype(float)
cum = np.concatenate([[0], np.cumsum(2 * c * (n - c) / (n * (n - 1)))])

W, step = 50_000, 1_000
starts = np.arange(P.min(), P.max() - W, step)
pi = (cum[np.searchsorted(P, starts + W)] - cum[np.searchsorted(P, starts)]) / W
best = starts[pi.argmin()]
print(f"lowest-pi window {best:,}-{best + W:,}, centre {best + W // 2:,}")
```

**Final (chr9) result:** 115.253–115.303 Mb. π there is 14× below the median, with 31 SNPs against a median of 222 and no exons. The next-lowest region has about 4× higher π.

**Caveat:** this rule is calibrated on a single Testing example. If the Final data used a different sweep age or degree of softness, it may not carry over.

## Lessons learned

- **Use the single-threaded SweeD.** The multi-threaded build (`SweeD-P`) crashes with `Assertion failed: (pr >= 0.)`.
- **Grid spacing matters.** Soft-sweep CLR peaks were about 8 kb wide; an 80 kb grid stepped right over them.
- **Check every candidate against plain windowed π and SNP counts in base pairs.** They don't depend on the recombination map, and they were the decisive signal in two of the four datasets.
- **Use fixed base-pair windows, not windows of a fixed number of SNPs.** Fixed-SNP windows hide regions where SNPs are missing.
- **Background selection (exons) had little effect here.** None of the statistics correlated with exon density (|ρ| < 0.06).

