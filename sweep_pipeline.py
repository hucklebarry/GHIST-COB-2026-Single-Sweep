#!/usr/bin/env python3
"""Single-sweep pipeline: locate one hard selective sweep on a chromosome.

Steps, all decided in code:
  1. Coarse SweeD scan of the whole chromosome (folded SFS), saving the
     chromosome-wide SFS.
  2. Fine SweeD scan at ~1 kb spacing over a fixed window centred on the
     coarse peak, against that SFS.
  3. Interval = contiguous fine-scan points within --within CLR units of the peak.
  4. Independent check: pi and Tajima's D in fixed base-pair windows, reporting
     where the windows overlapping the interval rank on the chromosome.
  5. Write the BED file (0-based start), a summary and a figure.

Usage (from the repository root, after building tools/SweeD per SWEED_SETUP.md):
  .venv/bin/python sweep_pipeline.py --vcf onesweep.final.vcf.gz --out results/final_chr9
"""
import argparse
import os
import gzip
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def parse_args():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--vcf", required=True, help="phased VCF, plain or .gz, one chromosome")
    p.add_argument("--out", required=True, help="output directory")
    p.add_argument("--sweed", default="tools/SweeD", help="single-threaded SweeD binary (default tools/SweeD)")
    p.add_argument("--coarse-grid", type=int, default=2000, help="grid points for the whole-chromosome scan (default 2000)")
    p.add_argument("--half-width", type=float, default=1.25e6, help="fine-scan region = coarse peak +/- this many bp (default 1.25 Mb)")
    p.add_argument("--fine-step", type=int, default=1000, help="fine-scan grid spacing in bp (default 1000)")
    p.add_argument("--within", type=float, default=50, help="interval = points within this many CLR units of the peak (default 50)")
    p.add_argument("--window", type=int, default=100_000, help="pi / Tajima's D window size in bp (default 100 kb)")
    p.add_argument("--no-plot", action="store_true", help="skip the figure")
    return p.parse_args()


def run_sweed(sweed, name, vcf, grid, workdir, extra=()):
    for f in workdir.glob(f"SweeD_*.{name}"):
        f.unlink()
    cmd = [os.path.relpath(sweed, workdir), "-name", name, "-input", str(vcf), "-grid", str(grid), "-folded", *extra]
    print("  $", " ".join(cmd), flush=True)
    with open(workdir / f"{name}.log", "w") as log:
        subprocess.run(cmd, cwd=workdir, stdout=log, stderr=subprocess.STDOUT, check=True)
    rep = pd.read_csv(workdir / f"SweeD_Report.{name}", sep="\t", comment="/").dropna()
    rep.columns = ["pos", "clr", "alpha"]
    return rep.astype({"pos": int})


def contiguous_interval(df, threshold):
    """Contiguous run of points with clr >= threshold around the maximum."""
    clr = df.clr.to_numpy()
    i = int(clr.argmax())
    lo = hi = i
    while lo > 0 and clr[lo - 1] >= threshold:
        lo -= 1
    while hi < len(clr) - 1 and clr[hi + 1] >= threshold:
        hi += 1
    return int(df.pos.iloc[lo]), int(df.pos.iloc[hi])


def window_stats(vcf_path, window):
    """pi per bp, SNP count and Tajima's D in fixed base-pair windows."""
    import cyvcf2

    pos, count, n = [], [], None
    for rec in cyvcf2.VCF(str(vcf_path)):
        gt = rec.genotype.array()[:, :2]
        n = gt.size if n is None else n
        pos.append(rec.POS)
        count.append(gt.sum())
    pos, count = np.array(pos), np.array(count)
    start, end = pos.min(), pos.max()
    edges = np.arange(start, end + window, window)
    nb = len(edges) - 1
    idx = np.digitize(pos, edges) - 1
    pi_site = 2 * count * (n - count) / (n * (n - 1))
    pi = np.bincount(idx, weights=pi_site, minlength=nb)[:nb] / window
    S = np.bincount(idx, minlength=nb)[:nb]
    a1 = sum(1 / i for i in range(1, n)); a2 = sum(1 / i**2 for i in range(1, n))
    b1 = (n + 1) / (3 * (n - 1)); b2 = 2 * (n * n + n + 3) / (9 * n * (n - 1))
    c1 = b1 - 1 / a1; c2 = b2 - (n + 2) / (a1 * n) + a2 / a1**2
    e1, e2 = c1 / a1, c2 / (a1**2 + a2)
    with np.errstate(invalid="ignore", divide="ignore"):
        D = (pi * window - S / a1) / np.sqrt(e1 * S + e2 * S * (S - 1))
    return pd.DataFrame({"start": edges[:-1], "end": edges[1:], "pi": pi, "snps": S, "tajima_d": D}), n


def main():
    a = parse_args()
    root = Path.cwd()
    vcf_in = Path(a.vcf).resolve()
    sweed = (root / a.sweed).resolve()
    out = Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    if not sweed.exists():
        sys.exit(f"SweeD binary not found at {sweed}; build it per SWEED_SETUP.md")

    # SweeD reads plain-text VCF only
    vcf = out / "input.vcf"
    print("[0] preparing plain-text VCF", flush=True)
    opener = gzip.open if vcf_in.suffix == ".gz" else open
    with opener(vcf_in, "rt") as src, open(vcf, "w") as dst:
        shutil.copyfileobj(src, dst)
    chrom = next(l.split("\t", 1)[0] for l in open(vcf) if not l.startswith("#"))

    print("[1] coarse scan of the whole chromosome", flush=True)
    coarse = run_sweed(sweed, "coarse", vcf.name, a.coarse_grid, out, ["-osfs", "chromosome.sfs"])
    cpk = coarse.loc[coarse.clr.idxmax()]
    others = coarse[(coarse.pos < cpk.pos - a.half_width) | (coarse.pos > cpk.pos + a.half_width)]
    print(f"    peak CLR {cpk.clr:.1f} at {int(cpk.pos):,}; highest outside the fine region {others.clr.max():.1f}")

    print("[2] fine scan around the coarse peak", flush=True)
    r0, r1 = int(cpk.pos - a.half_width), int(cpk.pos + a.half_width)
    region = out / "region.vcf"
    with open(vcf) as src, open(region, "w") as dst:
        for line in src:
            if line.startswith("#"):
                dst.write(line)
            else:
                p = int(line.split("\t", 2)[1])
                if r0 <= p < r1:
                    dst.write(line)
                elif p >= r1:
                    break
    grid = (r1 - r0) // a.fine_step + 1
    fine = run_sweed(sweed, "fine", region.name, grid, out, ["-isfs", "chromosome.sfs"])
    fpk = fine.loc[fine.clr.idxmax()]
    print(f"    peak CLR {fpk.clr:.1f} at {int(fpk.pos):,}")

    print(f"[3] interval: points within {a.within:g} CLR units of the peak", flush=True)
    s, e = contiguous_interval(fine, fpk.clr - a.within)
    bed = out / "sweep.bed"
    bed.write_text(f"{chrom}\t{s - 1}\t{e}\n")
    print(f"    {s:,}-{e:,} ({(e - s) / 1e3:.1f} kb) -> {os.path.relpath(bed)}")

    print(f"[4] diversity check: pi and Tajima's D in {a.window // 1000} kb windows", flush=True)
    win, n = window_stats(vcf_in, a.window)
    win.to_csv(out / "windows.tsv", sep="\t", index=False)
    hit = win[(win.end > s) & (win.start <= e)]
    pi_rank = int((win.pi < hit.pi.min()).sum()) + 1
    d_rank = int((win.tajima_d < hit.tajima_d.min()).sum()) + 1
    ratio = win.pi.median() / max(hit.pi.min(), 1e-12)
    check = "PASS" if pi_rank <= max(1, round(0.01 * len(win))) else "CHECK MANUALLY"
    print(f"    lowest pi in interval: rank {pi_rank} of {len(win)} windows ({ratio:.0f}x below median); "
          f"Tajima's D min {hit.tajima_d.min():.2f} (rank {d_rank}) -> {check}")

    summary = out / "summary.txt"
    summary.write_text(
        f"input\t{vcf_in.name}\nchromosome\t{chrom}\nhaplotypes\t{n}\n"
        f"coarse_peak\t{int(cpk.pos)}\tCLR {cpk.clr:.1f}\nbackground_max_CLR\t{others.clr.max():.1f}\n"
        f"fine_region\t{r0}-{r1}\nfine_peak\t{int(fpk.pos)}\tCLR {fpk.clr:.1f}\n"
        f"interval_rule\twithin {a.within:g} CLR units of the peak\n"
        f"interval\t{s}-{e}\t{(e - s) / 1e3:.1f} kb\nbed\t{chrom}\t{s - 1}\t{e}\n"
        f"pi_rank\t{pi_rank} of {len(win)}\t{ratio:.0f}x below median\n"
        f"tajima_d_min\t{hit.tajima_d.min():.2f}\trank {d_rank}\ndiversity_check\t{check}\n"
    )
    for f in (vcf, region):
        f.unlink()

    if not a.no_plot:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(3, 1, figsize=(11, 9))
        ax[0].plot(coarse.pos / 1e6, coarse.clr, lw=0.8)
        ax[0].axvspan(r0 / 1e6, r1 / 1e6, color="0.85", zorder=0)
        ax[0].set(ylabel="CLR", title=f"Coarse SweeD scan, chr{chrom} (shaded: fine-scan region)")
        mid = (win.start + win.end) / 2e6
        ax[1].plot(mid, win.pi, lw=0.8, color="tab:green")
        ax[1].axvline(fpk.pos / 1e6, color="red", ls="--", lw=0.6)
        ax[1].set(ylabel="pi per bp", title=f"Nucleotide diversity, {a.window // 1000} kb windows")
        ax[2].plot(fine.pos / 1e6, fine.clr, lw=0.8)
        ax[2].axvspan(s / 1e6, e / 1e6, color="tab:orange", alpha=0.3, label=f"interval ({(e - s) / 1e3:.0f} kb)")
        ax[2].axvline(fpk.pos / 1e6, color="red", ls="--", lw=0.6)
        ax[2].set(xlabel=f"chr{chrom} position (Mb)", ylabel="CLR", title=f"Fine scan ({a.fine_step} bp grid)")
        ax[2].legend(loc="upper right")
        plt.tight_layout()
        fig.savefig(out / "sweep.png", dpi=150)
        print(f"    figure -> {os.path.relpath(out / 'sweep.png')}")
    print("done", flush=True)


if __name__ == "__main__":
    main()
