# Running SweeD on macOS (GHIST)

SweeD is only distributed as a "Linux" tarball, but it's plain C and builds on macOS (Intel or Apple Silicon) with no changes to the code. You just need to delete the Linux files it ships with and build the **single-threaded** version.

## 1. Prerequisites

Install Apple's compiler tools, if you haven't already:

```bash
xcode-select --install
```

This gives you `gcc` (actually clang) and `make`. You don't need Homebrew or any extra libraries, and MPFR and DMTCP are only needed for optional SweeD features.

## 2. Download and build

Run these from the GHIST project folder:

```bash
mkdir -p tools build && cd build
curl -LO https://cme.h-its.org/exelixis/resource/download/software/SweeD_v3.2.1_Linux.tar.gz
tar xzf SweeD_v3.2.1_Linux.tar.gz
cd SweeD_v3.2.1_Linux

# The tarball contains prebuilt Linux object files and a Linux binary.
# They won't run on a Mac, and make will reuse them unless you delete them.
rm -f *.o SweeD SweeD-P

make -f Makefile.gcc          # builds ./SweeD (single-threaded)
cp SweeD ../../tools/
cd ../..
tools/SweeD -version           # quick check
```

The build prints some compiler warnings; you can ignore them.

### Pitfalls

- **Don't use the multi-threaded build** (`Makefile.PTHREADS.gcc` → `SweeD-P`). It builds, but on the GHIST data it crashes partway through with
  `Assertion failed: (pr >= 0.), function getProb_Total, file SweeD_CLR.c, line 193`.
  This happens in both folded and unfolded mode. The single-threaded `SweeD` runs the same analysis without crashing.
- **Run `rm -f *.o` whenever you switch makefiles.** The makefiles share object file names, so `make` will silently reuse objects built with the other settings. That can give you a "single-threaded" binary that still asks for `-threads`.
- **Unfolded mode crashed** too, with the same assertion, in the threaded build. Unfolded mode with the single-threaded build hasn't been tested yet. We use `-folded`, because the VCF has no ancestral-allele (`AA`) field.

## 3. Prepare the input

SweeD reads plain-text VCFs only:

```bash
gunzip -k onesweep.testing.vcf.gz      # -k keeps the .gz
```

The GHIST accessibility maps (`7.accessible.bed`) are one continuous interval per chromosome, so you don't need to mask anything.

## 4. Run

```bash
mkdir -p sweed_out && cd sweed_out

# Whole chromosome, 2000 grid points (~80 kb spacing): about 3 minutes
../tools/SweeD -name g2kS -input ../onesweep.testing.vcf -grid 2000 -folded

# Save the chromosome-wide SFS (the -grid 2 run is just a quick way to write it out)
../tools/SweeD -name sfs -input ../onesweep.testing.vcf -grid 2 -folded -osfs chr7_folded.sfs

# Fine scan: 1 kb grid over the peak region, compared against the whole-chromosome SFS
(grep '^#' ../onesweep.testing.vcf; grep -v '^#' ../onesweep.testing.vcf \
   | awk '$2>=37000000 && $2<39600000') > region_37_39.6.vcf
../tools/SweeD -name fine -input region_37_39.6.vcf -grid 2601 -folded -isfs chr7_folded.sfs
```

The results go to `SweeD_Report.<name>`, a tab-separated file with the columns `Position`, `Likelihood` (the CLR score; higher means stronger sweep evidence) and `Alpha`. `SweeD_Info.<name>` records the run settings. The notebook `GHIST_2026.ipynb` loads these reports, plots them, and writes the BED file for submission.

## 5. Python environment for the notebook

```bash
python3 -m venv .venv
.venv/bin/pip install numpy scipy matplotlib pandas nlopt dadi cyvcf2 ipykernel
.venv/bin/python -m ipykernel install --user --name ghist --display-name "Python (GHIST)"
```

Then, in VS Code or Jupyter, pick the **Python (GHIST)** kernel.
