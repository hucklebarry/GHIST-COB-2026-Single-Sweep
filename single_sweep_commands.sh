#!/usr/bin/env bash
# Single-sweep analysis: the commands as actually run, in order.
#
# Source: the Claude Code session log of 2026-11-20 (times in UTC). The agent ran
# each command separately; this file collects them. Edits from the log:
# temporary-folder paths replaced, and inspection-only commands (ls, head,
# printing files) left out. Helper scripts the agent wrote to a temporary
# folder are restored verbatim in scripts/.
#
# This is a record, not an automated pipeline. Three steps depended on reading
# the output of the step before:
#   - the region to fine-scan (37-39.6 Mb on chr7, 103.5-106 Mb on chr9),
#     chosen from the coarse-scan peak;
#   - the interval rule: "CLR at least half the peak" for chr7,
#     "within 50 CLR units of the peak" for chr9;
#   - the chr9 BED file, typed from the printed within-50 interval.
#
# Run from the repository root after building tools/SweeD (see SWEED_SETUP.md).

# --- Setup (20:36) ----------------------------------------------------------
python3 -m venv .venv
.venv/bin/pip install numpy matplotlib scipy nlopt ipython ipykernel dadi cyvcf2 pandas nbconvert
.venv/bin/python -m ipykernel install --user --name ghist --display-name "Python (GHIST)"

# --- Build SweeD (20:59-21:00) ----------------------------------------------
# First build was multi-threaded (Makefile.PTHREADS.gcc -> SweeD-P). Its runs
# test200 (no -folded), f200, f16k and g2kP crashed with
# "Assertion failed: (pr >= 0.)" and none were used. The working build:
#   rm -f *.o SweeD && make -f Makefile.gcc && cp SweeD <repo>/tools/SweeD

gunzip -kf onesweep.testing.vcf.gz
mkdir -p sweed_out && cd sweed_out

# --- chr7 Testing: coarse scan (21:00) ---------------------------------------
../tools/SweeD -name g2kS -input ../onesweep.testing.vcf -grid 2000 -folded > g2kS.log 2>&1
tail -n +3 SweeD_Report.g2kS | awk 'NF==3' > g2kS.tsv
sort -k2,2gr g2kS.tsv | head -12                      # top CLR positions: peak near 38.28 Mb

# SNP density per 100 kb around the peak (21:03)
grep -v '^#' ../onesweep.testing.vcf | awk '$2>=37000000 && $2<41000000 {b=int($2/100000); c[b]++} END{for(k in c) print k/10, c[k]}' | sort -n

# --- chr7: fine scan (21:04) --------------------------------------------------
../tools/SweeD -name sfs -input ../onesweep.testing.vcf -grid 2 -folded -osfs chr7_folded.sfs > sfs.log 2>&1
(grep '^#' ../onesweep.testing.vcf; grep -v '^#' ../onesweep.testing.vcf | awk '$2>=37000000 && $2<39600000') > region_37_39.6.vcf
../tools/SweeD -name fine -input region_37_39.6.vcf -grid 2601 -folded -isfs chr7_folded.sfs > fine.log 2>&1
tail -n +3 SweeD_Report.fine | awk 'NF==3' > fine.tsv
sort -k2,2gr fine.tsv | head -8                       # peak 38,284,972

# --- chr7: submitted interval (21:05) -----------------------------------------
# Written by the notebook (GHIST_2026.ipynb, "Candidate region -> BED"): the
# contiguous stretch around the peak where CLR >= half the peak.
#   -> onesweep_testing_submission.bed = 7  38204015  38333940
cd ..
.venv/bin/jupyter nbconvert --to notebook --execute --inplace --ExecutePreprocessor.kernel_name=ghist GHIST_2026.ipynb
cd sweed_out

# Tighter alternatives, computed afterwards (21:16): within 2/10/25/50 CLR units
for d in 2 10 25 50; do awk -v d=$d 'NR>1 && $1+0>0{p[NR]=$1;l[NR]=$2; if($2>m){m=$2;i=NR}} END{t=m-d; a=i; while(a>2 && l[a-1]>=t)a--; b=i; while(b<NR && l[b+1]>=t)b++; printf "within %2d of peak (CLR>=%.0f): %d - %d  (%.1f kb)\n",d,t,p[a],p[b],(p[b]-p[a])/1000}' fine.tsv; done
cd ..

# --- chr7: genetic-map rescan (21:23-21:28; not used for any submission) ------
.venv/bin/python scripts/recmap.py                    # recombination rate around the peak
.venv/bin/python scripts/to_genetic.py genetic_map_Hg38_chr7.txt onesweep.testing.vcf sweed_out/chr7_genetic.vcf sweed_out/genetic_to_bp.tsv
cd sweed_out
../tools/SweeD -name gen2k -input chr7_genetic.vcf -grid 2000 -folded > gen2k.log 2>&1
(grep '^#' chr7_genetic.vcf; awk -F'\t' 'NR==FNR{ok[$1]=($2>=37000000 && $2<39600000); next} /^#/{next} ok[$2]' genetic_to_bp.tsv chr7_genetic.vcf) > region_genetic.vcf
../tools/SweeD -name genfine -input region_genetic.vcf -grid 3000 -folded -isfs chr7_folded.sfs > genfine.log 2>&1
tail -n +3 SweeD_Report.genfine | awk 'NF==3 && $1+0>0' > genfine.tsv
cd ..
.venv/bin/python scripts/back.py                      # genetic peak back to bp: 38,296,713

# Ne from Watterson's theta and pi, rough selection strength (21:28)
grep -v '^#' onesweep.testing.vcf | awk -F'\t' '{c=0; for(i=10;i<=NF;i++){c+=substr($i,1,1)+substr($i,3,1)} p+=2*c*(50-c)/(50*49)} END{print NR, p}' | .venv/bin/python -c "
import sys,math
S,P=map(float,sys.stdin.read().split()); L=159345973-35326; mu=1.44e-8
a=sum(1/i for i in range(1,50))
tw=S/a/L; tp=P/L
for name,t in [('Watterson',tw),('pi',tp)]: print(f'{name}: theta/bp={t:.3e}  Ne={t/(4*mu):,.0f}')
N=tp/(4*mu); alpha=1.619e-6
print(f'sweep strength s ~ r*ln(2N)/alpha = {1e-8*math.log(2*N)/alpha:.3f}')
"

# --- chr9 Final (22:34-22:41) ---------------------------------------------------
gunzip -kf onesweep.final.vcf.gz
.venv/bin/python scripts/to_genetic.py genetic_map_Hg38_chr9.txt onesweep.final.vcf sweed_out/chr9_genetic.vcf sweed_out/chr9_genetic_to_bp.tsv
cd sweed_out
../tools/SweeD -name fin2k    -input ../onesweep.final.vcf -grid 2000 -folded > fin2k.log 2>&1
../tools/SweeD -name fingen2k -input chr9_genetic.vcf -grid 2000 -folded -osfs chr9_folded.sfs > fingen2k.log 2>&1
for r in fin2k fingen2k; do tail -n +3 SweeD_Report.$r | awk 'NF==3 && $1+0>0' > $r.tsv; done
cd ..

# Ne for chr9
grep -v '^#' onesweep.final.vcf | awk -F'\t' '{c=0; for(i=10;i<=NF;i++){c+=substr($i,1,1)+substr($i,3,1)} p+=2*c*(50-c)/(50*49)} END{print NR, p}' | .venv/bin/python -c "
import sys
S,P=map(float,sys.stdin.read().split()); L=138394717-40910; mu=1.29e-8
a=sum(1/i for i in range(1,50))
for name,t in [('Watterson',S/a/L),('pi',P/L)]: print(f'{name}: theta/bp={t:.3e}  Ne={t/(4*mu):,.0f}')"

.venv/bin/python scripts/peaks9.py                    # distinct peaks: bp scan vs genetic scan
.venv/bin/python scripts/div9.py                      # pi and Tajima's D in 100 kb windows

# Fine scans of 103.5-106 Mb, base-pair and genetic coordinates
cd sweed_out
(grep '^#' ../onesweep.final.vcf; grep -v '^#' ../onesweep.final.vcf | awk '$2>=103500000 && $2<106000000') > fin_region.vcf
(grep '^#' chr9_genetic.vcf; awk -F'\t' 'NR==FNR{ok[$1]=($2>=103500000 && $2<106000000); next} /^#/{next} ok[$2]' chr9_genetic_to_bp.tsv chr9_genetic.vcf) > fin_region_gen.vcf
../tools/SweeD -name finfine    -input fin_region.vcf     -grid 2501 -folded -isfs chr9_folded.sfs > finfine.log 2>&1
../tools/SweeD -name fingenfine -input fin_region_gen.vcf -grid 3000 -folded -isfs chr9_folded.sfs > fingenfine.log 2>&1
for r in finfine fingenfine; do tail -n +3 SweeD_Report.$r | awk 'NF==3 && $1+0>0' > $r.tsv; done
cd ..
.venv/bin/python scripts/fine9.py                     # peak, within-10/50 and half-peak intervals

# --- chr9: submitted interval (22:41) -----------------------------------------
# Typed from fine9.py's "within 50" line (104,593,776-104,670,760), start
# converted to 0-based BED.
printf '9\t104593775\t104670760\n' > onesweep_final_submission.bed
