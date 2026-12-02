# Restored verbatim from the 2026-11-20 Claude Code session log (only temp-folder paths changed).
# Run from the repository root.
import numpy as np, pandas as pd
m = pd.read_csv("genetic_map_Hg38_chr7.txt", sep="\t"); pos=m["Position(bp)"].values; rate=m["Rate(cM/Mb)"].values
cm = np.concatenate([[0], np.cumsum(rate[:-1]*np.diff(pos)/1e6)])
g2bp = lambda u: np.interp(np.asarray(u)/1e6, cm, pos)
f = pd.read_csv("sweed_out/genfine.tsv", sep="\t", names=["g","L","a"])
i = f.L.idxmax(); pk = f.L[i]
print(f"Peak CLR {pk:.1f} at {f.g[i]/1e6:.4f} cM = {g2bp(f.g[i]):,.0f} bp")
for d in [2,10,25,50]:
    a=b=i
    while a>0 and f.L[a-1]>=pk-d: a-=1
    while b<len(f)-1 and f.L[b+1]>=pk-d: b+=1
    s,e = g2bp([f.g[a], f.g[b]])
    print(f"within {d:2d}: {s:,.0f}-{e:,.0f} bp ({(e-s)/1e3:.1f} kb, {(f.g[b]-f.g[a])/1e6*1e3:.1f} mcM)")
# half peak contiguous
a=b=i
while a>0 and f.L[a-1]>=pk/2: a-=1
while b<len(f)-1 and f.L[b+1]>=pk/2: b+=1
s,e=g2bp([f.g[a],f.g[b]]); print(f"half-peak: {s:,.0f}-{e:,.0f} ({(e-s)/1e3:.0f} kb)")
# secondary peaks
f["bp"]=g2bp(f.g)
for lo,hi in [(38.1e6,38.25e6),(38.35e6,38.5e6)]:
    sub=f[(f.bp>=lo)&(f.bp<hi)]; j=sub.L.idxmax(); print(f"max in {lo/1e6}-{hi/1e6} Mb: CLR {sub.L[j]:.0f} at {sub.bp[j]:,.0f}")
# pi & SNP-based neutral expectation
v = pd.read_csv("sweed_out/genetic_to_bp.tsv", sep="\t", names=["g","bp"])
