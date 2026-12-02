# Restored verbatim from the 2026-11-20 Claude Code session log (only temp-folder paths changed).
# Run from the repository root.
import numpy as np, pandas as pd
m = pd.read_csv("genetic_map_Hg38_chr9.txt", sep="\t"); pos=m["Position(bp)"].values; rate=m["Rate(cM/Mb)"].values
cm = np.concatenate([[0], np.cumsum(rate[:-1]*np.diff(pos)/1e6)])
g2bp = lambda u: np.interp(np.asarray(u)/1e6, cm, pos)
def peaks(df, sep=1e6, k=8):
    out=[]
    for _,r in df.sort_values("L",ascending=False).iterrows():
        if all(abs(r.bp-o)>sep for o,_ in out): out.append((r.bp,r.L))
        if len(out)==k: break
    return out
b = pd.read_csv("sweed_out/fin2k.tsv",sep="\t",names=["bp","L","a"])
g = pd.read_csv("sweed_out/fingen2k.tsv",sep="\t",names=["g","L","a"]); g["bp"]=g2bp(g.g)
print("bp scan distinct peaks:"); [print(f"  {p/1e6:8.3f} Mb  CLR {l:6.1f}") for p,l in peaks(b)]
print("genetic scan distinct peaks:"); [print(f"  {p/1e6:8.3f} Mb  CLR {l:6.1f}") for p,l in peaks(g)]
print(f"genetic scan median {g.L.median():.2f}, bp scan median {b.L.median():.2f}")
# grid spacing in bp for genetic scan near peaks
for p,_ in peaks(g,k=5):
    i=(g.bp-p).abs().idxmin(); print(f"  grid spacing near {p/1e6:.2f} Mb: {(g.bp[min(i+1,len(g)-1)]-g.bp[max(i-1,0)])/2/1e3:.0f} kb; local rate {np.interp(p,pos,rate):.2f} cM/Mb")
