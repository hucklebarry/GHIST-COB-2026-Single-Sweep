# Restored verbatim from the 2026-11-20 Claude Code session log (only temp-folder paths changed).
# Run from the repository root.
import numpy as np, pandas as pd, math
m = pd.read_csv("genetic_map_Hg38_chr9.txt", sep="\t"); pos=m["Position(bp)"].values; rate=m["Rate(cM/Mb)"].values
cm = np.concatenate([[0], np.cumsum(rate[:-1]*np.diff(pos)/1e6)])
g2bp = lambda u: np.interp(np.asarray(u)/1e6, cm, pos)
b = pd.read_csv("sweed_out/finfine.tsv",sep="\t",names=["bp","L","a"])
g = pd.read_csv("sweed_out/fingenfine.tsv",sep="\t",names=["g","L","a"]); g["bp"]=g2bp(g.g)
def report(f,name):
    i=f.L.idxmax(); pk=f.L[i]
    print(f"{name}: peak CLR {pk:.1f} at {f.bp[i]:,.0f}  alpha {f.a[i]:.3g}")
    for d in [10,50]:
        a=bb=i
        while a>0 and f.L[a-1]>=pk-d: a-=1
        while bb<len(f)-1 and f.L[bb+1]>=pk-d: bb+=1
        print(f"   within {d}: {f.bp[a]:,.0f}-{f.bp[bb]:,.0f} ({(f.bp[bb]-f.bp[a])/1e3:.1f} kb)")
    a=bb=i
    while a>0 and f.L[a-1]>=pk/2: a-=1
    while bb<len(f)-1 and f.L[bb+1]>=pk/2: bb+=1
    print(f"   half-peak: {f.bp[a]:,.0f}-{f.bp[bb]:,.0f} ({(f.bp[bb]-f.bp[a])/1e3:.0f} kb)")
    return f.a[i]
report(b,"bp scan"); ag=report(g,"genetic scan")
print("\nrecombination rate (cM/Mb) in 50 kb bins:")
for a in np.arange(104.3e6,105.05e6,50e3):
    r=(np.interp(a+50e3,pos,cm)-np.interp(a,pos,cm))/0.05; print(f"  {a/1e6:7.2f}: {r:6.2f} "+"#"*min(60,int(r*5)))
N=1.099e-3/(4*1.29e-8)
print(f"\ns ~ {1e-8*math.log(2*N)/ag:.3f}")
v=pd.read_csv("sweed_out/chr9_genetic_to_bp.tsv",sep="\t",names=["g","bp"]).bp.values
w=v[(v>104.55e6)&(v<104.8e6)]; gaps=np.diff(w); j=np.argsort(gaps)[::-1][:5]
print("largest SNP gaps 104.55-104.8 Mb:",[(int(w[k]),int(w[k+1]),int(gaps[k])) for k in j])
