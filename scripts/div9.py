# Restored verbatim from the 2026-11-20 Claude Code session log (only temp-folder paths changed).
# Run from the repository root.
import numpy as np, cyvcf2
v = cyvcf2.VCF("onesweep.final.vcf.gz")
P=[];C=[];H=[]
for r in v:
    g=r.genotype.array()[:,:2]; P.append(r.POS); C.append(g.sum())
P=np.array(P); C=np.array(C); n=50
pi_site = 2*C*(n-C)/(n*(n-1))
fold = np.minimum(C, n-C)
W=100_000; start=40910; end=138394717
edges=np.arange(start, end+W, W); idx=np.digitize(P,edges)-1
nb=len(edges)-1
pi=np.bincount(idx,weights=pi_site,minlength=nb)[:nb]/W
S=np.bincount(idx,minlength=nb)[:nb]
a1=sum(1/i for i in range(1,n)); a2=sum(1/i**2 for i in range(1,n))
b1=(n+1)/(3*(n-1)); b2=2*(n*n+n+3)/(9*n*(n-1)); c1=b1-1/a1; c2=b2-(n+2)/(a1*n)+a2/a1**2
e1=c1/a1; e2=c2/(a1*a1+a2)
piw=pi*W; D=np.where(S>0,(piw-S/a1)/np.sqrt(e1*S+e2*S*(S-1)+1e-12),np.nan)
mid=edges[:-1]+W/2
pct=lambda x,arr: (np.nanmean(arr<=x)*100)
print(f"windows {nb}; median pi {np.median(pi):.2e}; median D {np.nanmedian(D):.2f}")
for c in [104.62e6,104.79e6,93.91e6,92.30e6,123.32e6,126.03e6,111.33e6,81.85e6]:
    i=int((c-start)//W)
    lo=max(0,i-1); hi=i+2
    pmin=pi[lo:hi].min(); dmin=np.nanmin(D[lo:hi])
    print(f"{c/1e6:7.2f} Mb: min pi(+-100kb) {pmin:.2e} (pct {pct(pmin,pi):4.1f}), min D {dmin:5.2f} (pct {pct(dmin,D):4.1f}), SNPs {S[lo:hi].tolist()}")
print("\nLowest-pi windows genome-wide:")
for i in np.argsort(pi)[:10]: print(f"  {mid[i]/1e6:7.2f} Mb pi {pi[i]:.2e} D {D[i]:5.2f} S {S[i]}")
np.save("sweed_out/div9.npy", np.vstack([mid,pi,D,S]))
