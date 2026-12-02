# Restored verbatim from the 2026-11-20 Claude Code session log (only temp-folder paths changed).
# Run from the repository root.
import numpy as np, pandas as pd
m = pd.read_csv("genetic_map_Hg38_chr7.txt", sep="\t")
pos = m["Position(bp)"].values; rate = m["Rate(cM/Mb)"].values
cm = np.concatenate([[0], np.cumsum(rate[:-1]*np.diff(pos)/1e6)])
print(f"map {pos[0]:,}-{pos[-1]:,}; total {cm[-1]:.1f} cM; mean {cm[-1]/((pos[-1]-pos[0])/1e6):.3f} cM/Mb")
for a in np.arange(37.8e6, 38.8e6, 50e3):
    b=a+50e3; r=(np.interp(b,pos,cm)-np.interp(a,pos,cm))/0.05
    print(f"{a/1e6:6.2f}-{b/1e6:6.2f} Mb: {r:6.3f} cM/Mb " + "#"*int(r*10))
