# Restored verbatim from the 2026-11-20 Claude Code session log (only temp-folder paths changed).
# Run from the repository root.
# Rewrite VCF POS as genetic position (units of 1e-6 cM -> integer), strictly increasing.
import sys, numpy as np, pandas as pd
mapf, vin, vout, keyout = sys.argv[1:5]
m = pd.read_csv(mapf, sep="\t"); pos = m["Position(bp)"].values; rate = m["Rate(cM/Mb)"].values
cm = np.concatenate([[0], np.cumsum(rate[:-1]*np.diff(pos)/1e6)])
last = 0; key = open(keyout, "w")
with open(vin) as f, open(vout, "w") as g:
    for line in f:
        if line.startswith("#"): g.write(line); continue
        c = line.split("\t", 2)
        bp = int(c[1]); gp = int(round(np.interp(bp, pos, cm) * 1e6))
        if gp <= last: gp = last + 1
        last = gp
        key.write(f"{gp}\t{bp}\n")
        g.write(f"{c[0]}\t{gp}\t{c[2]}")
