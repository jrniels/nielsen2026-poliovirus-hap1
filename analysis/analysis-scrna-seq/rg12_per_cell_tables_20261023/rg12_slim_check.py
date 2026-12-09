"""Check on rg12_slim.py: in every slim file, the header and 5 rows (the top gene, IQGAP1 if present, PV_genome, 2 random genes; seed
20261024) are identical to the full protein-coding file. Output: rg12_slim_check.out.txt."""
import gzip, numpy as np
rng = np.random.default_rng(20261024)
for tag in ["raw_counts", "normalized"]:
    for name in ["mock", "30min", "60min", "90min", "60+30min", "60+60min"]:
        S = {l.split(",", 1)[0]: l.rstrip("\n") for l in open(f"expt3_slim_{tag}_{name}.csv")}; hs = S.pop("gene"); gl = list(S)
        pick = [gl[0], "PV_genome"] + (["IQGAP1"] if "IQGAP1" in S else []) + list(rng.choice(gl[1:-1], 2, replace=False))
        P = {}
        with gzip.open(f"expt3_protein_coding_{tag}_{name}.csv.gz", "rt") as fh:
            hp = fh.readline().rstrip("\n")
            for l in fh:
                g = l.split(",", 1)[0]
                if g in pick: P[g] = l.rstrip("\n")
        print("%-10s %-9s rows %d | header + %d rows identical to the full file: %s" % (tag, name, len(S), len(pick), hs == hp and all(S[g] == P[g] for g in pick)))
