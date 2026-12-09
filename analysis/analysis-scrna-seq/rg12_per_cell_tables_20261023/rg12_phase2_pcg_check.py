"""Check on rg12_phase2_pcg.py: per file, rows (18,902 + PV_genome), cell columns as in the all-gene files, and the rows of IQGAP1,
PV_genome and 3 random genes identical to the all-gene files (seed 20261024). Output: rg12_phase2_pcg_check.out.txt."""
import gzip, numpy as np
rng = np.random.default_rng(20261024)
for tag in ["raw_counts", "normalized"]:
    for name in ["mock", "30min", "60min", "90min", "60+30min", "60+60min"]:
        P = {l.split(",", 1)[0]: l.rstrip("\n") for l in gzip.open(f"expt3_protein_coding_{tag}_{name}.csv.gz", "rt")}
        hdr = P.pop("gene"); pick = ["IQGAP1", "PV_genome"] + list(rng.choice([g for g in P if g not in ("IQGAP1", "PV_genome")], 3, replace=False))
        A = {}
        with gzip.open(f"expt3_all_genes_{tag}_{name}.csv.gz", "rt") as fh:
            ahdr = fh.readline().rstrip("\n")
            for l in fh:
                g = l.split(",", 1)[0]
                if g in pick: A[g] = l.rstrip("\n")
        ok = hdr == ahdr.replace("gene", "gene", 1) and all(P[g] == A[g] for g in pick)
        print("%-10s %-9s rows %d | cells %d | header and %d spot rows identical to all-gene file: %s" % (tag, name, len(P), hdr.count(","), len(pick), ok))
