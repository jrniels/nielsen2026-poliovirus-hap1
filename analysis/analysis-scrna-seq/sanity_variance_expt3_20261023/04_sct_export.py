"""SCTransform comparison, step 1: raw UMI counts of the six samples (floor-500 cells, all 36,602 features incl. PV_genome, as Sanity saw
them) to Matrix Market for R. Output: sct/<sample>.mtx, sct/<sample>_genes.txt, sct/<sample>_cells.txt (deleted after 05 runs)."""
import anndata as ad, numpy as np, scipy.io, scipy.sparse as sp, os
MS = "./"
a = ad.read_h5ad(MS + "expt3.h5ad"); a = a[(a.obs.n_genes_by_counts >= 500).values]; assert a.n_obs == 17476
sid = a.obs.sample_id.astype(str).str.lower().values; os.makedirs("sct", exist_ok=True)
for s in ["mock_a", "mock_b", "60_0_a", "60_0_b", "60_60_medium_a", "60_60_medium_b"]:
    q = sid == s; X = sp.csc_matrix(a.layers["counts"][q].T).astype(np.int32)
    assert X.shape[1] == sum(1 for _ in open("sanity_out/%s/cellID.txt" % s))
    scipy.io.mmwrite("sct/%s.mtx" % s, X); open("sct/%s_genes.txt" % s, "w").write("\n".join(a.var_names) + "\n")
    open("sct/%s_cells.txt" % s, "w").write("\n".join(a.obs_names[q]) + "\n"); print(s, X.shape, X.nnz)
