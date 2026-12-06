# The source files were already normalized and analysed. So only the raw counts are kept,
# coordinates and 10x cell metrics, so every sample can be QC'd and normalized from
# scratch with the same rules.

from pathlib import Path
import anndata as ad

keep_obs = ["cell_id", "transcript_counts", "control_probe_counts",
            "control_codeword_counts", "unassigned_codeword_counts",
            "cell_area", "nucleus_area"]

for label in ["healthy", "gbm", "alz"]:
    src = Path(f"data/{label}.h5ad")
    if not src.exists():
        continue

    old = ad.read_h5ad(src)
    cols = [c for c in keep_obs if c in old.obs.columns]

    new = ad.AnnData(
        X=old.layers["counts"].copy(),
        obs=old.obs[cols].copy(),
        var=old.var[[]].copy(),
        obsm={"spatial": old.obsm["spatial"].copy()},
    )

    new.write_h5ad(f"data/{label}_raw.h5ad")
    print(label, new)