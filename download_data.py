from pathlib import Path
from huggingface_hub import hf_hub_download

samples = {
    "healthy": "Xenium_V1_FFPE_Human_Brain_Healthy_With_Addon",
    "gbm": "Xenium_V1_FFPE_Human_Brain_Glioblastoma_With_Addon",
    "alz": "Xenium_V1_FFPE_Human_Brain_Alzheimers_With_Addon",
}

out = Path("data")
out.mkdir(exist_ok=True)

for label, name in samples.items():
    path = hf_hub_download(
        repo_id="MICS-Lab/novae",
        repo_type="dataset",
        filename=f"human/brain/{name}_outs.h5ad",
        local_dir=out / "cache",
    )
    Path(path).rename(out / f"{label}.h5ad")
    print("done:", label)