# Comparing healthy and glioblastoma brain tissue with Xenium spatial transcriptomics

## Overview
This project is an exploratory comparison of healthy and glioblastoma (GBM) brain tissue, using public Xenium spatial transcriptomics data. The cells were quality-controlled, clustered and annotated, and then grouped into niches defined by neighbouring cell types. This enabled matching tissue and gene expression to be compared between samples.

The primary finding was that microglia from the GBM sample appeared to express tumour microenvironment (TME) genes 2.5 to 6 times more than microglia from the healthy sample. This was seen outside the tumour region, and the TME genes are those annotated as such by 10x Genomics [1]. Another finding was that the GBM sample had a lower neuron share compared to the healthy sample. However, when comparing just the tissue niches found in both samples, there appeared to be about the same share of excitatory neurons.

Since each condition is represented by only a single sample, these findings are descriptive and would need more samples to confirm.

## Data
The source of the data is the 10x Genomics 
[Xenium Human Brain Preview Data](https://www.10xgenomics.com/datasets/xenium-human-brain-preview-data-1-standard) (CC BY 4.0), which includes a healthy cortical section and a glioblastoma section placed on the same slide. The files were downloaded from the Hugging Face mirror [MICS-Lab/novae](https://huggingface.co/datasets/MICS-Lab/novae). Since the files had already been processed, only the raw counts and cell coordinates were kept, and all processing was redone from scratch. Both samples were measured with the same 313-gene panel (the 10x Human Brain panel plus a 65-gene add-on), and 23,831 healthy and 39,690 GBM cells were left after quality control.

## Pipeline
| Step | File | What it does |
|---|---|---|
| Download | [download_data.py](download_data.py) | Downloads the healthy and GBM samples from the mirror|
| Prepare | [prepare_data.py](prepare_data.py) | Keeps only the raw counts, cell coordinates, and cell metrics, dropping the existing preprocessing|
| 01 | [01_load_qc.ipynb](notebooks/01_load_qc.ipynb) | Quality control: examines transcripts, genes and control probes per cell, and removes cells that have fewer than 25 detected genes|
| 02 | [02_healthy_annotation.ipynb](notebooks/02_healthy_annotation.ipynb) | Normalizes, clusters (using Leiden), and annotates the healthy sample using the 10x panel annotation, as well as a marker gene check|
| 03 | [03_gbm_annotation.ipynb](notebooks/03_gbm_annotation.ipynb) | Applies the same steps from 02 to the GBM sample, then maps a GBM cancer gene score to locate the tumour|
| 04 | [04_healthy_vs_gbm.ipynb](notebooks/04_healthy_vs_gbm.ipynb) | Compares the two samples: cell type composition, niches based on neighbouring cell types, and gene expression of microglia and OPCs in tissue found in both samples|

## Methods
| Step | Choice |
|---|---|
| Quality control| Cells that had fewer than 25 detected genes were removed|
| Normalization| Counts were scaled to 100 per cell, then log-transformed (log1p)|
| Clustering| PCA (20 components), neighbour graph (15 neighbours), Leiden clustering (resolution 0.6) |
| Annotation| Cells were checked and scored against every cell subtype in the 10x panel annotation [1]. Subtypes were grouped into broader classes following the Allen taxonomy [2]. Scores were averaged per cluster and each cluster was named after its highest scoring class.|
| Tumour location| Every cell was scored for the GBM cancer genes with the help of the 10x panel annotation, relative to a background of genes with similar expression [1]. The scores were then mapped onto the tissue to locate the tumour.|
| Niches| For each cell, the share of each cell type among its 20 nearest neighbours was calculated, then the cells were clustered by these shares with k-means (k = 6). k = 6 was chosen to give a small number of overarching tissue regions, and kept because the niches formed coherent regions with unique cell compositions.|
| Differential expression| OPCs and microglia were compared between the samples, since these cell types occurred roughly twice as frequently in the GBM sample, looking only within niches found in both samples. Genes were ranked with a Wilcoxon test, log2 fold change was reported, and p-values were ignored since they are unreliable with only one sample per condition.|

## Findings

### 1. The GBM sample had a lower share of neurons
Excitatory neurons accounted for around 29% of the healthy cells but only around 12% of the GBM cells, while inhibitory neurons made up 13% vs 4%.

<img src="figures/composition.png" width="450" alt="Cell type composition per sample">

*Figure 1: Share of each cell type in the healthy and GBM samples*

### 2. The lower neuron share mainly represents tumour-associated tissue

Cells were grouped into niches based on their neighbouring cell types. Around half (51%) of the GBM sample's cells were in two niches that were nearly missing in the healthy sample and matched with the tumour region from the GBM cancer gene score. Within the niches found in both samples, the share of excitatory neurons was about the same (e.g. 35% vs 33%), indicating that the lower share of neurons could mainly come from the tumour-associated tissue.

<img src="figures/niches_healthy.png" width="400" alt="Niche map, healthy"> <img src="figures/niches_gbm.png" width="400" alt="Niche map, GBM">

*Figure 2: Niche map of the healthy and GBM sections, colored by niche. Niches 1 and 5 are tumour-associated*

<img src="figures/gbm_cancer_score.png" width="450" alt="GBM cancer gene score">

*Figure 3: GBM cancer gene score on the GBM section*

### 3. Microglia and OPCs were about twice as common in shared tissue
Within the niches found in both samples, microglia and OPCs accounted for about twice the share of cells in GBM (e.g. microglia 5% vs 11%). The inhibitory neuron levels were slightly lower in GBM for every shared niche.

<img src="figures/composition_matched.png" width="450" alt="Cell type shares in shared niches">

*Figure 4: The share of each cell type within the niches found in both samples*
 
### 4. GBM microglia expressed more tumour microenvironment genes
Microglia from the niches found in both samples were compared between GBM and healthy. Among the top genes higher in GBM microglia, three genes (MS4A6A, FCGR3A and HLA-DMB) are annotated by 10x as glioblastoma microenvironment (TME) genes [1]. They were about 2.5-6 times higher in GBM microglia compared to healthy microglia (log2FC 1.4-2.7). The dotplot shows these genes are highest in GBM microenvironment cells followed by GBM microglia, and much lower in the healthy sample's microglia. This could suggest that microglia within the GBM sample have transitioned toward a TME-like state.

<img src="figures/dotplot_tme.png" width="450" alt="TME genes across cell types">

*Figure 5: Expression of the selected genes per cell type and sample, in niches found in both samples*

## Limitations
- Each condition only has one sample, so all results are descriptive and cannot be generalized without more samples.
- The two sections could come from different regions of the brain.
- Spillover from neighbouring cells can affect gene-level results.
- No cluster was labelled as cancer, so the tumour cells are likely included under other labels, probably under oligodendrocytes, which could explain their high share in the GBM sample.

## Potential next steps
- Explore why SERPINA3 and HS3ST2 were higher in almost every GBM cell type. Possible causes include spillover, differences between the samples, or biology.
- Repeat the comparison with more samples per condition.

## How to run
Requires [uv](https://docs.astral.sh/uv/).

1. Clone the repository and install the dependencies:
```bash
git clone https://github.com/leogren/xenium-healthy-vs-glioblastoma.git
cd xenium-healthy-vs-glioblastoma
uv sync
```

2. Download and prepare the data:
```bash
uv run python download_data.py
uv run python prepare_data.py
```

3. Open the notebooks, select the project's `.venv` as the kernel, and run them in order (01 - 04).

## References
[1] 10x Genomics. Xenium Human Brain Gene Expression Panel, panel metadata (cell type annotation), Xenium v1 pre-designed panels.
https://10xgen.com/v1-human-brain
(accessed 1 Dec 2026)

[2] Hodge, R. D., Bakken, T. E., Miller, J. A., et al. Conserved cell types with divergent features in human versus mouse cortex. Nature 573, 61–68 (2019).
https://doi.org/10.1038/s41586-019-1506-7
Free version: https://pmc.ncbi.nlm.nih.gov/articles/PMC6919571









