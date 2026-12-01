"""
luktils (Python) - Python/scanpy port of selected functions from luktils (R/Seurat).

Original: https://github.com/FlukeBones/luktils
MIT License, Copyright (c) 2026 Luke Joseph Jones.
Ported to Python for AnnData/scanpy. Not included: synPanel (synovial markers),
FindNeighbours (spelling alias) and LotPlot (scanpy's sc.pl.dotplot already
groups genes when you pass a dict).
"""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc

VERSION = "boxes-2"


# ---------------------------------------------------------------- colours

_PANELS = {
    "0": ["#76EEC6", "#8B3A62", "#FFC1C1", "#EE7AE9", "#912CEE", "#FF8C00",
          "#5CACEE", "#FF6A6A", "#D15FEE", "#8B5A2B", "#BDB76B", "#6B8E23"],
    "1": ["#FF8C00", "#FF83FA", "#FF3E96", "#FF6A6A", "#EEC900", "#8B1A1A", "#8B7500"],
    "2": ["#5C2175", "#D123CE", "#9447D3", "#6E9CBB", "#1874CD", "#7D26CD", "#008B8B"],
}


def protan_cols(panel=None):
    """Colourblind-friendly (protanomaly) palettes. panel: None/"default"/"0", "1" or "2"."""
    key = "0" if panel in (None, "default", "0", 0) else str(panel)
    if key not in _PANELS:
        raise ValueError('No such panel. Choose None / "default" / "0", "1" or "2".')
    return list(_PANELS[key])


def _get_cols(adata, key, cols):
    """Colours for each category of adata.obs[key]: given, scanpy's stored ones, or a default."""
    cats = list(adata.obs[key].astype("category").cat.categories)
    if cols is None:
        stored = adata.uns.get(f"{key}_colors")
        cols = list(stored) if stored is not None and len(stored) >= len(cats) else \
            sns.color_palette("husl", len(cats)).as_hex()
    elif len(cols) < len(cats):
        print("Fewer colours than categories, adding extra colours.")
        cols = list(cols) + sns.color_palette("husl", len(cats) - len(cols)).as_hex()
    return dict(zip(cats, cols))


# ---------------------------------------------------------------- markers

def top_x(adata, n_genes=5, pct_cut=0.1, p_cut=0.05, neg=False, key="rank_genes_groups"):
    """Top n marker genes per group from sc.tl.rank_genes_groups.

    Filters on adjusted p-value and, if available, the fraction of cells in the group
    expressing the gene (run rank_genes_groups with pts=True to get that column).
    neg=True returns the most negative (down-regulated) genes instead.
    """
    df = sc.get.rank_genes_groups_df(adata, group=None, key=key)
    if "group" not in df.columns:  # only one group was tested
        df["group"] = adata.uns[key]["names"].dtype.names[0]
    df = df[df["pvals_adj"] < p_cut]
    if "pct_nz_group" in df.columns:
        df = df[df["pct_nz_group"] >= pct_cut]
    else:
        print("No pct column found; run rank_genes_groups with pts=True to filter on it.")
    sort_col = -df["logfoldchanges"] if neg else df["logfoldchanges"]
    df = df.assign(_sort=sort_col)
    return (df.sort_values("_sort", ascending=False)
              .groupby("group", observed=True).head(n_genes)
              .drop(columns="_sort")
              .sort_values(["group", "logfoldchanges"], ascending=[True, neg])
              .reset_index(drop=True))


# ---------------------------------------------------------------- composition

def freq_charts(adata, meta1, meta2, cols=None):
    """Compare two obs columns: proportions (side by side), frequency (stacked) and counts (stacked).

    meta1 goes on the x-axis (e.g. "sample"), meta2 is what gets coloured (e.g. "cell_type").
    Returns the figure and the table of counts and frequencies.
    """
    for m in (meta1, meta2):
        if m not in adata.obs.columns:
            raise KeyError(f"Column {m} not found in adata.obs")

    counts = pd.crosstab(adata.obs[meta1], adata.obs[meta2])
    freq = counts.div(counts.sum(axis=1), axis=0)
    colours = _get_cols(adata, meta2, cols)
    colour_list = [colours[c] for c in counts.columns]

    fig = plt.figure(figsize=(13, 10))
    ax1 = fig.add_subplot(2, 1, 1)
    ax2 = fig.add_subplot(2, 2, 3)
    ax3 = fig.add_subplot(2, 2, 4)

    freq.plot.bar(ax=ax1, color=colour_list, edgecolor="black", linewidth=0.5,
                  width=0.85, legend=False)
    ax1.set_ylabel("Proportion", fontsize=12)

    freq.plot.bar(ax=ax2, stacked=True, color=colour_list, edgecolor="black",
                  linewidth=0.5, width=0.75, legend=False)
    ax2.set_ylabel("Frequency", fontsize=12)

    counts.plot.bar(ax=ax3, stacked=True, color=colour_list, edgecolor="black",
                    linewidth=0.5, width=0.75, legend=False)
    ax3.set_ylabel("Count", fontsize=12)

    for ax in (ax1, ax2, ax3):
        ax.set_xlabel("")
        ax.grid(False)
        for side in ax.spines.values():  # full black box around every chart
            side.set_visible(True)
            side.set_color("black")
            side.set_linewidth(1.0)
        ax.tick_params(axis="x", labelsize=11)
        ax.tick_params(axis="y", labelsize=10)
        if max(len(str(c)) for c in counts.index) > 8:
            plt.setp(ax.get_xticklabels(), rotation=45, ha="right", rotation_mode="anchor")
        else:
            plt.setp(ax.get_xticklabels(), rotation=0)

    ax1.legend(title=meta2, loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=11,
               title_fontsize=12, frameon=False)
    fig.tight_layout()

    table = counts.add_suffix("_n").join(freq.add_suffix("_freq"))
    return fig, table


# ---------------------------------------------------------------- heatmap

def avg_heatmap(adata, features, groupby, layer=None, cols=None):
    """Heatmap of mean expression per group, scaled per gene (z-score across groups).

    Uses adata.X (normalized) unless layer is given. Genes not in the data are skipped.
    Note: the R version sums counts per group (Seurat AggregateExpression); this uses the mean,
    so groups of different size are compared fairly.
    """
    missing = [g for g in features if g not in adata.var_names]
    if missing:
        print("Not in data, skipped:", ", ".join(missing))
    features = [g for g in features if g in adata.var_names]

    data = adata[:, features]
    X = data.layers[layer] if layer else data.X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    expr = pd.DataFrame(X, columns=features, index=adata.obs_names)
    avg = expr.groupby(adata.obs[groupby], observed=True).mean().T  # genes x groups

    scaled = avg.sub(avg.mean(axis=1), axis=0).div(avg.std(axis=1).replace(0, 1), axis=0)

    colours = _get_cols(adata, groupby, cols)
    col_colors = pd.Series([colours[c] for c in avg.columns], index=avg.columns, name=groupby)
    cmap = sns.blend_palette(["#FE11FF", "#0B0801", "#FFF957"], n_colors=8, as_cmap=True)

    g = sns.clustermap(scaled, row_cluster=False, col_cluster=False, cmap=cmap,
                       col_colors=col_colors, linewidths=0,
                       figsize=(0.6 * len(avg.columns) + 3, 0.5 * len(features) + 3),
                       dendrogram_ratio=(0.02, 0.05), colors_ratio=0.04,
                       cbar_pos=(1.02, 0.4, 0.03, 0.3),
                       cbar_kws={"label": "scaled mean"})
    g.ax_heatmap.set_xlabel("")
    g.ax_heatmap.set_ylabel("")
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=45, ha="right")
    return g


# ---------------------------------------------------------------- UMAPs

def _embedding_df(adata, color, basis):
    key = basis if basis in adata.obsm else f"X_{basis}"
    xy = adata.obsm[key][:, :2]
    df = pd.DataFrame(xy, columns=["x", "y"], index=adata.obs_names)
    df["group"] = adata.obs[color].astype("category").values
    return df


def l_umap(adata, color, cols=None, basis="umap", size=10, ax=None):
    """UMAP with black-outlined points and a large legend (looks better for few cells)."""
    df = _embedding_df(adata, color, basis)
    colours = _get_cols(adata, color, cols)
    if ax is None:
        _, ax = plt.subplots(figsize=(7, 6))
    for cat in df["group"].cat.categories:
        sub = df[df["group"] == cat]
        ax.scatter(sub["x"], sub["y"], s=size, c=colours[cat], edgecolors="black",
                   linewidths=0.2, label=cat)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel(f"{basis.upper()}1"); ax.set_ylabel(f"{basis.upper()}2")
    handles, labels = ax.get_legend_handles_labels()
    ax.legend(handles[::-1], labels[::-1], markerscale=4, fontsize=14, frameon=False,
              loc="center left", bbox_to_anchor=(1, 0.5))
    return ax


def a_map(adata, color, basis="umap", cols=None, label_size=12, line_width=1,
          centre=None, default_ext=2, per_exts=None, text_offset=0.5,
          per_text_offsets=None, size=2, ax=None):
    """Annotated UMAP: labels sit outside the clusters, connected by lines to each cluster's centre.

    Lines point away from the centre of the whole plot. per_exts / per_text_offsets are dicts
    {group name: value} to adjust line length / text distance for single groups.
    """
    df = _embedding_df(adata, color, basis)
    colours = _get_cols(adata, color, cols)
    per_exts = per_exts or {}
    per_text_offsets = per_text_offsets or {}

    if ax is None:
        _, ax = plt.subplots(figsize=(8, 7))
    ax.scatter(df["x"], df["y"], s=size, c=df["group"].map(colours).tolist(), linewidths=0)

    centroids = df.groupby("group", observed=True)[["x", "y"]].median()
    if centre is None:
        centre = df[["x", "y"]].mean().values
        print(f"centre not specified, using calculated centre at {centre[0]:.2f}, {centre[1]:.2f}")
    centre = np.asarray(centre, dtype=float)

    texts = []
    for name, (cx, cy) in centroids.iterrows():
        d = np.array([cx, cy]) - centre
        length = np.hypot(*d)
        d = np.array([1.0, 0.0]) if length == 0 else d / length
        ext = per_exts.get(name, default_ext)
        off = per_text_offsets.get(name, text_offset)
        lx, ly = np.array([cx, cy]) + d * ext
        tx, ty = np.array([lx, ly]) + d * off
        ax.plot([cx, lx], [cy, ly], color="black", linewidth=line_width)
        ax.text(tx, ty, name, fontsize=label_size, ha="center", va="center")
        texts.append((tx, ty))

    allx = np.concatenate([df["x"].values, [t[0] for t in texts]])
    ally = np.concatenate([df["y"].values, [t[1] for t in texts]])
    ax.set_xlim(allx.min() - 1, allx.max() + 1)
    ax.set_ylim(ally.min() - 1, ally.max() + 1)
    ax.set_xticks([]); ax.set_yticks([])
    for side in ax.spines.values():
        side.set_linewidth(1)
    return ax


def lim_plot(adata, color, basis="umap", **kwargs):
    """Embedding plot with group labels on the clusters and no legend."""
    return sc.pl.embedding(adata, basis=basis, color=color, legend_loc="on data",
                           legend_fontoutline=2, frameon=True, **kwargs)


# ---------------------------------------------------------------- labels

def sub_to_main(sub, main, key_sub, key_main):
    """Copy labels from a subclustered AnnData back into the full object, matching cell names.

    Cells in `sub` get their sub-label in main.obs[key_main]; all other cells keep theirs.
    """
    common = main.obs_names.intersection(sub.obs_names)
    labels = main.obs[key_main].astype(str)
    labels.loc[common] = sub.obs.loc[common, key_sub].astype(str)
    main.obs[key_main] = pd.Categorical(labels)
    return main