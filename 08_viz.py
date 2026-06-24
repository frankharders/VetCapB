#!/usr/bin/env python3
"""08: viz context-attributie, sample-resolved.
CONTEXT_DIR = volledige pad naar 07_context (AMR) of 07_context_vf (VF).
"""
import os, base64
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

CDIR = os.environ.get("CONTEXT_DIR", os.environ["CTXDIR_AMR"])
TOP_TAXA, MAX_ROWS, TOP_GENES = 10, 40, 25

summ = pd.read_csv(os.path.join(CDIR, "context_summary.csv"))   # sample, gene, taxon, reads

# --- per (sample, gen): dominant organisme  (herstelt de sample-link) ----
ss  = summ.sort_values(["sample","gene","reads"], ascending=[True,True,False])
dom = ss.groupby(["sample","gene"], as_index=False).first().rename(
        columns={"taxon":"dominant_taxon","reads":"dom_reads"})
tot = summ.groupby(["sample","gene"], as_index=False).reads.sum().rename(columns={"reads":"total_reads"})
ntx = summ.groupby(["sample","gene"], as_index=False).taxon.nunique().rename(columns={"taxon":"n_taxa"})
bysample = dom[["sample","gene","dominant_taxon","dom_reads"]].merge(tot, on=["sample","gene"]).merge(ntx, on=["sample","gene"])
bysample["dom_frac"] = (bysample.dom_reads / bysample.total_reads).round(2)
bysample = bysample.sort_values(["sample","total_reads"], ascending=[True,False])
bysample.to_csv(os.path.join(CDIR, "context_by_sample.csv"), index=False)

# --- sample-resolved heatmap: (sample | gen) x top-taxon -----------------
summ["row"] = summ["sample"] + " | " + summ["gene"].astype(str)
top_taxa = summ.groupby("taxon").reads.sum().sort_values(ascending=False).head(TOP_TAXA).index.tolist()
summ["taxon2"] = summ.taxon.where(summ.taxon.isin(top_taxa), "overig")
mat = summ.pivot_table(index="row", columns="taxon2", values="reads", aggfunc="sum", fill_value=0)
mat = mat.loc[mat.sum(axis=1).sort_values(ascending=False).head(MAX_ROWS).index]
mat.to_csv(os.path.join(CDIR, "context_sample_gene_taxon.csv"))

fig, ax = plt.subplots(figsize=(max(8, mat.shape[1]*0.9), max(4, len(mat)*0.3)))
im = ax.imshow(mat.values, aspect="auto", cmap="viridis")
ax.set_xticks(range(mat.shape[1])); ax.set_xticklabels(mat.columns, rotation=45, ha="right", fontsize=8)
ax.set_yticks(range(len(mat))); ax.set_yticklabels(mat.index, fontsize=7)
ax.set_title(f"Herkomst per sample + gen ({os.path.basename(CDIR)})")
fig.colorbar(im, label="reads")
hm = os.path.join(CDIR, "context_sample_heatmap.png")
fig.savefig(hm, dpi=140, bbox_inches="tight"); plt.close(fig)

# --- gepoold overzicht: herkomst-compositie per gen ----------------------
gt = summ.groupby(["gene","taxon2"]).reads.sum().reset_index()
gorder = gt.groupby("gene").reads.sum().sort_values(ascending=False).head(TOP_GENES).index.tolist()
pm = gt[gt.gene.isin(gorder)].pivot_table(index="gene", columns="taxon2", values="reads",
                                           aggfunc="sum", fill_value=0).reindex(gorder)
fr = pm.div(pm.sum(axis=1), axis=0)
fig, ax = plt.subplots(figsize=(11, max(4, len(pm)*0.4)))
left = pd.Series(0.0, index=pm.index); cmap = plt.get_cmap("tab20")
for i, c in enumerate(fr.columns):
    ax.barh(fr.index, fr[c], left=left, label=c, color=cmap(i % 20)); left += fr[c]
ax.invert_yaxis(); ax.set_xlabel("fractie reads")
ax.set_title(f"Herkomst per gen, gepoold ({os.path.basename(CDIR)})")
ax.legend(bbox_to_anchor=(1.01,1), loc="upper left", fontsize=8)
pooled = os.path.join(CDIR, "context_composition.png")
fig.savefig(pooled, dpi=140, bbox_inches="tight"); plt.close(fig)

# --- self-contained HTML -------------------------------------------------
tag = lambda p: f"<img src='data:image/png;base64,{base64.b64encode(open(p,'rb').read()).decode()}' style='max-width:100%'>"
html = ["<html><head><meta charset='utf-8'><style>body{font-family:sans-serif;margin:2em}"
        "td,th{border:1px solid #ccc;padding:3px 6px;font-size:12px}table{border-collapse:collapse}</style></head><body>",
        f"<h1>Context-attributie &mdash; {os.path.basename(CDIR)}</h1>",
        "<h2>Per sample + gen (heatmap)</h2>", tag(hm),
        "<h2>Per gen, gepoold</h2>", tag(pooled),
        "<h2>Dominant organisme per sample + gen</h2>", bysample.to_html(index=False),
        "</body></html>"]
open(os.path.join(CDIR, "context_report.html"), "w").write("\n".join(html))
print(f"viz -> {CDIR}/  (context_by_sample.csv, sample-heatmap, gepoold, report.html)")
