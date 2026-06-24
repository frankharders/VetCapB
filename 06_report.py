#!/usr/bin/env python3
"""06: VetCap-B counts annoteren + presentatie-tabellen/figuren (VetCapB env).
Na 05. Leest counts_long.csv, schrijft naar REPORTDIR/.
report.html is self-contained (figuren base64-embedded).
Paden uit de omgeving (config.sh).
"""
import os, re, base64
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

CNT          = os.environ["COUNTDIR"]
OUT          = os.environ["REPORTDIR"]; os.makedirs(OUT, exist_ok=True)
RESFINDER_TSV = os.environ["RESFINDER_TSV"]
VFDB_TSV      = os.environ["VFDB_TSV"]

long = pd.read_csv(os.path.join(CNT, "counts_long.csv"))
norm = lambda df: df.rename(columns={c: c.strip() for c in df.columns})
collapse_amr = lambda n: re.split(r"_\d", str(n), maxsplit=1)[0]

# --- ResFinder: gene -> Class / Phenotype --------------------------------
res = norm(pd.read_csv(RESFINDER_TSV, sep="\t", dtype=str))
kcol = next(c for c in res.columns if "accession" in c.lower())
ccol = next(c for c in res.columns if c.lower() == "class")
pcol = next(c for c in res.columns if "phenotype" in c.lower())
res["gene"] = res[kcol].apply(collapse_amr)
amr_map = (res.groupby("gene")
              .agg(Class=(ccol, lambda x: (x.dropna().mode().iat[0] if x.dropna().size else "")),
                   Phenotype=(pcol, lambda x: "; ".join(sorted(set(x.dropna())))))
              .reset_index())

# --- VFDB: VFG -> VF_Name / VFcategory / Bacteria ------------------------
vf = norm(pd.read_csv(VFDB_TSV, sep="\t", dtype=str))
vkey = "gene" if "gene" in vf.columns else vf.columns[0]
keep = [c for c in ["VF_Name", "VFcategory", "Bacteria"] if c in vf.columns]
vf_map = vf.rename(columns={vkey: "VFG"})[["VFG"] + keep].drop_duplicates("VFG")
vfg_of = lambda g: (re.search(r"VFG\d+", str(g)).group(0)
                    if re.search(r"VFG\d+", str(g)) else None)

# --- join (mapq-confidence uit counts_long loopt automatisch mee) --------
amr = long[long.source == "AMR"].merge(amr_map, on="gene", how="left")
vfr = long[long.source == "VF"].copy()
vfr["VFG"] = vfr["gene"].apply(vfg_of)
vfr = vfr.merge(vf_map, on="VFG", how="left")
amr.to_csv(os.path.join(OUT, "amr_annotated.csv"), index=False)
vfr.to_csv(os.path.join(OUT, "vf_annotated.csv"), index=False)

print(f"AMR: {amr.gene.nunique()} genen, {amr['Class'].isna().mean()*100:.0f}% niet-geannoteerd")
print(f"VF : {vfr.VFG.nunique()} VFGs, "
      f"{(vfr[keep[0]].isna().mean()*100 if keep else 100):.0f}% niet-geannoteerd")

# --- headline per sample -------------------------------------------------
hd = (long.groupby(["sample", "source"]).gene.nunique()
          .unstack(fill_value=0).reset_index())
hd.to_csv(os.path.join(OUT, "headline_per_sample.csv"), index=False)

# --- matrices voor de slides --------------------------------------------
cls_mat = vfc_mat = None
if not amr.empty:
    cls_mat = (amr.dropna(subset=["Class"]).query("Class != ''")
                  .groupby(["sample", "Class"]).gene.nunique().unstack(fill_value=0))
    cls_mat.to_csv(os.path.join(OUT, "amr_class_matrix.csv"))
if not vfr.empty and "VFcategory" in vfr.columns:
    vfc_mat = (vfr.dropna(subset=["VFcategory"])
                  .groupby(["sample", "VFcategory"]).VFG.nunique().unstack(fill_value=0))
    vfc_mat.to_csv(os.path.join(OUT, "vf_category_matrix.csv"))

def heatmap(mat, title, fname, cbar):
    if mat is None or mat.empty: return
    fig, ax = plt.subplots(figsize=(max(7, mat.shape[1]*.5), max(4, mat.shape[0]*.35)))
    im = ax.imshow(mat.values, aspect="auto", cmap="viridis")
    ax.set_xticks(range(mat.shape[1])); ax.set_xticklabels(mat.columns, rotation=45, ha="right", fontsize=8)
    ax.set_yticks(range(mat.shape[0])); ax.set_yticklabels(mat.index, fontsize=8)
    ax.set_title(title); fig.colorbar(im, label=cbar)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, fname), dpi=140); plt.close(fig)

heatmap(cls_mat, "AMR-klassen per sample", "heatmap_amr_class.png", "# genen")
heatmap(vfc_mat, "Virulentie-categorieen per sample", "heatmap_vf_category.png", "# VFGs")

# --- self-contained HTML (figuren base64-embedded) -----------------------
tag = lambda p: f"<img src='data:image/png;base64,{base64.b64encode(open(p,'rb').read()).decode()}' style='max-width:100%'>"
html = ["<html><head><meta charset='utf-8'><style>body{font-family:sans-serif;margin:2em}"
        "td,th{border:1px solid #ccc;padding:3px 7px;font-size:12px}table{border-collapse:collapse}</style></head><body>",
        "<h1>VetCap-B &mdash; AMR + virulentie (MGX, ONT)</h1>",
        f"<p>{long['sample'].nunique()} samples &middot; {amr.gene.nunique()} AMR-genen &middot; "
        f"{vfr.VFG.nunique()} virulentiefactoren</p>",
        "<h2>Per sample</h2>", hd.to_html(index=False)]
for img, cap in [("heatmap_amr_class.png", "AMR-klassen per sample"),
                 ("heatmap_vf_category.png", "Virulentie-categorieen per sample")]:
    p = os.path.join(OUT, img)
    if os.path.isfile(p):
        html.append(f"<h2>{cap}</h2>" + tag(p))
html.append("</body></html>")
open(os.path.join(OUT, "report.html"), "w").write("\n".join(html))
print(f"output -> {OUT}/report.html (self-contained)")
