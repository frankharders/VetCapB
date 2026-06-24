#!/usr/bin/env python3
"""09: rang-resolutie + host/fungi-split + VFDB-kruischeck op 07-context.
CONTEXT_DIR = volledige pad (07_context AMR of 07_context_vf).
nodes.dmp/names.dmp uit de Kraken2-DB (KRAKEN_DB). VFDB_TSV uit config.
"""
import os
import pandas as pd

CDIR = os.environ.get("CONTEXT_DIR", os.environ["CTXDIR_AMR"])
VFDB = os.environ["VFDB_TSV"]
KDB  = os.environ["KRAKEN_DB"]

# --- taxonomie laden ----------------------------------------------------
parent, rank, name = {}, {}, {}
with open(os.path.join(KDB, "nodes.dmp")) as fh:
    for ln in fh:
        f = [x.strip() for x in ln.split("|")]
        t = int(f[0]); parent[t] = int(f[1]); rank[t] = f[2]
with open(os.path.join(KDB, "names.dmp")) as fh:
    for ln in fh:
        f = [x.strip() for x in ln.split("|")]
        if len(f) > 3 and f[3] == "scientific name":
            name[int(f[0])] = f[1]

GENUS_OK = {"species","subspecies","strain","serotype","serogroup","species group","species subgroup","genus"}
def lineage(t):
    seen = set()
    while t and t not in seen and t != 1:
        seen.add(t); yield t; t = parent.get(t, 0)

def categorize(taxid):
    if taxid == 0: return "unclassified"
    lin = set(lineage(taxid))
    if 33208 in lin: return "host"          # Metazoa
    if 4751 in lin:  return "fungi"
    if 10239 in lin: return "virus"
    if 2 in lin or 2157 in lin:
        return "bacterial_resolved" if rank.get(taxid,"") in GENUS_OK else "bacterial_unresolved"
    if 2759 in lin: return "other_euk"
    return "other"

def genus_of(taxid):
    for t in lineage(taxid):
        if rank.get(t) == "genus": return name.get(t, str(t))
    return name.get(taxid, str(taxid))

# --- context inlezen + resolven -----------------------------------------
ctx = pd.read_csv(os.path.join(CDIR, "context_reads.csv"))
ctx["taxid"] = pd.to_numeric(ctx["taxid"], errors="coerce").fillna(0).astype(int)
uniq = ctx["taxid"].unique()
catmap = {t: categorize(t) for t in uniq}
genmap = {t: genus_of(t) for t in uniq}
ctx["category"] = ctx["taxid"].map(catmap)
ctx["genus"]    = ctx["taxid"].map(genmap)
ctx.to_csv(os.path.join(CDIR, "context_reads_resolved.csv"), index=False)

# --- per (sample, gen): kaf-van-koren -----------------------------------
def summ(g):
    n = len(g); res = g[g.category == "bacterial_resolved"]
    dom = res.genus.value_counts()
    return pd.Series({
        "n_reads": n,
        "frac_resolved": round(len(res)/n, 2),
        "frac_host": round((g.category == "host").mean(), 2),
        "frac_unresolved": round((g.category == "bacterial_unresolved").mean(), 2),
        "dominant_genus": dom.index[0] if len(dom) else None,
        "dom_genus_reads": int(dom.iloc[0]) if len(dom) else 0})
by = ctx.groupby(["sample","gene"]).apply(summ, include_groups=False).reset_index()

# --- VFDB-kruischeck (gene = VFG id) ------------------------------------
vf = pd.read_csv(VFDB, sep="\t", dtype=str)
vkey = "gene" if "gene" in vf.columns else vf.columns[0]
if "Bacteria" in vf.columns:
    vmap = vf.rename(columns={vkey:"gene"})[["gene","Bacteria"]].drop_duplicates("gene")
    by = by.merge(vmap, on="gene", how="left").rename(columns={"Bacteria":"vfdb_expected"})
    def m(r):
        g, e = r.dominant_genus, r.vfdb_expected
        if not isinstance(g, str) or not isinstance(e, str): return ""
        return "ja" if g.split()[0].lower() in e.lower() else "nee"
    by["flank_vs_vfdb"] = by.apply(m, axis=1)

by = by.sort_values(["sample","n_reads"], ascending=[True,False])
by.to_csv(os.path.join(CDIR, "context_resolved_by_sample.csv"), index=False)

tot = ctx.category.value_counts(normalize=True).round(3) * 100
print("verdeling categorieen (%):"); print(tot.to_string())
print(f"-> {CDIR}/context_resolved_by_sample.csv")
