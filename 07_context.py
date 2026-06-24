#!/usr/bin/env python3
"""07: herkomst-bepaling via flank-classificatie (VetCapB+kraken2).
Generiek: CONTEXT_INPUT (amr_reads.csv of vf_reads.csv) + CONTEXT_OUTDIR.
KRAKEN_MMAP=0 => DB in RAM (sneller voor grote sets); =1 => --memory-mapping.
Paden/parameters uit de omgeving (config.sh + per-tak overrides via submit.sh).
"""
import os, re, sys, subprocess
import pandas as pd

READS = os.environ["CLEANDIR"]
CNT   = os.environ["COUNTDIR"]
INPUT = os.environ.get("CONTEXT_INPUT", os.path.join(CNT, "amr_reads.csv"))
OUT   = os.environ.get("CONTEXT_OUTDIR", os.environ["CTXDIR_AMR"])
os.makedirs(OUT, exist_ok=True)
KRAKEN2_DB = os.environ["KRAKEN_DB"]
THREADS    = os.environ.get("THREADS", "16")
CONF       = os.environ.get("KRAKEN_CONF", "0.1")
MIN_QLEN   = int(os.environ.get("CTX_MIN_QLEN", "1000"))
MIN_FLANK  = int(os.environ.get("CTX_MIN_FLANK", "300"))

reads = pd.read_csv(INPUT)
sel = reads[(reads.qlen >= MIN_QLEN) & (reads.flank_len >= MIN_FLANK)].copy()
print(f"{len(sel)} reads voor context (uit {os.path.basename(INPUT)})")
if sel.empty: sys.exit("geen context-reads")

flanks = os.path.join(OUT, "flanks.fasta")
if os.path.exists(flanks) and os.path.getsize(flanks) > 0:
    print(f"flanks.fasta bestaat al ({os.path.getsize(flanks)} bytes) -> hergebruik, skip extractie")
else:
    with open(flanks, "w") as fo:
        for (s, bc), grp in sel.groupby(["sample", "barcode"]):
            coords = {r.read_id: (int(r.qstart), int(r.qend)) for r in grp.itertuples()}
            fq = os.path.join(READS, f"{s}.{bc}.chopper.fastq.gz")
            if not os.path.isfile(fq): continue
            idf  = os.path.join(OUT, f".ids_{s}.{bc}.txt")
            cand = os.path.join(OUT, f".cand_{s}.{bc}.fastq")
            open(idf, "w").write("\n".join(coords) + "\n")
            subprocess.run(["seqkit", "grep", "-f", idf, fq, "-o", cand], check=True)
            with open(cand) as fh:
                while True:
                    h = fh.readline()
                    if not h: break
                    seq = fh.readline().rstrip("\n"); fh.readline(); fh.readline()
                    rid = h[1:].split()[0]
                    if rid not in coords: continue
                    qs, qe = coords[rid]
                    flank = seq[:qs] + seq[qe:]
                    if len(flank) >= MIN_FLANK:
                        fo.write(f">{s}::{rid}\n{flank}\n")
            os.remove(idf); os.remove(cand)

kout = os.path.join(OUT, "kraken.out"); krep = os.path.join(OUT, "kraken.report")
kr_cmd = ["kraken2", "--db", KRAKEN2_DB, "--threads", THREADS, "--use-names",
          "--confidence", CONF, "--output", kout, "--report", krep, flanks]
if os.environ.get("KRAKEN_MMAP", "1") == "1":
    kr_cmd.insert(1, "--memory-mapping")
subprocess.run(kr_cmd, check=True)

namere = re.compile(r"^(.*) \(taxid (\d+)\)$")
rows = []
with open(kout) as fh:
    for ln in fh:
        f = ln.rstrip("\n").split("\t")
        if len(f) < 3: continue
        status, fid, name = f[0], f[1], f[2]
        s, rid = fid.split("::", 1)
        if status == "C":
            m = namere.match(name); taxon, taxid = (m.group(1), m.group(2)) if m else (name, "")
        else:
            taxon, taxid = "unclassified", "0"
        rows.append((s, rid, taxon, taxid))
kr = pd.DataFrame(rows, columns=["sample", "read_id", "taxon", "taxid"])

ctx = sel[["sample","read_id","gene","qlen","flank_len","mapq"]].merge(kr, on=["sample","read_id"], how="left")
ctx.to_csv(os.path.join(OUT, "context_reads.csv"), index=False)
summ = (ctx.groupby(["sample","gene","taxon"]).size().reset_index(name="reads")
          .sort_values(["sample","gene","reads"], ascending=[True,True,False]))
summ.to_csv(os.path.join(OUT, "context_summary.csv"), index=False)
clf = (ctx.taxon != "unclassified").mean() * 100
print(f"context: {len(ctx)} reads, {clf:.0f}% geclassificeerd -> {OUT}/context_summary.csv")
