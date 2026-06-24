#!/usr/bin/env python3
"""05: PAF -> read-niveau tabellen + counts/profiel (VetCapB env).
- counts_long.csv : profiel (spoor 1) incl. mapq-confidence per gen
- amr_reads.csv   : read-niveau AMR (spoor 2 / context)
- vf_reads.csv    : read-niveau VF  (incrementeel; groot, vandaar per-sample append)
Alles uit dezelfde PAF-parse; per-sample verwerkt om geheugen te sparen.
Paden/parameters uit de omgeving (config.sh).
"""
import os, re, glob, subprocess
import pandas as pd

ALN         = os.environ["ALNDIR"]
READS       = os.environ["CLEANDIR"]
OUT         = os.environ["COUNTDIR"]; os.makedirs(OUT, exist_ok=True)
RESFINDER_FA = os.environ["RESFINDER_FA"]
CUSTOM_FA    = os.environ["CUSTOM_FA"]
MIN_ID      = float(os.environ.get("MIN_ID", "0.90"))
MIN_ALNLEN  = int(os.environ.get("MIN_ALNLEN", "150"))

RL_COLS = ["read_id","sample","barcode","source","target","gene",
           "qstart","qend","qlen","aln_len","identity","flank_len","mapq"]
vf_csv = os.path.join(OUT, "vf_reads.csv")
if os.path.exists(vf_csv): os.remove(vf_csv)

def header_ids(fa):
    ids = set()
    with open(fa) as fh:
        for ln in fh:
            if ln.startswith(">"): ids.add(ln[1:].split()[0])
    return ids

SRC = {"AMR": header_ids(RESFINDER_FA), "custom": header_ids(CUSTOM_FA)}

def source_of(t):
    if re.search(r"VFG\d+", t): return "VF"
    if t in SRC["AMR"]:         return "AMR"
    if t in SRC["custom"]:      return "custom"
    return "unknown"

collapse_amr = lambda n: re.split(r"_\d", str(n), maxsplit=1)[0]

def total_reads(s, bc):
    fq = os.path.join(READS, f"{s}.{bc}.chopper.fastq.gz")
    if not os.path.isfile(fq): return None
    r = subprocess.run(f"zcat {fq} | wc -l", shell=True, capture_output=True, text=True)
    return int(r.stdout.split()[0]) // 4

amr_frames, count_frames, tot = [], [], {}
for paf in sorted(glob.glob(os.path.join(ALN, "*.paf"))):
    stem = os.path.basename(paf)[:-4]
    s, bc = stem.rsplit(".", 1)
    best = {}
    with open(paf) as fh:
        for ln in fh:
            f = ln.rstrip("\n").split("\t")
            if len(f) < 12: continue
            q, qlen, qs, qe = f[0], int(f[1]), int(f[2]), int(f[3])
            t, m, bl, mq = f[5], int(f[9]), int(f[10]), int(f[11])
            if bl < MIN_ALNLEN or m / bl < MIN_ID: continue
            if q not in best or m > best[q][0]:
                best[q] = (m, t, qlen, qs, qe, bl, mq)
    if not best: continue
    df = pd.DataFrame([(q,) + v for q, v in best.items()],
                      columns=["read_id","matches","target","qlen","qstart","qend","aln_len","mapq"])
    df["source"]   = df["target"].map(source_of)
    df["gene"]     = [collapse_amr(t) if s_ == "AMR" else t
                      for t, s_ in zip(df["target"], df["source"])]
    df["identity"] = (df["matches"] / df["aln_len"]).round(3)
    df["flank_len"]= df["qstart"] + (df["qlen"] - df["qend"])
    df["sample"], df["barcode"] = s, bc

    # read-niveau AMR (klein -> in geheugen verzamelen)
    amr_frames.append(df[df.source == "AMR"][RL_COLS])
    # read-niveau VF (groot -> direct per sample wegschrijven)
    df[df.source == "VF"][RL_COLS].to_csv(
        vf_csv, mode="a", header=not os.path.exists(vf_csv), index=False)

    g = (df.groupby(["sample","barcode","source","gene"])
           .agg(reads=("read_id","size"),
                median_mapq=("mapq","median"),
                frac_mapq_ge20=("mapq", lambda x: round((x >= 20).mean(), 2)),
                median_identity=("identity","median"))
           .reset_index())
    count_frames.append(g)
    tot[(s, bc)] = total_reads(s, bc)
    del best, df

counts = pd.concat(count_frames, ignore_index=True)
counts["total_reads"] = counts.apply(lambda r: tot.get((r["sample"], r["barcode"])), axis=1)
counts["cpm"] = (counts["reads"] / counts["total_reads"] * 1e6).round(1)
counts.to_csv(os.path.join(OUT, "counts_long.csv"), index=False)

amr = pd.concat(amr_frames, ignore_index=True) if amr_frames else pd.DataFrame()
amr.to_csv(os.path.join(OUT, "amr_reads.csv"), index=False)

print(f"profiel: {counts['gene'].nunique()} genen / {counts['sample'].nunique()} samples")
print(f"AMR read-niveau: {len(amr)} reads, qlen>=1000: {(amr['qlen']>=1000).sum() if len(amr) else 0}")
print(f"VF read-niveau weggeschreven -> {vf_csv}")
