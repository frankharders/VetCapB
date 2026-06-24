# VetCap-B — ONT probe-enrichment: AMR & virulentie + herkomst

Config-gedreven bioinformatica-pipeline voor de detectie van **antimicrobiële
resistentiegenen (ResFinder)** en **virulentiegenen (VFDB)** uit Oxford Nanopore
probe-capture sequencing, met twee uitkomsten:

1. **Profiel** — welke AMR/VF-genen zitten in welk sample, en in welke abundantie.
2. **Herkomst** — van welk organisme een AMR/VF-dragende read afkomstig is, bepaald
   door de genomische **flank** van de read (het deel dat níet op het gen alignt)
   taxonomisch te classificeren.

De hele keten draait met één commando (`bash submit.sh`) als SLURM-dependency-chain;
per project pas je alleen `config.sh` aan.

Platform: PromethION 2i · basecalling Dorado SUP · referentieproject `NGS-26-DS-VetCap-B`.

---

## Inhoudsopgave

- [Pipeline-overzicht](#pipeline-overzicht)
- [Twee analysesporen](#twee-analysesporen)
- [Repository-inhoud](#repository-inhoud)
- [Vereisten](#vereisten)
- [Input](#input)
- [Snelstart](#snelstart)
- [Configuratie](#configuratie)
- [Stappen in detail](#stappen-in-detail)
- [Output-structuur](#output-structuur)
- [Hergebruik in andere projecten](#hergebruik-in-andere-projecten)
- [Ontwerpkeuzes](#ontwerpkeuzes)
- [Troubleshooting](#troubleshooting)
- [Beperkingen](#beperkingen)

---

## Pipeline-overzicht

```mermaid
flowchart TD
  D["02_demux<br/>(Dorado demux, genest)"] --> C["03 · chopper<br/>QC-filter"]
  C --> M["04 · minimap2<br/>→ PAF"]
  M --> P["05 · count<br/>profiel + read-tabellen"]
  P --> R["06 · report<br/>geannoteerd profiel"]
  P --> XA["07 · context AMR<br/>flank → Kraken2 (mmap)"]
  P --> XV["07 · context VF<br/>flank → Kraken2 (RAM)"]
  XA --> QA["08+09 · post AMR<br/>viz + rang-resolutie"]
  XV --> QV["08+09 · post VF<br/>viz + rang-resolutie + VFDB-check"]
```

`submit.sh` dient deze keten in met SLURM-dependencies; elke stap wacht
automatisch (`afterok`) op de vorige. De keten vertakt na `05` in drie takken:
profiel (`06`), AMR-herkomst (`07`/`08`/`09`) en VF-herkomst (`07`/`08`/`09`).

---

## Twee analysesporen

Beide sporen delen dezelfde alignment uit stap `04`:

- **Spoor 1 — profiel.** *Alle* reads, ook korte. Maximale sensitiviteit voor
  aanwezigheid en abundantie van AMR/VF-genen.
- **Spoor 2 — context.** Alleen reads met `qlen ≥ 1000` en voldoende flank
  (`≥ 300 bp`); daar is genoeg genomische context om de herkomst te bepalen.

De `read_id` koppelt beide sporen, dus elke profiel-hit is terug te voeren op de
read en — waar mogelijk — op het bron-organisme.

---

## Repository-inhoud

| Bestand | Type | Functie |
|---|---|---|
| `config.sh` | config | **Enige bestand dat je per project aanpast.** Alle paden/parameters. |
| `submit.sh` | launcher | Dient de volledige keten in met SLURM-dependencies. |
| `03_chopper.sh` | SLURM array | QC-/lengtefilter (chopper, geen crop); recursieve demux-discovery. |
| `04_minimap2.sh` | SLURM array | Mapping tegen combined DB → PAF. |
| `05_count.sh` + `05_count.py` | SLURM job | Counts/profiel + read-niveau AMR/VF-tabellen. |
| `06_report.sh` + `06_report.py` | SLURM job | Profiel annoteren + heatmaps + self-contained HTML. |
| `07_context.sh` + `07_context.py` | SLURM job | Flank-extractie + Kraken2 (generiek: AMR óf VF). |
| `08_09_post.sh` | SLURM job | Postprocess: draait `08_viz.py` + `09_resolve.py`. |
| `08_viz.py` | python | Visualisatie van de context (sample-resolved). |
| `09_resolve.py` | python | Rang-resolutie + host/fungi-split + VFDB-kruischeck. |

Upstream (aparte GPU-job, niet in deze repo): Dorado SUP basecalling +
demultiplexing → `02_demux/`.

**Werkverdeling .sh / .py:** de `.sh`-wrappers bevatten de SLURM-headers, sourcen
`config.sh` en activeren de conda-env; de `.py`-scripts bevatten de logica en lezen
al hun paden/parameters uit de omgeving (door `config.sh` geëxporteerd). Geen enkel
script bevat hardcoded paden.

---

## Vereisten

### Conda-omgeving

```bash
mamba create -y -n VetCapB -c conda-forge -c bioconda \
  python=3.12 pandas numpy matplotlib \
  minimap2=2.31 samtools=1.23 seqkit nanoq chopper kraken2
```

`submit.sh` doet vóór het indienen een **pre-flight**: het activeert de env en
controleert dat `chopper`, `minimap2`, `kraken2`, `seqkit`, `samtools` en `python`
aanwezig zijn. Ontbreekt er iets, dan stopt het met een nette melding (en het
`mamba create`-recept) voordat er ook maar één job de wachtrij in gaat.

### Databases

- **VetCap-B** (`use4analysis`): `resfinder*.fasta`, `VFDB.fasta`, `custom.fasta`
  en de gecombineerde, ontdubbelde `custom_vfdb-resfinder.clean.fasta`. Bouw
  eenmalig de minimap2-index:

  ```bash
  conda activate VetCapB
  DB=/lustre/shared/WBVR/DATABASES/VetCap-B/use4analysis
  minimap2 -x map-ont -d "$DB/custom_vfdb-resfinder.clean.mmi" \
                         "$DB/custom_vfdb-resfinder.clean.fasta"
  ```

  `04` checkt of de `.mmi` bestaat en stopt netjes met een hint als die mist.

- **Kraken2 nt** (`k2_nt_20250609` o.i.d.) — voor de flank-classificatie in `07`.
  De `nodes.dmp`/`names.dmp` uit deze DB worden in `09` gebruikt voor de
  rang-resolutie.

---

## Input

### `samples.txt`

CSV met één regel per sample, `sample,barcode`:

```
NGS-26-DS-001,barcode41
NGS-26-DS-P002-003-004,barcode42
...
```

De barcode is de sleutel waarmee `03` de fastq's terugvindt.

### `02_demux/`

De gedemultiplexte reads van Dorado/MinKNOW. **Je hoeft niets te verplaatsen of te
hernoemen.** `03` zoekt recursief onder `DEMUXDIR` naar de fastq's per barcode, op
willekeurige diepte (`fastq_pass/barcodeNN/…`, geneste run-mappen, enzovoort), en
verwerkt zowel `.fastq` als `.fastq.gz`. De barcode wordt geankerd tussen `/ _ .`
zodat `barcode41` niet per ongeluk `barcode411` meepakt; `_fail_`/`unclassified`
vallen standaard buiten de selectie (zie `DEMUX_READSTATE`).

---

## Snelstart

```bash
# 1. config.sh aanpassen (minimaal: WORKDIR) en samples.txt klaarzetten in WORKDIR
# 2. eenmalig de combined .mmi bouwen (zie Vereisten) als die nog niet bestaat
# 3. de hele keten indienen:
bash submit.sh

# monitoren:
squeue --me
```

Dat is alles. `submit.sh` print de toegekende job-ID's per stap en hun
afhankelijkheden, en schrijft alle logs naar `${WORKDIR}/logs/`.

---

## Configuratie

Alles staat in `config.sh`. De belangrijkste knoppen:

### Project
| Variabele | Betekenis |
|---|---|
| `PROJECT` | Projectnaam (alleen voor de banner/logs). |
| `WORKDIR` | Run-map; alle output komt hieronder. **Meestal het enige dat je aanpast.** |
| `SAMPLES_FILE` | Pad naar `samples.txt` (CSV `sample,barcode`). |

### Demux-input
| Variabele | Betekenis |
|---|---|
| `DEMUXDIR` | Map met de gedemultiplexte reads (default `${WORKDIR}/02_demux`). |
| `DEMUX_READSTATE` | `pass` (default), `fail` of `all` — welke reads uit de demux. |

### Databases
| Variabele | Betekenis |
|---|---|
| `COMBINED_MMI` | minimap2-index van de gecombineerde ResFinder+VFDB+custom DB. |
| `RESFINDER_FA` / `CUSTOM_FA` | Bron-fasta's voor de AMR/custom-bronbepaling in `05`. |
| `RESFINDER_TSV` / `VFDB_TSV` | Annotatietabellen (klasse/fenotype resp. VF-categorie/host). |
| `KRAKEN_DB` | Kraken2 nt-DB voor de flank-classificatie (incl. `nodes.dmp`/`names.dmp`). |

### Parameters
| Variabele | Default | Betekenis |
|---|---|---|
| `MINQ` / `MINLEN` | `10` / `100` | chopper kwaliteit/lengte-filter (geen crop). |
| `MIN_ID` / `MIN_ALNLEN` | `0.90` / `150` | min. identity en alignment-blocklengte in `05`. |
| `CTX_MIN_QLEN` / `CTX_MIN_FLANK` | `1000` / `300` | drempels voor spoor 2 (context). |
| `KRAKEN_CONF` | `0.1` | Kraken2 confidence. |

### Conda & resources
| Variabele | Betekenis |
|---|---|
| `CONDA_ENV` / `CONDA_SH` | Naam van de env en pad naar `conda.sh`. |
| `CTX_AMR_MEM` / `CTX_VF_MEM` | Geheugen voor de AMR- (`64G`, mmap) resp. VF-context (`600G`, DB in RAM). |
| `ARRAY_THROTTLE` | Max. gelijktijdige array-tasks (`%N` in de array-spec). |

De *afgeleide* mappen (`CLEANDIR`, `ALNDIR`, `COUNTDIR`, `REPORTDIR`, `CTXDIR_AMR`,
`CTXDIR_VF`, `LOGDIR`) en `N_SAMPLES` worden onderaan `config.sh` berekend en hoef
je niet aan te raken.

---

## Stappen in detail

**03 — chopper.** Geen adapter-crop: de reads zijn kort (~400 bp gemiddeld) en
minimap2 soft-clipt de P5/P7-/adapter-uiteindes vanzelf. Alleen kwaliteit (`-q`)
en minimumlengte (`-l`) om junk te verwijderen. Vindt de input recursief onder
`02_demux` (zie [Input](#input)) en schrijft `03_renamed/<S>.<BC>.chopper.fastq.gz`.

**04 — minimap2.** `-x map-ont --secondary=no` tegen de gecombineerde DB; PAF geeft
één regel per read (target, lengte, alignment-coördinaten, mapq).

**05 — count.** Beste hit per read (`identity ≥ MIN_ID`, `aln_len ≥ MIN_ALNLEN`),
bron bepaald via VFG-patroon (VF), ResFinder-header (AMR) of custom; ResFinder-
allelen worden naar genniveau gecollapst. Output: `counts_long.csv` (profiel, incl.
mapq-confidence en CPM) en de read-niveau tabellen `amr_reads.csv` / `vf_reads.csv`
(spoor 2).

**06 — report.** Join met ResFinder (`Class`/`Phenotype`) en VFDB
(`VF_Name`/`VFcategory`/`Bacteria`); heatmaps + één self-contained `report.html`
(figuren base64-embedded).

**07 — context.** Voor de lange reads wordt het gen-deel uit de read geknipt
(PAF-coördinaten) en de overgebleven flank met Kraken2 geclassificeerd → herkomst
per read. Generiek script: AMR en VF draaien hetzelfde `07_context.py`, met andere
input/outdir. Een skip-guard hergebruikt een al-geëxtraheerde `flanks.fasta`.

**08 — viz.** Herkomst-compositie per gen, sample×gen heatmap en een per-sample
dominant-organisme-tabel (`context_by_sample.csv`), self-contained HTML.

**09 — resolve.** Taxonomische rang per read via `nodes.dmp`/`names.dmp`
(genus/species = *opgelost*; family en hoger = *onopgelost*), host (Metazoa) en
schimmel apart, en een kruischeck van de opgeloste herkomst tegen VFDB's verwachte
`Bacteria`-kolom. Resultaat: `context_resolved_by_sample.csv` — de "kaf-van-koren"-
tabel met per sample+gen het % opgelost, het dominante genus en of dat klopt met de
VFDB-verwachting.

---

## Output-structuur

Alles onder `WORKDIR`:

```
<WORKDIR>/
├── 02_demux/                         # input (Dorado demux, genest — niet aangeraakt)
│
├── 03_renamed/                       # 03 · gefilterde reads
│   └── <sample>.<barcode>.chopper.fastq.gz
│
├── 04_align/                         # 04 · per-read alignment
│   └── <sample>.<barcode>.paf
│
├── 06_counts/                        # 05 · counts + read-niveau
│   ├── counts_long.csv               #   profiel: sample/source/gene, reads, cpm, mapq
│   ├── amr_reads.csv                 #   read-niveau AMR (spoor 2)
│   └── vf_reads.csv                  #   read-niveau VF  (spoor 2)
│
├── 06_report/                        # 06 · geannoteerd profiel
│   ├── amr_annotated.csv             #   AMR + antibioticaklasse/fenotype
│   ├── vf_annotated.csv              #   VF + categorie/organisme
│   ├── headline_per_sample.csv
│   ├── amr_class_matrix.csv
│   ├── vf_category_matrix.csv
│   ├── heatmap_amr_class.png
│   ├── heatmap_vf_category.png
│   └── report.html                   #   self-contained
│
├── 07_context/                       # 07 · AMR-herkomst
│   ├── flanks.fasta                  #   geëxtraheerde flanken
│   ├── kraken.out / kraken.report
│   ├── context_reads.csv             #   read → taxon
│   ├── context_summary.csv           #   sample × gene × taxon → reads
│   ├── context_reads_resolved.csv    # 09 · + rang/categorie/genus
│   ├── context_resolved_by_sample.csv# 09 · kaf-van-koren-tabel
│   ├── context_by_sample.csv         # 08 · dominant organisme per sample+gen
│   ├── context_sample_heatmap.png    # 08
│   ├── context_composition.png       # 08
│   └── context_report.html           # 08 · self-contained
│
├── 07_context_vf/                    # 07 · VF-herkomst (zelfde structuur)
│   └── ...
│
└── logs/                             # SLURM- en per-sample logs
```

---

## Hergebruik in andere projecten

Het skelet (`config.sh` + `submit.sh` + de genummerde stap-scripts) is
project-onafhankelijk. Voor een nieuwe ONT-VetCap-B-run:

1. Maak een nieuwe `WORKDIR` met daarin `samples.txt` en de `02_demux/`-output.
2. Kopieer de scripts erheen (of houd ze centraal en draai `submit.sh` ervandaan).
3. Pas in `config.sh` minimaal `WORKDIR` aan. Databases en parameters blijven
   meestal gelijk.
4. `bash submit.sh`.

Voor een ander type pipeline kun je hetzelfde `config.sh`/`submit.sh`-patroon
hergebruiken en de stap-scripts vervangen — de launcher-logica (pre-flight,
`PIPELINE_DIR`, dependency-chain) blijft identiek.

---

## Ontwerpkeuzes

- **Geen crop, wel soft-clip** — past bij korte capture-reads zonder echte
  insert-basen te verliezen.
- **Twee sporen** — profiel op álle reads (sensitiviteit), context op de lange
  subset (genoeg flank voor herkomst); gekoppeld via `read_id`.
- **Kraken2 in RAM bij grote sets** — voor de ~kwart miljoen VF-flanken is
  `--memory-mapping` over Lustre te traag (de classificatie kruipt); de DB in RAM
  (`KRAKEN_MMAP=0`, `--mem=600G`) classificeert daarna in seconden. De kleine
  AMR-set houdt `--memory-mapping` op 64G.
- **Confidence i.p.v. ja/nee** — mapq markeert ambigu mappende reads (relevant bij
  bv. β-lactamases met geconserveerde 5′-uiteinden); `09` scheidt op taxonomische
  *rang* i.p.v. op "wel/niet geclassificeerd", zodat LCA-hits op domeinniveau
  (`Bacteria`, `cellular organisms`) als onbruikbaar uit de bruikbare genus/species-
  hits worden gefilterd.
- **Config-gedreven & geen hardcoded paden** — herhaalbaar over runs en projecten;
  per run alleen `config.sh`.

---

## Troubleshooting

**`DependencyNeverSatisfied` op stap 04 (en alles erna blijft `PD`).**
Stap 03 is gefaald; omdat 04 met `afterok:03` wacht, kan de rest nooit starten.
Kijk in `logs/slurm_03chopper_*.err` en in de per-sample `logs/<S>.<BC>.chopper.log`
naar de oorzaak. `scancel -u <user>` om de hele (vastgelopen) keten op te ruimen,
fix, en opnieuw `bash submit.sh`.

**`config.sh: No such file or directory` in een array-job.**
`sbatch` kopieert het script naar een spool-map op de rekennode, dus een script kan
zijn eigen locatie niet via `BASH_SOURCE` terugvinden. Opgelost doordat `submit.sh`
de echte map als `PIPELINE_DIR` exporteert (reist mee via `--export=ALL`) en de
stap-scripts daaruit sourcen. Draai de keten altijd via `submit.sh`, niet de
losse `sbatch <stap>.sh` zonder `PIPELINE_DIR`.

**`scancel --name=...` werkt niet.**
`squeue` kapt de namen af (`VetB-080` = `VetB-0809post`), terwijl `--name` exacte
namen wil. Gebruik `scancel -u <user>` of cancel per jobid.

**Geen reads / chopper-output leeg.**
Meestal staan de fastq's in geneste submappen in `02_demux` en/of zijn ze plain
`.fastq` i.p.v. `.fastq.gz`. `03` zoekt nu recursief en leest met `zcat -f` beide
formaten — verplaatsen of uitpakken is niet meer nodig. Controleer anders of de
barcode in `samples.txt` exact overeenkomt met die in de bestandsnamen/paden.

**VF-context "99% geclassificeerd" maar onbruikbaar.**
Dat percentage telt domein-niveau LCA's (`Bacteria`, `cellular organisms`) mee.
`09` lost dit op door op rang te scheiden: kijk naar `frac_resolved` (genus/species)
in `context_resolved_by_sample.csv`, niet naar het ruwe classificatie-percentage.

---

## Beperkingen

- **AMR-attributie is indicatief.** Er zijn relatief weinig lange AMR-reads, dus de
  herkomst per AMR-gen berust op een kleine flank-set. VF is veel denser en daardoor
  robuuster.
- **Korte flanken zijn taxonomisch ambigu.** Een deel van de flanken landt
  onvermijdelijk op een hoge LCA; `09` maakt dat expliciet maar kan het niet wegnemen.
- **Host/bycatch.** Bij metagenomics uit (import)materiaal duiken gastheer-DNA
  (Metazoa) en schimmels op in de flank-classificatie; die worden apart gezet, niet
  als bron-organisme geteld.
