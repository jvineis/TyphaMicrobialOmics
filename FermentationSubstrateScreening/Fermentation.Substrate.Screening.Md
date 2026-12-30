# Fermentation-substrate screening from CAZy, peptidase, KOfam and Pfam annotations

All 388 metagenome-assembled genomes (MAGs) from Typha marsh sediments with anvi'o redundancy below 12% were screened with `fermentation_substrate_screen_CAZy_MEROPS.py` for the capacity to break down and take up **plant-derived and microbe-derived polymers**: the substrates that feed fermenters such as vadinHA17. Carbohydrate-active enzyme (CAZy) families can be broad, and many glycoside hydrolases serve general cellular carbon processing (glycogen and trehalose turnover, cell-wall remodelling) rather than external polymer use. The screen therefore removes housekeeping enzymes by KO, and asks whether each remaining enzyme sits in a polysaccharide-utilization locus, carries a secretion tag or lies next to a transporter, and whether the MAG can take up and catabolise the released monomers.

**Files in this folder**

| File | Contents |
|---|---|
| [`fermentation_substrate_screen_CAZy_MEROPS.py`](fermentation_substrate_screen_CAZy_MEROPS.py) | the screening script (also reproduced below) |
| [`substrate_screen_calls_per_MAG.csv`](substrate_screen_calls_per_MAG.csv) | one row per MAG: taxonomy, guild, SusC/SusD loci, T9SS-tagged proteins, call and number of substrate-specific genes per substrate |
| [`substrate_screen_calls_long.csv`](substrate_screen_calls_long.csv) | one row per MAG and substrate, with every evidence count (substrate-specific genes, extracellular, near transporter, broad-specificity genes, catabolism, uptake) |
| [`substrate_screen_genes.csv`](substrate_screen_genes.csv) | every CAZyme and peptidase gene: families, KO, Pfam, role (substrate-specific / broad-specificity / housekeeping / unassigned, with reason), PUL, transporter and secretion context |
| [`substrate_screen_family_specificity_QC.csv`](substrate_screen_family_specificity_QC.csv) | per CAZy or peptidase family: role, number of genes and MAGs, % with a housekeeping KO, % in a PUL, % near a transporter, % T9SS-tagged |
| [`substrate_screen_mapping_QC.csv`](substrate_screen_mapping_QC.csv) | check of the METABOLIC → anvi'o gene mapping |
| [`substrate_screen_guild_summary.csv`](substrate_screen_guild_summary.csv) | % of MAGs with High or Medium (and High alone) per taxonomic guild and substrate |
| [`substrate_screen_vadinHA17_vs_fermenters.csv`](substrate_screen_vadinHA17_vs_fermenters.csv) | Fisher's exact tests, vadinHA17 vs all other fermenters |
| [`excluded_MAGs_redundancy_ge_12pct.csv`](excluded_MAGs_redundancy_ge_12pct.csv) | MAGs not screened because anvi'o redundancy is 12% or more |
| [`substrate_screen_vadinHA17_heatmap.png`](substrate_screen_vadinHA17_heatmap.png) / [`.svg`](substrate_screen_vadinHA17_heatmap.svg) | Figure 1 |
| [`substrate_screen_guild_heatmap.png`](substrate_screen_guild_heatmap.png) / [`.svg`](substrate_screen_guild_heatmap.svg) | Figure 2 |

## Input data

- **CAZymes:** METABOLIC (`METABOLIC_result.xlsx`, sheet `dbCAN2Hit`): dbCAN2 HMM hits to glycoside hydrolase (GH) and polysaccharide lyase (PL) families, with the gene IDs for each genome. METABOLIC reports no carbohydrate esterase (CE), auxiliary activity (AA) or carbohydrate-binding module (CBM) families.
- **Peptidases:** METABOLIC sheet `MEROPSHit` (MEROPS families), plus peptidase Pfam domains from anvi'o (see rule 2).
- **Gene annotations:** anvi'o per-MAG gene-call tables (`bin_by_bin/<MAG>/*-gene_calls.txt`) with KOfam and Pfam assignments, contig, start and stop for every gene.
- **MAG quality:** anvi'o completion and redundancy (`bins_summary.txt`). MAGs with redundancy of 12% or more are excluded (`MAX_REDUNDANCY` in the script): 14 of 402.
- **Taxonomy and guilds:** `GTDB_R226_novelty_and_taxonomic_guilds_per_MAG.csv` (GTDB-Tk R226 taxonomy and taxonomy-based guild).

## Screening rules

### 1. Mapping METABOLIC hits to anvi'o genes

METABOLIC gene IDs have the form `<contig>_<n>`, where *n* is the *n*-th Prodigal gene on that contig. It is matched to the *n*-th anvi'o gene on the same contig, ordered by start position.

| Database | Hits | Mapped | Mapped genes with an expected domain* |
|---|---|---|---|
| dbCAN2 | 12,590 | 12,583 (99.94%) | 83.6% |
| MEROPS | 10,984 | 10,981 (99.97%) | 70.7% |

\* Among mapped genes with any Pfam, the share carrying a carbohydrate-active (dbCAN2) or peptidase (MEROPS) Pfam, by keyword. As an offset check, 79% of CAZy hits map to a gene with a CAZy-type Pfam, but only about 25% of the genes one position up- or downstream do. Most remaining mismatches are real enzymes whose Pfam names lack the keywords, such as β-1,4-mannooligosaccharide phosphorylase (GH130), NamZ (GH171) and heparinase (PL12), or GH109 Gfo/Idh oxidoreductases, which are excluded anyway.

### 2. Substrate and role of each gene

Each gene is assigned to substrates with one of three roles:

| Role | Meaning |
|---|---|
| **substrate-specific** | the family, or the gene's KO, acts on one polymer |
| **broad-specificity** | a family acting on several substrates (e.g. GH1, GH2, GH3, GH5, GH16, GH43). Broad-specificity genes cannot make a call on their own |
| **housekeeping** | general cellular carbon processing; removed from the screen, with the reason written to `substrate_screen_genes.csv` |

**CAZy families per substrate**

| Substrate | Source | Substrate-specific families | Broad-specificity families |
|---|---|---|---|
| Cellulose / xyloglucan | Plant | GH6, GH9, GH12, GH44, GH45, GH48, GH74, GH124; any gene with KO K01179, K19668 | GH1, GH3, GH5, GH8, GH94 |
| Xylan | Plant | GH10, GH11, GH67, GH115 | GH3, GH8, GH43, GH30, GH39, GH120, GH51, GH52 |
| Mannan | Plant | GH26, GH113, GH134; any gene with KO K01218 | GH5, GH130, GH2, GH27 |
| Pectin (galacturonan) | Plant | PL1, PL2, PL3, PL9, PL10, PL22, GH28, PL4, PL11, PL26 | GH105, GH88 |
| Arabinan / galactan | Plant | GH51, GH93, GH62, GH127, GH146, GH142, GH137, GH53; any gene with KO K01224 | GH43, GH2, GH42, GH35 |
| Sucrose / fructan / RFO | Plant | GH32, GH91 | GH36 |
| Starch / glycogen | Plant or microbial | GH97; any gene with KO K01176, K01200, K21575, K21574 | GH13, GH31, GH15, GH14, GH119 |
| Rhamnose polymers (RG-I, EPS) | Plant or microbial | GH78, GH106 | – |
| Protein / peptides | Plant or microbial | secreted peptidases (rule below) | exopeptidases (rule below) |
| Chitin | Microbial | GH18, GH19, GH46, GH75; any gene with KO K01183 | GH20 |
| Peptidoglycan | Microbial | GH25; any gene with KO K07273 | GH24, GH108, GH171 |
| β-1,3/1,6-glucan | Microbial | GH17, GH55, GH64, GH81, GH128, GH158, GH161, GH149, GH157; any gene with KO K01180 | GH3, GH30, GH16 |
| α-Mannan / N-glycan | Microbial | GH76, GH92, GH99, GH125, GH47, GH85; any gene with KO K01227 | GH130, GH20, GH38, GH63 |
| Fucose polymers (fucoidan, EPS) | Microbial | GH29, GH95, GH151, GH107, GH168, GH141 | – |
| Algal (alginate, agar, ulvan) | Microbial | PL5, PL6, PL7, PL14, PL15, PL17, PL18, PL31, PL32, PL34, PL36, PL38, PL39, PL41, PL24, PL25, PL28, PL40, GH50, GH86, GH96, GH117, GH118, GH82, GH150, GH167 | GH105, GH16 |
| Uronic-acid EPS / GAG | Microbial | PL8, PL12, PL13, PL21, PL23, PL29, PL30, PL33, PL35, GH79 | GH88 |

GH13 (α-amylase family) is substrate-specific for starch only when the gene's KO is α-amylase (K01176), pullulanase (K01200), neopullulanase (K21575) or glucan 1,4-α-glucosidase (K21574); otherwise it is broad-specificity, or housekeeping if the KO is a glycogen or trehalose enzyme. GH18 genes with the ENGase KO K01227 count for N-glycans, not chitin. A gene's KO overrides its family: GH5 with endoglucanase K01179 is substrate-specific for cellulose, GH5 with mannanase K01218 for mannan.

**Housekeeping (excluded)**

| Basis | Excluded |
|---|---|
| Family | GH23 (lytic transglycosylase (cell-wall remodelling)); GH73 (FlgJ / autolysin (cell-wall remodelling)); GH102 (lytic transglycosylase); GH103 (lytic transglycosylase); GH104 (lytic transglycosylase); GH77 (amylomaltase MalQ (glycogen/maltodextrin turnover)); GH57 (glycogen branching / 4-alpha-glucanotransferase); GH133 (glycogen debranching); GH65 (trehalose/maltose phosphorylase (intracellular)); GH37 (trehalase (osmolyte turnover)); GH4 (NAD-dependent intracellular glycosidase); GH100 (intracellular alkaline invertase); GH109 (Gfo/Idh oxidoreductase look-alike); GH114 (own EPS / biofilm polysaccharide); GH153 (PgaB, own PNAG biofilm) |
| KO (any family) | K00700 glgB glycogen branching; K02438 glgX glycogen debranching; K01214 treX/isoamylase glycogen debranching; K00705 malQ 4-alpha-glucanotransferase; K01236 treZ trehalose synthesis; K06044 treY trehalose synthesis; K05343 treS trehalose synthase; K16147 glgE maltosyltransferase; K01207 nagZ peptidoglycan recycling; K08304 mltA lytic transglycosylase; K08305 mltB lytic transglycosylase; K08306 mltC lytic transglycosylase; K08307 mltD lytic transglycosylase; K08309 slt lytic transglycosylase; K03642 rlpA lytic transglycosylase |
| Peptidase KO / domain | K04771 degP/htrA periplasmic chaperone-protease; K04772 degQ periplasmic protease; K04691 degS envelope-stress protease; trypsin-fold genes with a PDZ domain and no secretion tag (HtrA-type) |
| Peptidase family | MEROPS families not listed below (signal peptidases, Lon, ClpP, FtsH, HtpX, RseP, MetAP, D-Ala-D-Ala peptidases and others) |

**Peptidases.** METABOLIC's MEROPS table misses most secreted peptidases in these MAGs: anvi'o finds 828 Subtilase and 564 gingipain (C25) Pfam genes, against about 100 MEROPS genes in the secreted families. Peptidase genes are therefore taken from MEROPS and from anvi'o Pfam (4,703 genes found only by Pfam).

- **substrate-specific (secreted endopeptidases):** MEROPS A01, C01A, C10, C25, M04, M06, M09, M10A, M12A, M36, M43, M64, M72, M75, S01A, S08A, S08B, S53; or Pfam Astacin (Peptidase family M12A); Fungalysin metallopeptidase (M36); IgA Peptidase M64; Imelysin; Immune inhibitor A peptidase M6, catalytic domain; Papain family cysteine protease; Peptidase C10 family; Peptidase M10 serralysin C terminal; Peptidase family C25; Subtilase family; Thermolysin metallopeptidase, catalytic domain; Trypsin; Trypsin-like peptidase domain.
- **broad-specificity (exopeptidases):** MEROPS M01, M14A, M14B, M14C, M14D, M14X, M28A, M28B, M28C, M28D, M28F, M28X, M61, S09B, S10, S46, T03; or Pfam Peptidase M61 N-terminal domain; Peptidase family M1 domain; Peptidase family M13; Peptidase family M28; Zinc carboxypeptidase.
- Substrate-specific-domain genes with an intracellular KO (K01372 pepC aminopeptidase C (intracellular); K17734 aprX intracellular subtilisin) are downgraded to broad-specificity.
- Any peptidase with a T9SS C-terminal sorting domain (PF18962) or a bacterial pre-peptidase C-terminal domain (PF04151) is substrate-specific, whatever its family.

Across all MAGs: 5,673 substrate-specific, 7,361 broad-specificity, 14,547 housekeeping and 532 unassigned genes (families with no substrate assignment).

### 3. Gene context: is the enzyme used on an external polymer?

| Evidence | Definition |
|---|---|
| **In PUL** | a SusC-like gene (K21573, or TonB-dependent receptor plug + β-barrel Pfams) and a SusD-like gene (K21572, or SusD/RagB Pfam), at most 2 genes apart, lie within 10 kb on the same contig: a Bacteroidetes polysaccharide-utilization locus |
| **Secreted** | the gene carries a type IX secretion C-terminal sorting domain (PF18962); for peptidases also PF04151 |
| **Extracellular** | In PUL or Secreted: strong evidence |
| **Near transporter** | a sugar transporter (CUT1/CUT2 ABC, PTS EII, sugar MFS/GPH/FHS families) within 10 kb on the same contig; peptide transporters for peptidases. Weak evidence (below) |
| **Catabolism** (genome-wide) | the pathway for the released monomer is complete: xylose *xylA*+*xylB*; arabinose *araA*+*araB*+*araD*; galacturonate *kduI*+*kduD* or *uxaC*+*uxaB*+*uxaA*; rhamnose *rhaA*+*rhaB*; fucose *fucI*+*fucK*; GlcNAc *nagA*+*nagB*; MurNAc *murQ*; fructose *scrK*; cellobiose phosphorylase; amino acids *iorAB* or *gdh* |
| **Uptake** (genome-wide) | a substrate-specific transporter: *xylFGH*, *araFGH*/*araE*, *exuT*/*kdgT*, *rhaT*, *fucP*, chitobiose PTS / *ngcEFG* / *nagE*, cellobiose ABC/PTS, *malEFG*/maltose MFS, fructose PTS / raffinose ABC, mannose PTS, oligo/dipeptide ABC, POT, OPT, CstA |

A background check against 40,000 random genes shows that transporter proximity barely separates real substrate enzymes from housekeeping ones, while PUL membership and secretion tags do:

| Gene set | In PUL | Near sugar transporter | T9SS-tagged |
|---|---|---|---|
| Random genes | 0.3% | 4.4% | 0.4% |
| Housekeeping GHs | 0.5% | 8.6% | 0.1% |
| Substrate-specific GHs (all MAGs) | 4.5% | 11.4% | 5.4% |
| Substrate-specific GHs (Bacteroidales) | 12.5% | 12.0% | 9.4% |

Transporter proximity therefore counts only as supporting evidence. Per-family values are in `substrate_screen_family_specificity_QC.csv`.

### 4. Calls

*Support evidence* = catabolism, uptake, or a substrate-specific gene near a transporter. For substrates with no specific pathway to check (β-1,3/1,6-glucan, α-mannan/N-glycan, algal) it is a substrate-specific gene near a transporter or at least 2 substrate-specific genes.

| Call | Criteria |
|---|---|
| **High** | ≥ 1 extracellular substrate-specific gene (PUL or secreted) **and** support evidence |
| **Medium** | ≥ 1 extracellular substrate-specific gene, **or** substrate-specific gene(s) with support evidence |
| **Low** | substrate-specific gene(s) with no other evidence, **or** extracellular broad-specificity genes with catabolism or uptake |
| **No** | none of the above |

Peptidoglycan is capped at Medium: no MAG carries the MurNAc transporter *murP*, and *murQ* also serves cell-wall recycling.

## Results

**Calls across all 388 MAGs**

| Substrate | Source | High | Medium | Low | No |
|---|---|---|---|---|---|
| Cellulose / xyloglucan | Plant | 22 | 39 | 51 | 276 |
| Xylan | Plant | 17 | 53 | 19 | 299 |
| Mannan | Plant | 3 | 15 | 59 | 311 |
| Pectin (galacturonan) | Plant | 24 | 30 | 68 | 266 |
| Arabinan / galactan | Plant | 20 | 60 | 46 | 262 |
| Sucrose / fructan / RFO | Plant | 1 | 25 | 12 | 350 |
| Starch / glycogen | Plant or microbial | 9 | 42 | 51 | 286 |
| Rhamnose polymers (RG-I, EPS) | Plant or microbial | 7 | 43 | 31 | 307 |
| Protein / peptides | Plant or microbial | 68 | 260 | 16 | 44 |
| Chitin | Microbial | 5 | 22 | 46 | 315 |
| Peptidoglycan | Microbial | 0 | 7 | 26 | 355 |
| β-1,3/1,6-glucan | Microbial | 6 | 19 | 37 | 326 |
| α-Mannan / N-glycan | Microbial | 8 | 34 | 34 | 312 |
| Fucose polymers (fucoidan, EPS) | Microbial | 5 | 59 | 38 | 286 |
| Algal (alginate, agar, ulvan) | Microbial | 4 | 13 | 16 | 355 |
| Uronic-acid EPS / GAG | Microbial | 2 | 23 | 53 | 310 |

![Fermentation substrates of the 13 vadinHA17 MAGs](substrate_screen_vadinHA17_heatmap.png)

**Figure 1.** Degradation capacity of the 13 vadinHA17 MAGs for 16 substrates, grouped by source. Cell color gives the call; numbers are substrate-specific genes. Left columns: SusC/SusD loci and T9SS-tagged proteins per MAG. Rows are grouped by GTDB genus (label color).

![Degradation capacity by taxonomic guild](substrate_screen_guild_heatmap.png)

**Figure 2.** Percentage of MAGs in each taxonomic guild with a High or Medium call (large number) and with a High call (in brackets). vadinHA17 are shown separately from the other Bacteroidales fermenters.

**vadinHA17 compared with the other fermenters** (Fermenter and Putative fermenter guilds; Fisher's exact test, Benjamini–Hochberg q)

| Substrate | vadinHA17 ≥ Medium | Others ≥ Medium | q | vadinHA17 High | Others High | q (High) |
|---|---|---|---|---|---|---|
| Cellulose / xyloglucan | 9/13 | 44/214 | 0.001 | 5/13 | 17/214 | 0.017 |
| Xylan | 9/13 | 48/214 | 0.002 | 4/13 | 12/214 | 0.026 |
| Mannan | 3/13 | 15/214 | 0.097 | 0/13 | 3/214 | 1.000 |
| Pectin (galacturonan) | 9/13 | 40/214 | 6.1×10⁻⁴ | 7/13 | 17/214 | 3.7×10⁻⁴ |
| Arabinan / galactan | 11/13 | 60/214 | 2.7×10⁻⁴ | 8/13 | 12/214 | 6.5×10⁻⁶ |
| Sucrose / fructan / RFO | 1/13 | 19/214 | 1.000 | 0/13 | 1/214 | 1.000 |
| Starch / glycogen | 8/13 | 37/214 | 0.002 | 2/13 | 6/214 | 0.140 |
| Rhamnose polymers (RG-I, EPS) | 12/13 | 36/214 | 2.1×10⁻⁷ | 1/13 | 6/214 | 0.497 |
| Protein / peptides | 13/13 | 182/214 | 0.275 | 13/13 | 47/214 | 1.7×10⁻⁷ |
| Chitin | 6/13 | 19/214 | 0.002 | 2/13 | 3/214 | 0.073 |
| Peptidoglycan | 0/13 | 5/214 | 1.000 | 0/13 | 0/214 | 1.000 |
| β-1,3/1,6-glucan | 5/13 | 17/214 | 0.007 | 2/13 | 4/214 | 0.091 |
| α-Mannan / N-glycan | 10/13 | 25/214 | 2.5×10⁻⁶ | 1/13 | 7/214 | 0.508 |
| Fucose polymers (fucoidan, EPS) | 13/13 | 44/214 | 8.1×10⁻⁸ | 1/13 | 4/214 | 0.412 |
| Algal (alginate, agar, ulvan) | 1/13 | 15/214 | 1.000 | 0/13 | 4/214 | 1.000 |
| Uronic-acid EPS / GAG | 4/13 | 16/214 | 0.027 | 1/13 | 1/214 | 0.198 |

**Per-MAG calls for vadinHA17**

| MAG | Genus | SusC/SusD loci | T9SS proteins | Cellulose / xyloglucan | Xylan | Mannan | Pectin (galacturonan) | Arabinan / galactan | Sucrose / fructan / RFO | Starch / glycogen | Rhamnose polymers (RG-I, EPS) | Protein / peptides | Chitin | Peptidoglycan | β-1,3/1,6-glucan | α-Mannan / N-glycan | Fucose polymers (fucoidan, EPS) | Algal (alginate, agar, ulvan) | Uronic-acid EPS / GAG |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 3300085566_s11 | *LD21* | 10 | 12 | Medium (11) | Medium (1) | Low (1) | High (7) | High (4) | No | Low (3) | Medium (12) | High (4) | Medium (4) | No | Medium (2) | High (4) | Medium (18) | Low (1) | Medium (1) |
| 3300085582_s70 | *LD21* | 3 | 22 | Low (1) | No | Low (1) | High (3) | Medium (8) | No | Low | Medium (2) | High (6) | No | No | Medium (2) | Medium (2) | Medium (3) | No | Medium (1) |
| Jul24_30cm_Bin_50 | *LD21* | 14 | 22 | Low (4) | High (3) | Low (2) | High (3) | Medium (8) | No | Medium (6) | Medium (9) | High (9) | No | No | Low (1) | Medium (2) | Medium (9) | Medium (2) | Medium (1) |
| Jun23_5_cm_Bin_1 | *LD21* | 10 | 27 | High (8) | High (4) | No | No | High (8) | Low (1) | Medium (2) | Medium (6) | High (10) | No | No | Low (1) | Medium (2) | Medium (7) | Low (1) | No |
| Sep22_20cm_Bin_41 | *LD21* | 5 | 18 | High (2) | Medium (2) | No | Medium (2) | High (7) | Medium (1) | Low (1) | No | High (9) | No | No | No | No | High (11) | No | No |
| Sep22_30cm_Bin_4 | *LD21* | 3 | 12 | Low (1) | Medium (2) | No | Medium (5) | High (4) | No | Low (1) | Medium (4) | High (5) | No | No | No | No | Medium (2) | No | No |
| Sep22_5cm_Bin_22 | *LD21* | 8 | 16 | Low (2) | High (4) | No | High (10) | High (7) | No | Low (3) | High (6) | High (7) | No | No | Low (1) | Medium (2) | Medium (7) | No | No |
| Sep24_5cm_Bin_14 | *LD21* | 7 | 24 | Medium (7) | No | Low (1) | Low (1) | High (9) | Low (1) | Medium (4) | Medium (7) | High (10) | No | No | Low (1) | Low (1) | Medium (7) | No | No |
| 3300085511_s2 | *SR-FBR-E99* | 16 | 24 | High (6) | High (3) | Medium (2) | High (6) | High (9) | No | High (3) | Medium (3) | High (11) | Medium (2) | Low | No | Medium (4) | Medium (3) | No | No |
| 3300085559_s48 | *SR-FBR-E99* | 5 | 10 | Medium (3) | Medium (1) | Low (1) | High (4) | Low (3) | No | Medium (1) | Medium (2) | High (7) | Medium (1) | No | Low (1) | Medium (3) | Medium (1) | No | No |
| 3300085566_s47 | *SR-FBR-E99* | 10 | 17 | High (4) | No | No | Low (2) | Low (4) | No | Medium (3) | Medium (1) | High (5) | High (2) | Low | High (2) | Medium (3) | Medium (5) | No | Low (1) |
| Jul24_30cm_Bin_23 | *SR-FBR-E99* | 12 | 28 | High (6) | Medium (3) | Medium (1) | High (7) | Medium (8) | No | Medium (3) | Medium (3) | High (13) | High (2) | Low | Medium (1) | Medium (4) | Medium (7) | No | High (1) |
| 3300085506_s2 | *G020353115* | 10 | 49 | Medium (5) | Low | Medium (3) | No | High (9) | No | High (4) | Medium (7) | High (10) | Medium (2) | No | High (3) | Medium (1) | Medium (7) | No | No |

Numbers in brackets: substrate-specific genes.

**Notes**

- **Protein.** All 13 vadinHA17 MAGs are High: each secretes 1–9 T9SS-tagged peptidases, mostly subtilases and gingipain-type (C25) cysteine proteases, and carries peptide uptake and amino-acid catabolism. Only 47 of 214 other fermenters reach High. This fits the branched-chain and aromatic acids, NH₃ and indole predicted by the vadinHA17 fermentation-product screen. A High or Medium protein call is near-universal (most MAGs carry at least one non-HtrA trypsin, subtilase or papain gene plus peptide transporters), so only High discriminates for protein.
- **Plant cell-wall polysaccharides.** vadinHA17 are enriched in pectin, arabinan/galactan, cellulose/xyloglucan and xylan degradation, and their plant-polymer substrate-specific genes sit in SusC/SusD loci more often (31 of 283, 11%) than those of other fermenters (64 of 1,413, 4.5%). The strongest signal is for the pectic polysaccharides: homogalacturonan, arabinan/galactan side chains and rhamnose-containing RG-I. Sucrose/fructan, mannan and algal polysaccharides are rarely called.
- **Microbial polymers.** Fucose-containing polymers (13/13 ≥ Medium), α-mannan/N-glycans (10/13) and rhamnose-containing EPS are widespread in vadinHA17, so microbial exopolysaccharides and glycoproteins are likely substrates along with plant material. Chitin is called mainly in *SR-FBR-E99* and in *G020353115*; no vadinHA17 reaches Medium for peptidoglycan.
- **Other guilds.** Only the other Bacteroidales fermenters match vadinHA17 for polysaccharides. Anaerolineae and other fermenter lineages have fewer, mostly Medium calls. Archaeal, Dehalococcoidia and DPANN/CPR putative fermenters, syntrophs, sulfate reducers and methanogens have almost no polysaccharide capacity.
- **Limitations.** No CE, AA or CBM families (METABOLIC reports GH and PL only), so pectin methylesterase (CE8) and acetyl/feruloyl xylan esterases are not screened. There is no GH subfamily assignment (GH5_x, GH43_x, GH30_x) and no signal-peptide prediction beyond T9SS and pre-peptidase domains. Gene context is limited by contig length (N50 about 8 kb), so real degraders on short contigs are often Medium rather than High. Calls show genetic capacity, not activity.

## Running the script

Requirements: Python 3 with `pandas`, `numpy`, `scipy`, `matplotlib` and `openpyxl` (to read the METABOLIC workbook). The script expects to sit in a folder (e.g. `ANVIO-METABOLISM/`) that also holds `GTDB_R226_novelty_and_taxonomic_guilds_per_MAG.csv`, and whose parent holds `bins_summary.txt`, `bin_by_bin/` and `METABOLIC/METABOLIC_result.xlsx`. Edit `AM`, `D`, `METABOLIC` or `GUILDS` near the top if your layout differs.

```bash
python3 fermentation_substrate_screen_CAZy_MEROPS.py
```

Outputs are written to `FERMENTATION-SUBSTRATE-SCREEN-CAZY-MEROPS/` next to the script. The run takes about 20 s.

## Script

<details>
<summary><code>fermentation_substrate_screen_CAZy_MEROPS.py</code> (click to expand)</summary>

```python
#!/usr/bin/env python
"""
Fermentation-substrate screen for all MAGs: which plant- and microbe-derived polymers can
each MAG plausibly break down and take up?

Inputs
  ../bins_summary.txt                         MAG name -> bin_by_bin folder, anvi'o redundancy
  ../bin_by_bin/<folder>/*gene_calls.txt      anvi'o gene calls with KOfam + Pfam annotations
  ../METABOLIC/METABOLIC_result.xlsx          sheets dbCAN2Hit (CAZy GH/PL) and MEROPSHit
  GTDB_R226_novelty_and_taxonomic_guilds_per_MAG.csv   GTDB-Tk R226 taxonomy and taxonomic guild

Step 0  MAG quality filter: MAGs with anvi'o redundancy >= 12 % are excluded.

Step 1  Map METABOLIC hits to anvi'o genes. METABOLIC gene IDs are <contig>_<n>, where n is the
        n-th Prodigal gene on that contig. The n-th anvi'o gene on the same contig (sorted by
        start) is the same gene. The match is checked against Pfam: the mapped anvi'o gene should
        carry a carbohydrate-active (GH/PL hits) or peptidase (MEROPS hits) Pfam domain.

Step 2  Classify each CAZyme gene into a substrate and role.
  substrate-specific  family (or the gene's KO) acts on one polymer, e.g. GH10/GH11 xylanase,
                PL1/PL9/GH28 pectin, GH18/GH19 chitinase, KO K01176 alpha-amylase
  broad-specificity   family that acts on several substrates (GH1, GH2, GH3, GH5, GH16, GH43 ...)
                Broad-specificity genes never make a call on their own (see Step 4).
  housekeeping  general cellular carbon processing, removed from the screen:
                - families: GH23, GH73, GH102-104 (lytic transglycosylases, cell-wall remodelling),
                  GH77/GH57/GH133 (glycogen), GH65/GH37/GH4/GH100 (intracellular sugar processing),
                  GH109/GH114/GH153 (own EPS/biofilm, Gfo/Idh look-alikes)
                - any GH gene whose KO is glycogen/trehalose metabolism (glgB, glgX/treX, malQ,
                  treS, treY, treZ, glgE), peptidoglycan recycling (nagZ) or a lytic
                  transglycosylase (mltA-G, slt)
        Housekeeping genes are written to the per-gene table with the reason, so the exclusion can
        be audited.
  Peptidases come from METABOLIC MEROPS hits plus anvi'o Pfam peptidase domains (MEROPS misses
  most secreted peptidases: 828 Subtilase and 564 gingipain Pfam genes vs ~100 MEROPS genes in those families).
  Trypsin-fold genes with degP/degQ/degS KOs or a PDZ domain (HtrA chaperone-proteases) and
  papain/subtilase genes with intracellular KOs (pepC K01372, aprX K17734) are broad-specificity; any
  peptidase carrying a T9SS or pre-peptidase C-terminal domain is substrate-specific.
  MEROPS families are classified the same way: substrate-specific = classically secreted endopeptidases
  (S08 subtilisins, S01A, M04 thermolysin, M06, M10, M12, M64, M72, M75, C25 gingipain, C01A,
  S53); broad-specificity = exopeptidases used by peptide-fermenting bacteria (S09B DPP-IV, S46 DPP-7/11,
  M28, M14, S10, M61, M01, T03); all other families (signal peptidases, Lon, ClpP, FtsH, HtpX,
  RseP, MetAP, D-Ala-D-Ala peptidases, ...) are housekeeping and not counted.

Step 3  Gene context, to test whether a hydrolase is used on an external polymer.
  in_PUL        a SusC-like (K21573 or TonB-dependent receptor plug + barrel Pfams) and a SusD-like
                (K21572 or SusD/RagB Pfam) pair, adjacent (<= 2 genes apart), lies within 10 kb on
                the same contig: a Bacteroidetes polysaccharide-utilization locus
  transporter   a sugar transporter (CUT1/CUT2 ABC, PTS EII, sugar MFS/GPH/FHS families; peptide
                transporters for peptidases) within 10 kb on the same contig
  secreted      the gene carries a type IX secretion C-terminal sorting domain (PF18962) or, for
                peptidases, a bacterial pre-peptidase C-terminal domain (PF04151)
  extracellular in_PUL or secreted (strong evidence the enzyme acts on an external polymer)
  Background check (40,000 random genes): in_PUL 0.3 %, near sugar transporter 4.4 %,
  T9SS CTD 0.4 %. Housekeeping GHs: 0.5 % / 8.6 % / 0.1 %. Substrate-specific GHs: 4.5 % / 11.4 % / 5.4 %
  (Bacteroidales substrate-specific GHs: 12.5 % in PUL, 9.4 % CTD). Transporter proximity barely separates
  substrate-specific from housekeeping GHs, so it is used only as supporting evidence.
  Genome-wide pathway checks:
  catabolism    the monomer pathway is complete, e.g. xylA+xylB (xylose), araA+araB+araD,
                kduI+kduD or uxaC+uxaB+uxaA (galacturonate), rhaA+rhaB, fucI+fucK, nagA+nagB,
                murQ, scrK, cellobiose phosphorylase; iorAB or gdh for amino acids
  uptake        a substrate-specific transporter is present, e.g. xylFGH, araFGH/araE, exuT,
                rhaT, fucP, chb/ngc chitobiose systems, malEFG, oligopeptide/dipeptide ABC, POT, OPT

Step 4  Call per MAG and substrate
  support evidence = monomer catabolism, specific uptake, or a substrate-specific gene near a transporter;
                     for substrates with no specific pathway (beta-1,3/1,6-glucan, alpha-mannan,
                     algal) a substrate-specific gene near a transporter or >= 2 of them
  High      >= 1 extracellular substrate-specific gene (PUL or secreted) + support evidence
  Medium    >= 1 extracellular substrate-specific gene, or substrate-specific gene(s) +
            support evidence
  Low       substrate-specific gene(s) with no other evidence, or extracellular
            broad-specificity genes with
            catabolism/uptake
  No        none of the above
  Peptidoglycan is capped at Medium: no MAG carries MurP, and murQ is shared with
  cell-wall recycling.

Limitations
  - METABOLIC's dbCAN2 table reports GH and PL families only (no CE, AA or CBM), so pectin
    methylesterase (CE8) and feruloyl/acetyl xylan esterases are not screened.
  - No subfamily assignment (GH5_x, GH43_x, GH30_x) and no signal-peptide prediction. Linkage
    is limited by contig length (N50 ~ 8 kb), so Medium is the typical call for real degraders
    on short contigs.

Outputs (FERMENTATION-SUBSTRATE-SCREEN-CAZY-MEROPS/)
  substrate_screen_genes.csv                 every mapped CAZyme/peptidase gene with role and context
  substrate_screen_calls_per_MAG.csv         call + evidence counts per MAG and substrate (wide)
  substrate_screen_calls_long.csv            same, long format
  substrate_screen_family_specificity_QC.csv per family: n genes, % housekeeping KO, % PUL,
                                             % near transporter, % secreted
  substrate_screen_mapping_QC.csv            METABOLIC -> anvi'o gene mapping check
  substrate_screen_guild_summary.csv         % MAGs >= Medium per taxonomic guild
  substrate_screen_vadinHA17_vs_fermenters.csv  Fisher tests (>= Medium and High), vadinHA17 vs
                                             other fermenters (Fermenter + Putative fermenter guilds)
  substrate_screen_vadinHA17_heatmap.png/svg, substrate_screen_guild_heatmap.png/svg
"""
import glob
import os
import re

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch, Rectangle
from scipy.stats import fisher_exact

plt.rcParams["svg.fonttype"] = "none"
plt.rcParams["font.family"] = "Arial"

AM = os.path.dirname(os.path.abspath(__file__))
D = os.path.dirname(AM)
METABOLIC = f"{D}/METABOLIC/METABOLIC_result.xlsx"
GUILDS = f"{AM}/GTDB_R226_novelty_and_taxonomic_guilds_per_MAG.csv"
OUTD = f"{AM}/FERMENTATION-SUBSTRATE-SCREEN-CAZY-MEROPS"
MAX_REDUNDANCY = 12
WINDOW = 10_000          # bp, gene-context window

# ---------------------------------------------------------------- substrates
SUBSTRATES = [  # key, label, source
    ("CELL", "Cellulose / xyloglucan", "Plant"),
    ("XYL", "Xylan", "Plant"),
    ("MAN", "Mannan", "Plant"),
    ("PEC", "Pectin (galacturonan)", "Plant"),
    ("ARA", "Arabinan / galactan", "Plant"),
    ("SUC", "Sucrose / fructan / RFO", "Plant"),
    ("STA", "Starch / glycogen", "Plant or microbial"),
    ("RHA", "Rhamnose polymers (RG-I, EPS)", "Plant or microbial"),
    ("PRO", "Protein / peptides", "Plant or microbial"),
    ("CHI", "Chitin", "Microbial"),
    ("PGN", "Peptidoglycan", "Microbial"),
    ("BGL", "β-1,3/1,6-glucan", "Microbial"),
    ("AMN", "α-Mannan / N-glycan", "Microbial"),
    ("FUC", "Fucose polymers (fucoidan, EPS)", "Microbial"),
    ("ALG", "Algal (alginate, agar, ulvan)", "Microbial"),
    ("URO", "Uronic-acid EPS / GAG", "Microbial"),
]
SKEYS = [s[0] for s in SUBSTRATES]
SLAB = {s[0]: s[1] for s in SUBSTRATES}
SSRC = {s[0]: s[2] for s in SUBSTRATES}

# ---------------------------------------------------------------- CAZy family rules
FAM = {}


def add(fams, sub, role):
    for f in fams.split():
        FAM.setdefault(f, []).append((sub, role))


add("GH6 GH9 GH12 GH44 GH45 GH48 GH74 GH124", "CELL", "substrate-specific")
add("GH1 GH3 GH5 GH8 GH94", "CELL", "broad-specificity")
add("GH10 GH11 GH67 GH115", "XYL", "substrate-specific")
add("GH43 GH30 GH39 GH120 GH51 GH52 GH3 GH8", "XYL", "broad-specificity")
add("GH26 GH113 GH134", "MAN", "substrate-specific")
add("GH5 GH130 GH2 GH27", "MAN", "broad-specificity")
add("PL1 PL2 PL3 PL9 PL10 PL22 GH28 PL4 PL11 PL26", "PEC", "substrate-specific")
add("GH105 GH88", "PEC", "broad-specificity")
add("GH93 GH51 GH62 GH127 GH146 GH142 GH137 GH53", "ARA", "substrate-specific")
add("GH43 GH2 GH42 GH35", "ARA", "broad-specificity")
add("GH32 GH91", "SUC", "substrate-specific")
add("GH36", "SUC", "broad-specificity")
add("GH97", "STA", "substrate-specific")
add("GH13 GH31 GH15 GH14 GH119", "STA", "broad-specificity")
add("GH78 GH106", "RHA", "substrate-specific")
add("GH18 GH19 GH46 GH75", "CHI", "substrate-specific")
add("GH20", "CHI", "broad-specificity")
add("GH25", "PGN", "substrate-specific")
add("GH24 GH108 GH171", "PGN", "broad-specificity")
add("GH17 GH55 GH64 GH81 GH128 GH158 GH161 GH149 GH157", "BGL", "substrate-specific")
add("GH16 GH30 GH3", "BGL", "broad-specificity")
add("GH76 GH92 GH99 GH125 GH47 GH85", "AMN", "substrate-specific")
add("GH38 GH63 GH130 GH20", "AMN", "broad-specificity")
add("GH29 GH95 GH151 GH107 GH168 GH141", "FUC", "substrate-specific")
add("PL5 PL6 PL7 PL14 PL15 PL17 PL18 PL31 PL32 PL34 PL36 PL38 PL39 PL41 "
    "PL24 PL25 PL28 PL40 GH50 GH86 GH96 GH117 GH118 GH82 GH150 GH167", "ALG", "substrate-specific")
add("GH16 GH105", "ALG", "broad-specificity")
add("PL8 PL12 PL13 PL21 PL23 PL29 PL30 PL33 PL35 GH79", "URO", "substrate-specific")
add("GH88", "URO", "broad-specificity")

HK_FAM = {
    "GH23": "lytic transglycosylase (cell-wall remodelling)",
    "GH73": "FlgJ / autolysin (cell-wall remodelling)",
    "GH102": "lytic transglycosylase", "GH103": "lytic transglycosylase",
    "GH104": "lytic transglycosylase",
    "GH77": "amylomaltase MalQ (glycogen/maltodextrin turnover)",
    "GH57": "glycogen branching / 4-alpha-glucanotransferase",
    "GH133": "glycogen debranching",
    "GH65": "trehalose/maltose phosphorylase (intracellular)",
    "GH37": "trehalase (osmolyte turnover)",
    "GH4": "NAD-dependent intracellular glycosidase",
    "GH100": "intracellular alkaline invertase",
    "GH109": "Gfo/Idh oxidoreductase look-alike",
    "GH114": "own EPS / biofilm polysaccharide",
    "GH153": "PgaB, own PNAG biofilm",
}
HK_KO = {
    "K00700": "glgB glycogen branching", "K02438": "glgX glycogen debranching",
    "K01214": "treX/isoamylase glycogen debranching", "K00705": "malQ 4-alpha-glucanotransferase",
    "K01236": "treZ trehalose synthesis", "K06044": "treY trehalose synthesis",
    "K05343": "treS trehalose synthase", "K16147": "glgE maltosyltransferase",
    "K01207": "nagZ peptidoglycan recycling",
    "K08304": "mltA lytic transglycosylase", "K08305": "mltB lytic transglycosylase",
    "K08306": "mltC lytic transglycosylase", "K08307": "mltD lytic transglycosylase",
    "K08309": "slt lytic transglycosylase", "K03642": "rlpA lytic transglycosylase",
}
KO_SPECIFIC = {  # a gene with one of these KOs is substrate-specific for that substrate, whatever its family
    "K01179": "CELL", "K19668": "CELL", "K01218": "MAN", "K01224": "ARA",
    "K01176": "STA", "K01200": "STA", "K21575": "STA", "K21574": "STA",
    "K01183": "CHI", "K01227": "AMN", "K01180": "BGL", "K07273": "PGN",
}

PEP_SPECIFIC = set("S08A S08B S01A M04 M06 M09 M10A M12A M36 M43 M64 M72 M75 C25 C01A C10 S53 A01".split())
PEP_BROAD = set("S09B S46 M28A M28B M28C M28D M28F M28X M14A M14B M14C M14D M14X S10 M61 M01 T03".split())
# METABOLIC's MEROPS table misses most secreted peptidases (e.g. 828 anvi'o Subtilase and 564
# gingipain Pfam genes vs ~100 MEROPS genes in secreted families), so anvi'o Pfam domains are used too.
PEP_SPECIFIC_PF = {"Subtilase family", "Peptidase family C25", "Papain family cysteine protease",
               "Thermolysin metallopeptidase, catalytic domain",
               "Immune inhibitor A peptidase M6, catalytic domain", "IgA Peptidase M64",
               "Peptidase C10 family", "Fungalysin metallopeptidase (M36)",
               "Astacin (Peptidase family M12A)", "Imelysin", "Peptidase M10 serralysin C terminal",
               "Trypsin", "Trypsin-like peptidase domain"}
PEP_BROAD_PF = {"Peptidase family M28", "Zinc carboxypeptidase", "Peptidase family M1 domain",
              "Peptidase M61 N-terminal domain", "Peptidase family M13"}
PEP_HK_KO = {"K04771": "degP/htrA periplasmic chaperone-protease", "K04772": "degQ periplasmic protease",
             "K04691": "degS envelope-stress protease"}
PEP_INTRA_KO = {"K01372": "pepC aminopeptidase C (intracellular)",
                "K17734": "aprX intracellular subtilisin"}
TRYPSIN_PF = {"Trypsin", "Trypsin-like peptidase domain"}

# ---------------------------------------------------------------- transporters / pathways
SUGAR_TR_KO = set("""K02027 K02025 K02026 K10111 K10117 K10118 K10119 K10188 K10189 K10190
K10240 K10241 K10242 K10108 K10109 K10110 K17244 K17245 K17246 K10546 K10547 K10548
K02056 K02057 K02058 K10439 K10440 K10441 K10543 K10544 K10545 K10537 K10538 K10539
K02759 K02760 K02761 K02768 K02769 K02770 K02794 K02795 K02796 K02803 K02804 K02777
K08137 K02100 K08191 K16211 K03292 K02429 K02856 K02526""".split())
SUGAR_TR_PF = {"Sugar (and other) transporter", "MFS/sugar transport protein",
               "LacY proton/sugar symporter", "Sugar transport protein",
               "PTS system sugar-specific permease component"}
PEP_TR_KO = set("""K15580 K15581 K15582 K15583 K10823 K12368 K12369 K12370 K12371 K12372
K02035 K02033 K02034 K02031 K02032 K03305 K06200""".split())
PEP_TR_PF = {"OPT oligopeptide transporter protein",
             "Oligopeptide/dipeptide transporter, C-terminal region", "POT family"}
SUSC_PF = {"TonB-dependent Receptor Plug Domain", "TonB dependent receptor-like, beta-barrel"}
SUSD_PF = {"SusD family", "Susd and RagB outer membrane lipoprotein "}
CTD_PF = "Secretion system C-terminal sorting domain"
PPC_PF = "Bacterial pre-peptidase C-terminal domain"

CATAB = {  # alternatives; each alternative needs all KOs
    "XYL": [["K01805", "K00854"]],
    "ARA": [["K01804", "K00853", "K03077"]],
    "PEC": [["K01815", "K00065"], ["K01812", "K00041", "K01685"]],
    "URO": [["K01815", "K00065"]],
    "RHA": [["K01813", "K00848"]],
    "FUC": [["K01818", "K00879"]],
    "CHI": [["K01443", "K02564"]],
    "PGN": [["K07106"]],
    "SUC": [["K00847"]],
    "CELL": [["K00702"]],
    "PRO": [["K00179", "K00180"], ["K00262"], ["K00261"], ["K00260"], ["K15371"]],
}
UPTAKE = {  # alternatives: (KOs, minimum number present)
    "XYL": [(["K10543", "K10544", "K10545"], 2)],
    "ARA": [(["K10537", "K10538", "K10539"], 2), (["K02100"], 1)],
    "PEC": [(["K08191"], 1), (["K02526"], 1)],
    "URO": [(["K08191"], 1)],
    "RHA": [(["K02856"], 1)],
    "FUC": [(["K02429"], 1)],
    "CHI": [(["K02759", "K02760", "K02761"], 2), (["K17244", "K17245", "K17246"], 2),
            (["K02803", "K02804"], 1)],
    "CELL": [(["K10240", "K10241", "K10242"], 1), (["K02759", "K02760", "K02761"], 2)],
    "STA": [(["K10108", "K10109", "K10110"], 2), (["K16211"], 1)],
    "SUC": [(["K02768", "K02769", "K02770"], 2), (["K10117", "K10118", "K10119"], 2)],
    "MAN": [(["K02794", "K02795", "K02796"], 2)],
    "PRO": [(["K15580", "K15581", "K15582", "K15583", "K10823"], 3),
            (["K12368", "K12369", "K12370", "K12371", "K12372"], 3),
            (["K02035", "K02033", "K02034", "K02031", "K02032"], 3),
            (["K03305"], 1), (["K06200"], 1), (["PF_OPT"], 1)],
}
CAP = {"PGN": "Medium"}
CALLS = ["High", "Medium", "Low", "No"]
CALL_STYLE = {"High": ("#2f6b3a", "#ffffff"), "Medium": ("#b07d12", "#ffffff"),
              "Low": ("#e9d9a8", "#3a3a3a"), "No": ("#ffffff", "#8a8f98")}
GENUS_COLORS = {"LD21": "#1B6B7A", "SR-FBR-E99": "#B84A39", "G020353115": "#4A5878"}


def split(x):
    return [] if x != x else str(x).split("!!!")


def key(s):
    s = str(s).lower()
    s = re.sub(r"^x(?=\d)", "", s)
    s = re.sub(r"^(a_)+", "", s)
    s = re.sub(r"[._-]?contigs$", "", s)
    return re.sub(r"[^a-z0-9]", "", s)


def norm_fam(f):
    m = re.match(r"^(GH|PL|CE|AA|GT|CBM)0*(\d+)$", str(f))
    return f"{m.group(1)}{m.group(2)}" if m else str(f)


# ---------------------------------------------------------------- load
def load_gene_calls():
    summ = pd.read_csv(f"{D}/bins_summary.txt", sep="\t")
    hi = summ.percent_redundancy >= MAX_REDUNDANCY
    os.makedirs(OUTD, exist_ok=True)
    summ[hi][["bin_name_in_KO_tables", "percent_completion", "percent_redundancy"]] \
        .rename(columns={"bin_name_in_KO_tables": "MAG_ID"}) \
        .to_csv(f"{OUTD}/excluded_MAGs_redundancy_ge_{MAX_REDUNDANCY}pct.csv", index=False)
    print(f"  {hi.sum()} of {len(summ)} MAGs excluded (anvi'o redundancy >= {MAX_REDUNDANCY}%)")
    summ = summ[~hi]
    parts = []
    for mag, folder in zip(summ.bin_name_in_KO_tables, summ.bins):
        f = glob.glob(f"{D}/bin_by_bin/{folder}/*gene_calls*")
        if not f:
            print(f"  no gene_calls table for {mag}")
            continue
        d = pd.read_csv(f[0], sep="\t", usecols=["gene_callers_id", "contig", "start", "stop",
                                                 "KOfam", "KOfam (ACCESSION)", "Pfam"])
        d["MAG"] = mag
        parts.append(d)
    gc = pd.concat(parts, ignore_index=True)
    gc["kos"] = gc["KOfam (ACCESSION)"].map(lambda x: set(split(x)) - {""})
    gc["pfn"] = gc["Pfam"].map(lambda x: set(split(x)) - {""})
    gc = gc.sort_values(["MAG", "contig", "start"]).reset_index(drop=True)
    gc["order"] = gc.groupby(["MAG", "contig"]).cumcount() + 1     # 1-based, like Prodigal
    gc["mid"] = (gc.start + gc.stop) / 2
    return gc, summ


def load_metabolic(sheet, idcol, summ):
    t = pd.read_excel(METABOLIC, sheet)
    k2mag = {}
    for mag, folder in zip(summ.bin_name_in_KO_tables, summ.bins):
        k2mag[key(mag)] = mag
        k2mag.setdefault(key(folder), mag)
    rows, unmatched = [], []
    for c in t.columns:
        if not c.endswith(".Hits"):
            continue
        mag = k2mag.get(key(c[:-5]))
        if mag is None:
            unmatched.append(c[:-5])
            continue
        for fam, hits in zip(t[idcol], t[c]):
            for h in split(hits) if hits == hits else []:
                for g in str(h).split(";"):
                    g = g.strip()
                    if g:
                        contig, n = g.rsplit("_", 1)
                        rows.append((mag, norm_fam(fam), g, contig, int(n)))
    if unmatched:
        print(f"  {sheet}: {len(unmatched)} METABOLIC genomes not screened "
              f"(redundancy filter or not in bins_summary): {', '.join(unmatched[:6])}"
              + (" ..." if len(unmatched) > 6 else ""))
    return pd.DataFrame(rows, columns=["MAG", "family", "metabolic_gene", "contig", "order"])


# ---------------------------------------------------------------- classification
def classify_cazy(fams, kos):
    """Return (list of (substrate, role), housekeeping reason or '')."""
    hk = [HK_KO[k] for k in kos if k in HK_KO]
    if hk:
        return [], hk[0]
    kc = sorted({KO_SPECIFIC[k] for k in kos if k in KO_SPECIFIC})
    if kc:
        return [(s, "substrate-specific") for s in kc], ""
    out, hks = [], []
    for f in fams:
        if f in HK_FAM:
            hks.append(HK_FAM[f])
        out += FAM.get(f, [])
    if not out and hks:
        return [], hks[0]
    best = {}
    for s, r in out:      # substrate-specific beats broad-specificity for the same substrate
        if best.get(s) != "substrate-specific":
            best[s] = r
    return sorted(best.items()), ""


def classify_pep(fams, kos, pfn):
    secreted = CTD_PF in pfn or PPC_PF in pfn
    hk = [PEP_HK_KO[k] for k in kos if k in PEP_HK_KO]
    if hk:
        return [], hk[0]
    if pfn & TRYPSIN_PF and any("PDZ" in x for x in pfn) and not secreted:
        return [], "HtrA-type (trypsin + PDZ) periplasmic protease"
    spec = bool(fams & PEP_SPECIFIC) or bool(pfn & PEP_SPECIFIC_PF)
    broad = bool(fams & PEP_BROAD) or bool(pfn & PEP_BROAD_PF)
    intra = [PEP_INTRA_KO[k] for k in kos if k in PEP_INTRA_KO]
    if spec and intra and not secreted:
        spec, broad = False, True
    if (spec or broad) and secreted:          # a secreted peptidase of any family acts outside the cell
        return [("PRO", "substrate-specific")], ""
    if spec:
        return [("PRO", "substrate-specific")], ""
    if broad:
        return [("PRO", "broad-specificity")], ""
    return [], "intracellular / housekeeping peptidase family"


def context(gc, genes):
    """Add in_PUL, transporter and secreted flags to mapped genes."""
    gc = gc.copy()
    gc["is_sugar_tr"] = gc.kos.map(lambda s: bool(s & SUGAR_TR_KO)) | \
        gc.pfn.map(lambda s: bool(s & SUGAR_TR_PF))
    gc["is_pep_tr"] = gc.kos.map(lambda s: bool(s & PEP_TR_KO)) | \
        gc.pfn.map(lambda s: bool(s & PEP_TR_PF))
    gc["is_susc"] = gc.kos.map(lambda s: "K21573" in s) | gc.pfn.map(lambda s: SUSC_PF <= s)
    gc["is_susd"] = gc.kos.map(lambda s: "K21572" in s) | gc.pfn.map(lambda s: bool(s & SUSD_PF))
    # SusC-SusD pairs: adjacent within 2 genes on the same contig
    pairs = []
    for (mag, contig), g in gc[gc.is_susc | gc.is_susd].groupby(["MAG", "contig"]):
        c = g[g.is_susc]
        d = g[g.is_susd]
        for _, r in c.iterrows():
            close = d[(d.order - r.order).abs().between(1, 2)]
            if len(close):
                pairs.append((mag, contig, (r.mid + close.mid.iloc[0]) / 2))
    pul = pd.DataFrame(pairs, columns=["MAG", "contig", "mid"])
    n_pul = pul.groupby("MAG").size()

    def near(df, ref):
        res = np.zeros(len(df), bool)
        refg = {k: v.mid.values for k, v in ref.groupby(["MAG", "contig"])}
        for i, (m, c, x) in enumerate(zip(df.MAG, df.contig, df.mid)):
            v = refg.get((m, c))
            if v is not None and (np.abs(v - x) <= WINDOW).any():
                res[i] = True
        return res

    genes["in_PUL"] = near(genes, pul)
    genes["near_sugar_tr"] = near(genes, gc[gc.is_sugar_tr])
    genes["near_pep_tr"] = near(genes, gc[gc.is_pep_tr])
    genes["T9SS_CTD"] = genes.pfn.map(lambda s: CTD_PF in s)
    genes["PPC"] = genes.pfn.map(lambda s: PPC_PF in s)
    return genes, n_pul, gc


def genome_pathways(gc):
    ko_by_mag = gc.groupby("MAG").kos.agg(lambda s: set().union(*s))
    opt = set(gc[gc.pfn.map(lambda s: "OPT oligopeptide transporter protein" in s)].MAG)
    cat, upt = {}, {}
    for mag, kos in ko_by_mag.items():
        k2 = kos | ({"PF_OPT"} if mag in opt else set())
        for s in SKEYS:
            cat[(mag, s)] = any(all(k in k2 for k in alt) for alt in CATAB.get(s, []))
            upt[(mag, s)] = any(sum(k in k2 for k in ks) >= mn for ks, mn in UPTAKE.get(s, []))
    return cat, upt


# ---------------------------------------------------------------- main
def main():
    print("Loading anvi'o gene calls")
    gc, summ = load_gene_calls()
    mags = sorted(gc.MAG.unique())
    print(f"  {len(mags)} MAGs screened")

    print("Loading METABOLIC dbCAN2 and MEROPS hits")
    caz = load_metabolic("dbCAN2Hit", "CAZyme.ID", summ)
    pep = load_metabolic("MEROPSHit", "MEROPS.peptidase.ID", summ)
    caz["db"], pep["db"] = "dbCAN2", "MEROPS"
    hits = pd.concat([caz, pep], ignore_index=True)
    hits = hits[hits.MAG.isin(mags)]
    m = hits.merge(gc[["MAG", "contig", "order", "gene_callers_id", "start", "stop", "mid",
                       "KOfam", "KOfam (ACCESSION)", "Pfam", "kos", "pfn"]],
                   on=["MAG", "contig", "order"], how="left")

    # mapping QC
    cz_re = re.compile(r"glyco|hydrolase|lyase|cellulase|amylase|chitinase|lysozyme|pectin|"
                       r"alginate|xylanase|glucanase|galactosidase|fucosidase|sialidase|"
                       r"carbohydrate|sugar|polysaccharide|transglycosylase|SLT|pullulanase|"
                       r"hyaluronate|heparin|chondroitin|rhamno|arabino|mannosidase|glucosidase|"
                       r"CBM|Big_|Ig-like|DUF", re.I)
    pp_re = re.compile(r"peptidase|protease|trypsin|subtilase|aminopeptidase|carboxypeptidase|"
                       r"metallo|zinc|lon|clp|ftsh|signal|prepilin|sortase|gingipain|"
                       r"transpeptidase|amidase|DUF|NlpC|CHAP", re.I)
    qc = []
    for db, rx in [("dbCAN2", cz_re), ("MEROPS", pp_re)]:
        x = m[m.db == db]
        mapped = x.gene_callers_id.notna()
        dom = x.Pfam.fillna("").map(lambda s: bool(rx.search(s)))
        qc.append(dict(database=db, hits=len(x), mapped_to_anvio_gene=int(mapped.sum()),
                       pct_mapped=round(100 * mapped.mean(), 2),
                       mapped_with_any_Pfam=int((mapped & x.Pfam.notna()).sum()),
                       pct_of_Pfam_annotated_with_expected_domain=round(
                           100 * dom[mapped & x.Pfam.notna()].mean(), 1)))
    qc = pd.DataFrame(qc)
    qc.to_csv(f"{OUTD}/substrate_screen_mapping_QC.csv", index=False)
    print(qc.to_string(index=False))
    m = m[m.gene_callers_id.notna()].copy()
    m["gene_callers_id"] = m.gene_callers_id.astype(int)
    m["db"] = m.db.replace({"MEROPS": "Peptidase"})
    # peptidase genes found only by anvi'o Pfam
    pf = gc[gc.pfn.map(lambda x: bool(x & (PEP_SPECIFIC_PF | PEP_BROAD_PF)))]
    pf = pf[~pf.set_index(["MAG", "gene_callers_id"]).index.isin(
        m[m.db == "Peptidase"].set_index(["MAG", "gene_callers_id"]).index)]
    pf = pf.assign(family="Pfam only", db="Peptidase")
    print(f"  {len(pf)} peptidase genes added from anvi'o Pfam (not in METABOLIC MEROPS)")
    m = pd.concat([m, pf[m.columns.intersection(pf.columns)]], ignore_index=True)

    # one row per gene: collapse multi-family hits
    genes = (m.groupby(["MAG", "gene_callers_id", "db"])
             .agg(contig=("contig", "first"), start=("start", "first"), stop=("stop", "first"),
                  mid=("mid", "first"), families=("family", lambda s: set(s)),
                  KO=("KOfam (ACCESSION)", "first"), KO_name=("KOfam", "first"),
                  Pfam=("Pfam", "first"), kos=("kos", "first"), pfn=("pfn", "first"))
             .reset_index())
    genes["families"] = genes.families.map(lambda x: x - {"Pfam only"})
    genes["source"] = np.where(genes.db == "dbCAN2", "dbCAN2",
                               np.where(genes.families.map(len) > 0, "MEROPS", "Pfam only"))
    cls = [classify_cazy(f, k) if db == "dbCAN2" else classify_pep(f, k, pn)
           for f, k, pn, db in zip(genes.families, genes.kos, genes.pfn, genes.db)]
    genes["assignment"] = [c[0] for c in cls]
    genes["housekeeping_reason"] = [c[1] for c in cls]
    genes, n_pul, gc2 = context(gc, genes)
    # strong evidence of action on an external polymer: PUL membership or a secretion tag.
    # Transporter proximity is weak evidence (housekeeping GHs sit next to sugar transporters
    # 8.6 % of the time vs 11.4 % for substrate-specific GHs), so it only counts as support.
    genes["extracellular"] = np.where(genes.db == "Peptidase", genes.T9SS_CTD | genes.PPC,
                                      genes.in_PUL | genes.T9SS_CTD)
    genes["near_transporter"] = np.where(genes.db == "Peptidase", genes.near_pep_tr, genes.near_sugar_tr)

    # family specificity QC
    fq = []
    for db in ["dbCAN2", "Peptidase"]:
        x = genes[genes.db == db].copy()
        if db == "Peptidase":    # QC by Pfam family for Pfam-only genes
            x["families"] = [f if f else {"Pfam: " + "/".join(sorted(p & (PEP_SPECIFIC_PF | PEP_BROAD_PF)))}
                             for f, p in zip(x.families, x.pfn)]
        x = x.explode("families")
        for f, g in x.groupby("families"):
            if db == "dbCAN2":
                role = ("housekeeping (family)" if f in HK_FAM else
                        "/".join(sorted({f"{s}:{r}" for s, r in FAM.get(f, [])})) or "unassigned")
            else:
                role = ("PRO:substrate-specific" if f in PEP_SPECIFIC or f.startswith("Pfam") and set(f[6:].split("/")) & PEP_SPECIFIC_PF
                        else "PRO:broad-specificity" if f in PEP_BROAD or f.startswith("Pfam") else "housekeeping")
            fq.append(dict(database=db, family=f, role=role, n_genes=len(g), n_MAGs=g.MAG.nunique(),
                           pct_housekeeping_KO=round(100 * g.kos.map(lambda s: bool(s & set(HK_KO))).mean(), 1),
                           pct_in_PUL=round(100 * g.in_PUL.mean(), 1),
                           pct_near_sugar_transporter=round(100 * g.near_sugar_tr.mean(), 1),
                           pct_near_peptide_transporter=round(100 * g.near_pep_tr.mean(), 1),
                           pct_T9SS_CTD=round(100 * g.T9SS_CTD.mean(), 1)))
    pd.DataFrame(fq).sort_values(["database", "n_genes"], ascending=[True, False]) \
        .to_csv(f"{OUTD}/substrate_screen_family_specificity_QC.csv", index=False)

    # per-gene output
    out = genes.copy()
    out["families"] = out.families.map(lambda s: ";".join(sorted(s)))
    out["substrates"] = out.assignment.map(lambda a: ";".join(f"{s}:{r}" for s, r in a))
    out["role"] = np.where(out.housekeeping_reason != "", "housekeeping",
                           np.where(out.substrates == "", "unassigned",
                                    np.where(out.substrates.str.contains("substrate-specific"), "substrate-specific", "broad-specificity")))
    out.drop(columns=["assignment", "kos", "pfn"]).to_csv(f"{OUTD}/substrate_screen_genes.csv", index=False)
    print(f"  {len(out)} genes: " + ", ".join(f"{k} {v}" for k, v in out.role.value_counts().items()))

    # calls
    cat, upt = genome_pathways(gc)
    ex = genes[["MAG", "assignment", "extracellular", "near_transporter", "in_PUL", "T9SS_CTD"]].explode("assignment").dropna(subset=["assignment"])
    ex["sub"] = ex.assignment.map(lambda a: a[0])
    ex["role"] = ex.assignment.map(lambda a: a[1])
    agg = ex.groupby(["MAG", "sub", "role"]).agg(n=("extracellular", "size"), n_x=("extracellular", "sum"),
                                                 n_t=("near_transporter", "sum"),
                                                 n_PUL=("in_PUL", "sum"), n_CTD=("T9SS_CTD", "sum"))
    rows = []
    for mag in mags:
        for s in SKEYS:
            def g(role, col):
                return int(agg[col].get((mag, s, role), 0))
            spec, spec_x, spec_t = g("substrate-specific", "n"), g("substrate-specific", "n_x"), g("substrate-specific", "n_t")
            broad, broad_x = g("broad-specificity", "n"), g("broad-specificity", "n_x")
            c, u = cat[(mag, s)], upt[(mag, s)]
            if s in CATAB or s in UPTAKE:
                support_ev = bool(c or u or spec_t)
            else:            # no substrate-specific pathway to check
                support_ev = bool(spec_t or spec >= 2)
            if spec_x and support_ev:
                call = "High"
            elif spec_x or (spec and support_ev):
                call = "Medium"
            elif spec or (broad_x and (c or u)):
                call = "Low"
            else:
                call = "No"
            if s in CAP and CALLS.index(call) < CALLS.index(CAP[s]):
                call = CAP[s]
            rows.append(dict(MAG=mag, substrate=s, substrate_label=SLAB[s], source=SSRC[s],
                             call=call, specific_genes=spec, specific_extracellular=spec_x,
                             specific_near_transporter=spec_t,
                             specific_in_PUL=g("substrate-specific", "n_PUL"), specific_T9SS_CTD=g("substrate-specific", "n_CTD"),
                             broad_genes=broad, broad_extracellular=broad_x,
                             catabolism=c, uptake=u))
    long = pd.DataFrame(rows)
    tax = pd.read_csv(GUILDS).rename(columns={"user_genome": "MAG"})
    long = long.merge(tax[["MAG", "phylum", "family", "genus", "guild"]], on="MAG", how="left")
    long.to_csv(f"{OUTD}/substrate_screen_calls_long.csv", index=False)
    wide = long.pivot(index="MAG", columns="substrate", values="call")[SKEYS]
    wide.columns = [SLAB[s] for s in SKEYS]
    cnt = long.pivot(index="MAG", columns="substrate", values="specific_genes")[SKEYS]
    cnt.columns = [f"n_substrate_specific: {SLAB[s]}" for s in SKEYS]
    wide = tax.set_index("MAG")[["phylum", "family", "genus", "guild"]].join(wide, how="inner").join(cnt)
    wide.insert(4, "SusC-SusD_pairs", n_pul.reindex(wide.index).fillna(0).astype(int))
    wide.insert(5, "T9SS_CTD_proteins", gc2.groupby("MAG").pfn.agg(
        lambda s: sum(CTD_PF in x for x in s)).reindex(wide.index).fillna(0).astype(int))
    wide.to_csv(f"{OUTD}/substrate_screen_calls_per_MAG.csv")

    # guild summary
    long["grp"] = long.guild.map(group_guild)
    long.loc[long.family == "VadinHA17", "grp"] = "vadinHA17 (Bacteroidales)"
    long["ge_med"] = long.call.isin(["High", "Medium"])
    long["high"] = long.call.eq("High")
    gs = long.pivot_table(index="grp", columns="substrate", values="ge_med", aggfunc="mean")[SKEYS] * 100
    gh = long.pivot_table(index="grp", columns="substrate", values="high", aggfunc="mean")[SKEYS] * 100
    gs.insert(0, "n_MAGs", long.groupby("grp").MAG.nunique())
    gs = gs.loc[[g for g in GROUP_ORDER if g in gs.index]]
    gh = gh.loc[gs.index]
    gs.round(1).join(gh.round(1).add_prefix("High_")).to_csv(f"{OUTD}/substrate_screen_guild_summary.csv")

    # vadinHA17 vs other fermenters
    ferm = long[long.guild.fillna("").str.match(r"^(Fermenter|Putative fermenter)")]
    v = ferm.family == "VadinHA17"
    fr = []
    for s in SKEYS:
        x = ferm[ferm.substrate == s]
        vv, oo = x[x.family == "VadinHA17"], x[x.family != "VadinHA17"]
        a, b = vv.ge_med.sum(), len(vv) - vv.ge_med.sum()
        c, d = oo.ge_med.sum(), len(oo) - oo.ge_med.sum()
        orr, p = fisher_exact([[a, b], [c, d]])
        ah, ch = (vv.call == "High").sum(), (oo.call == "High").sum()
        orh, ph = fisher_exact([[ah, len(vv) - ah], [ch, len(oo) - ch]])
        fr.append(dict(substrate=SLAB[s], vadinHA17_ge_Medium=f"{a}/{len(vv)}",
                       other_fermenters_ge_Medium=f"{c}/{len(oo)}",
                       vadin_pct=round(100 * a / len(vv), 1), other_pct=round(100 * c / len(oo), 1),
                       odds_ratio=orr, p=p,
                       vadinHA17_High=f"{ah}/{len(vv)}", other_fermenters_High=f"{ch}/{len(oo)}",
                       odds_ratio_High=orh, p_High=ph,
                       vadin_median_specific_genes=vv.specific_genes.median(),
                       other_median_specific_genes=oo.specific_genes.median()))
    fr = pd.DataFrame(fr)
    fr["q_BH"] = bh(fr.p.values)
    fr["q_BH_High"] = bh(fr.p_High.values)
    fr.to_csv(f"{OUTD}/substrate_screen_vadinHA17_vs_fermenters.csv", index=False)
    print(f"\nvadinHA17 ({v.groupby(ferm.MAG).first().sum()} MAGs) vs other fermenters, >= Medium:")
    print(fr[["substrate", "vadinHA17_ge_Medium", "other_fermenters_ge_Medium", "q_BH",
              "vadinHA17_High", "other_fermenters_High", "q_BH_High"]].to_string(index=False))

    print("\nCalls across all screened MAGs:")
    print(long.pivot_table(index="substrate_label", columns="call", values="MAG", aggfunc="count")
          .reindex([SLAB[s] for s in SKEYS])[CALLS].fillna(0).astype(int).to_string())

    plot_vadin(long, n_pul, gc2)
    plot_guilds(gs, gh)


GROUP_ORDER = ["vadinHA17 (Bacteroidales)", "Fermenter – other Bacteroidales", "Fermenter – Anaerolineae",
               "Fermenter – other lineages", "Putative fermenter – archaea", "Putative fermenter – Dehalococcoidia",
               "Putative fermenter – other / DPANN / CPR", "Syntroph / secondary fermenter", "Sulfate reducer / S disproportionator",
               "Methanogen", "CH4 / C1 oxidizer", "S oxidizer / denitrifier", "Fe cycling", "Other heterotroph"]


def group_guild(g):
    g = str(g)
    if g.startswith("Fermenter – Bacteroidales"):
        return "Fermenter – other Bacteroidales"
    if g.startswith("Fermenter – Anaerolineae"):
        return "Fermenter – Anaerolineae"
    if g.startswith("Fermenter"):
        return "Fermenter – other lineages"
    if g.startswith("Putative fermenter/organic-C degrader – archaea"):
        return "Putative fermenter – archaea"
    if "Dehalococcoidia" in g:
        return "Putative fermenter – Dehalococcoidia"
    if g.startswith("Putative"):
        return "Putative fermenter – other / DPANN / CPR"
    if g.startswith("Syntroph"):
        return "Syntroph / secondary fermenter"
    if g.startswith("Sulfate") or g.startswith("Sulfur dispro"):
        return "Sulfate reducer / S disproportionator"
    if g.startswith("Methanogen"):
        return "Methanogen"
    if "methan" in g.lower() or "methylotroph" in g.lower():
        return "CH4 / C1 oxidizer"
    if g.startswith("S oxidizer") or g.startswith("Denitrifier"):
        return "S oxidizer / denitrifier"
    if g.startswith("Fe"):
        return "Fe cycling"
    return "Other heterotroph"


def bh(p):
    p = np.asarray(p, float)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


# ---------------------------------------------------------------- plots
def src_headers(ax, xpos, y, w):
    for src in ["Plant", "Plant or microbial", "Microbial"]:
        xs = [xpos[s] for s in SKEYS if SSRC[s] == src]
        ax.plot([min(xs), max(xs) + w], [y, y], color="#4a4f57", lw=1)
        ax.text((min(xs) + max(xs) + w) / 2, y - 0.15, src, ha="center", va="bottom", fontsize=8.5, color="#333")


def plot_vadin(long, n_pul, gc2):
    v = long[long.family == "VadinHA17"].copy()
    order = (v[["MAG", "genus"]].drop_duplicates()
             .assign(g=lambda d: d.genus.map({g: i for i, g in enumerate(GENUS_COLORS)}))
             .sort_values(["g", "MAG"]).MAG.tolist())
    ctd = gc2[gc2.MAG.isin(order)].groupby("MAG").pfn.agg(lambda s: sum(CTD_PF in x for x in s))
    H = len(order)
    xpos, x = {}, 2.4
    for i, s in enumerate(SKEYS):
        if i and SSRC[s] != SSRC[SKEYS[i - 1]]:
            x += 0.35
        xpos[s] = x
        x += 1
    fig, ax = plt.subplots(figsize=(12.5, 0.36 * H + 3.2))
    for i, mag in enumerate(order):
        ax.text(0.55, i + 0.43, f"{int(n_pul.get(mag, 0))}", ha="center", va="center", fontsize=7, color="#333")
        ax.text(1.55, i + 0.43, f"{int(ctd.get(mag, 0))}", ha="center", va="center", fontsize=7, color="#333")
        for s in SKEYS:
            r = v[(v.MAG == mag) & (v.substrate == s)].iloc[0]
            fc, tc = CALL_STYLE[r.call]
            ax.add_patch(Rectangle((xpos[s], i), 0.9, 0.86, facecolor=fc, edgecolor="#d0d4da", lw=0.5))
            if r.specific_genes:
                ax.text(xpos[s] + 0.45, i + 0.43, str(r.specific_genes), ha="center", va="center",
                        fontsize=6.5, color=tc, fontweight="bold" if r.call == "High" else "normal")
    ax.set_yticks([i + 0.43 for i in range(H)])
    ax.set_yticklabels(order, fontsize=7.5)
    gen = v.drop_duplicates("MAG").set_index("MAG").genus
    for t, mag in zip(ax.get_yticklabels(), order):
        t.set_color(GENUS_COLORS.get(gen[mag], "#333"))
    for s in SKEYS:
        ax.text(xpos[s] + 0.1, -0.25, SLAB[s], rotation=40, ha="left", va="bottom", fontsize=7.5,
                color="#333", rotation_mode="anchor")
    ax.text(0.55, -0.25, "SusC/D\nloci", ha="center", va="bottom", fontsize=7, color="#333")
    ax.text(1.55, -0.25, "T9SS\nCTD", ha="center", va="bottom", fontsize=7, color="#333")
    src_headers(ax, xpos, -3.3, 0.9)
    ax.set_xlim(0, x + 0.2)
    ax.set_ylim(H + 0.2, -3.9)
    ax.set_xticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    h1 = [Patch(facecolor=CALL_STYLE[c][0], edgecolor="#d0d4da", label=c) for c in CALLS]
    h2 = [Patch(facecolor="none", edgecolor="none", label=f"{g}") for g in GENUS_COLORS]
    l1 = ax.legend(handles=h1, title="Degradation capacity", loc="upper left", bbox_to_anchor=(1.0, 1.0),
                   fontsize=7.5, title_fontsize=8, frameon=False)
    ax.add_artist(l1)
    l2 = ax.legend(handles=h2, title="Genus", loc="upper left", bbox_to_anchor=(1.0, 0.62),
                   fontsize=7.5, title_fontsize=8, frameon=False, handlelength=0)
    for t, g in zip(l2.get_texts(), GENUS_COLORS):
        t.set_color(GENUS_COLORS[g])
    ax.set_title("vadinHA17 fermentation substrates: CAZy (dbCAN2) and peptidase (MEROPS + Pfam) genes, "
                 "checked for housekeeping KOs,\nPUL/transporter context and T9SS secretion "
                 "(numbers = substrate-specific genes)", fontsize=9, loc="left", pad=6)
    fig.tight_layout()
    for ext in ["png", "svg"]:
        fig.savefig(f"{OUTD}/substrate_screen_vadinHA17_heatmap.{ext}", dpi=300, bbox_inches="tight",
                    bbox_extra_artists=[l1, l2])
    plt.close(fig)


def plot_guilds(gs, gh):
    rows = gs.index.tolist()
    xpos, x = {}, 0.0
    for i, s in enumerate(SKEYS):
        if i and SSRC[s] != SSRC[SKEYS[i - 1]]:
            x += 0.35
        xpos[s] = x
        x += 1
    cmap = plt.get_cmap("Blues")
    fig, ax = plt.subplots(figsize=(12, 0.4 * len(rows) + 3.2))
    for i, gname in enumerate(rows):
        for s in SKEYS:
            val = gs.loc[gname, s]
            fc = cmap(0.08 + 0.85 * val / 100)
            ax.add_patch(Rectangle((xpos[s], i), 0.92, 0.88, facecolor=fc, edgecolor="#ffffff", lw=1))
            tc = "#ffffff" if val > 55 else "#333"
            ax.text(xpos[s] + 0.46, i + 0.36, f"{val:.0f}", ha="center", va="center", fontsize=6.8, color=tc)
            ax.text(xpos[s] + 0.46, i + 0.70, f"({gh.loc[gname, s]:.0f})", ha="center", va="center",
                    fontsize=5.2, color=tc)
    ax.set_yticks([i + 0.44 for i in range(len(rows))])
    ax.set_yticklabels([f"{r} (n = {int(gs.loc[r, 'n_MAGs'])})" for r in rows], fontsize=7.8)
    ax.get_yticklabels()[0].set_fontweight("bold")
    for s in SKEYS:
        ax.text(xpos[s] + 0.1, -0.25, SLAB[s], rotation=40, ha="left", va="bottom", fontsize=7.5,
                color="#333", rotation_mode="anchor")
    src_headers(ax, xpos, -3.3, 0.92)
    ax.set_xlim(-0.1, x + 0.1)
    ax.set_ylim(len(rows) + 0.1, -3.9)
    ax.set_xticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.tick_params(length=0)
    ax.set_title("% of MAGs in each taxonomic guild with High or Medium degradation capacity; "
                 "(% High) below\nMAGs with anvi'o redundancy < 12 %", fontsize=9, loc="left", pad=6)
    fig.tight_layout()
    for ext in ["png", "svg"]:
        fig.savefig(f"{OUTD}/substrate_screen_guild_heatmap.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
```

</details>
