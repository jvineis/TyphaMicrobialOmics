# Sulfate reducer screening from KOfam and Pfam annotations

Metagenome-assembled genomes (MAGs) from Typha marsh sediments were screened for the dissimilatory sulfite reductase (Dsr) pathway with `sulfate_reducer_screen_KO_Pfam.py`. The same Dsr genes run sulfate reduction forward and sulfur oxidation in reverse. The screen therefore calls the **direction** of the pathway in each MAG: reductive sulfate reducers (SRB) versus reverse-Dsr sulfur oxidizers. Each call rests on KOfam and Pfam annotations of the same genes, and the screen reports how well those annotations support it.

**Files in this folder**

| File | Contents |
|---|---|
| [`sulfate_reducer_screen_KO_Pfam.py`](sulfate_reducer_screen_KO_Pfam.py) | the screening script (also reproduced below) |
| [`sulfate_reducer_screen_KO_Pfam_classification.csv`](sulfate_reducer_screen_KO_Pfam_classification.csv) | one row per MAG carrying *dsrA*/*dsrB*: Dsr direction, confidence, gene counts, flags |
| [`sulfate_reducer_screen_all_MAGs.csv`](sulfate_reducer_screen_all_MAGs.csv) | every screened MAG with its call ("No dsrAB" for most) |
| [`sulfate_reducer_screen_KO_Pfam_map.csv`](sulfate_reducer_screen_KO_Pfam_map.csv) | expected and diagnostic Pfam domains for every marker KO |
| [`sulfate_reducer_screen_evidence_heatmap.png`](sulfate_reducer_screen_evidence_heatmap.png) / [`.svg`](sulfate_reducer_screen_evidence_heatmap.svg) | the figure below |

## Input data

- **Taxonomy:** GTDB-Tk bacterial and archaeal classifications (`gtdbtk.bac120.summary.tsv`, `gtdbtk.ar53.summary.tsv`). Taxonomy is used for labels only, not for the calls.
- **Gene annotations:** anvi'o per-MAG gene-call tables (`bin_by_bin/<MAG>/*-gene_calls.txt`). Each gene carries KOfam (KEGG Ortholog) and Pfam assignments, its contig and its start position.
- **MAG quality:** anvi'o completion and redundancy (`bins_summary.txt`).

## Screening rules

### 1. Candidate MAGs

All 402 MAGs are screened. A MAG is a candidate when it carries dissimilatory sulfite reductase *dsrA* (K11180) or *dsrB* (K11181). Unlike the methanogen screen, no taxonomic filter is applied.

### 2. Expected Pfam domains for each KO

Expected domains are derived from the data rather than set by hand. Across the genes of all 402 MAGs:
- A Pfam is **expected** for a KO when it is found on at least 50% of the genes assigned that KO.
- A Pfam is **diagnostic** of a KO when at least 90% of the genes carrying that Pfam are also assigned that KO.

### 3. Evidence for each marker gene

For each MAG and marker gene, the evidence is recorded on the same gene:

| Evidence | Meaning |
|---|---|
| KO+Pfam | the KO and one of its expected Pfams on the same gene |
| KO (no Pfam) | the KO is present; the KO has no consistent Pfam to check against (*dsrJ*) |
| Pfam (no KO) | a marker defined by a Pfam alone: *dsrD* (PF08679), which has no KOfam model |
| KO only | the KO is present, but none of its expected Pfams |
| Pfam only | no KO, but a diagnostic Pfam of that KO on a gene with no KO assignment. For *dsrE*/*dsrF*/*dsrH*: a DsrE/F-like (PF02635, PF13686) or DsrH-like (PF04077) domain on a KO-less gene next to *dsrAB* |
| absent | none of the above |

### 4. Neighbourhood markers

KOfam gives the sulfur-oxidation genes *dsrE*, *dsrF* and *dsrH* the same KOs as the tRNA sulfur-relay genes *tusD*, *tusC* and *tusB* (K07235, K07236, K07237), and *dsrC* the same KO as *tusE* (K11179). Most bacteria carry the *tus* genes, so these KOs count **only when the gene lies within 10 genes of *dsrA* or *dsrB* on the same contig**. *dsrC* is also counted anywhere when it is annotated as K23077 (dissimilatory sulfite reductase related protein).

### 5. Marker genes

| Block | Gene | KO / Pfam | Counted | Main expected Pfam (same gene) | MAGs with KO (of 402) |
|---|---|---|---|---|---|
| Sulfate activation | *sat* | K00958 | anywhere | PF01747 ATP-sulfurylase | 115 |
| APS reductase | *aprA* | K00394 | anywhere | PF00890 FAD binding domain | 64 |
| APS reductase | *aprB* | K00395 | anywhere | PF12838 4Fe-4S dicluster domain | 63 |
| Qmo complex | *qmoA* | K16885 | anywhere | PF00890 FAD binding domain | 53 |
| Qmo complex | *qmoB* | K16886 | anywhere | PF13187 4Fe-4S dicluster domain | 57 |
| Qmo complex | *qmoC* | K16887 | anywhere | PF13183 4Fe-4S dicluster domain | 112 |
| Dsr core | *dsrA* | K11180 | anywhere | PF01077 Nitrite and sulphite reductase 4Fe-4S domain | 62 |
| Dsr core | *dsrB* | K11181 | anywhere | PF03460 Nitrite/Sulfite reductase ferredoxin-like half domain | 60 |
| Dsr core | *dsrC* | K11179 | next to dsrAB only | PF04358 DsrC like protein | 72 |
| Dsr core | *dsrC* | K23077 | anywhere | PF04358 DsrC like protein | 76 |
| DsrMKJOP complex | *dsrM* | K27187 | anywhere | PF02665 Nitrate reductase gamma subunit | 70 |
| DsrMKJOP complex | *dsrK* | K27188 | anywhere | PF13183 4Fe-4S dicluster domain | 68 |
| DsrMKJOP complex | *dsrJ* | K27189 | anywhere | none consistent | 64 |
| DsrMKJOP complex | *dsrO* | K27190 | anywhere | PF13247 4Fe-4S dicluster domain | 62 |
| DsrMKJOP complex | *dsrP* | K27191 | anywhere | PF03916 Polysulphide reductase, NrfD | 67 |
| Reductive marker | *dsrD* | Pfam PF08679 (no KOfam model) | anywhere | PF08679 DsrD | 22 |
| Oxidative markers | *dsrL* | K27196 | anywhere | PF14691 Dihydroprymidine dehydrogenase domain II, 4Fe-4S cluster | 16 |
| Oxidative markers | *dsrE* | K07235 | next to dsrAB only | PF02635 DsrE/DsrF-like family | 22 |
| Oxidative markers | *dsrF* | K07236 | next to dsrAB only | PF02635 DsrE/DsrF-like family | 36 |
| Oxidative markers | *dsrH* | K07237 | next to dsrAB only | PF04077 DsrH like protein | 34 |

All KO names were checked against the KOfam column of the gene-call tables.

### 6. Direction rules

Each rule is evaluated twice:
- **any evidence:** KO+Pfam, KO (no Pfam), Pfam (no KO), KO only and Pfam only all count;
- **concordant:** only KO+Pfam, KO (no Pfam) and Pfam (no KO) count.

**Oxidative evidence** is *dsrL* (K27196), or ≥ 2 of *dsrE*, *dsrF*, *dsrH* next to *dsrAB*. The **reductive marker** is *dsrD* (PF08679).

| Dsr direction | Rule |
|---|---|
| **Oxidative (rDsr)** | oxidative evidence and no *dsrD*. Qmo is not used, because sulfur oxidizers also carry Qmo-like genes. |
| **Reductive (DsrD)** | *dsrD* and no oxidative evidence |
| **Reductive (Qmo, no DsrD)** | ≥ 2 of *qmoABC*, no *dsrD* and no oxidative evidence. DsrD is short and divergent, and Pfam can miss it. |
| **Ambiguous direction** | *dsrD* and oxidative evidence together (no MAG) |
| **Direction unresolved** | *dsrA*/*dsrB* but no directional marker |

The call uses the any-evidence tier. *sat*, *aprAB*, *dsrC* and *dsrMKJOP* are needed in both directions. They are reported as pathway completeness, not used for direction.

### 7. Confidence

| Confidence | Criteria |
|---|---|
| High | the call holds with concordant genes alone **and** the core is complete and concordant: *sat*, *aprA*, *aprB*, *dsrA* and *dsrB* for reductive calls; *dsrA* and *dsrB* for oxidative calls (some sulfur oxidizers use other routes for sulfite oxidation) |
| Medium | the call needs KO-only or Pfam-only genes, **or** the core is incomplete. Also used for a Reductive (Qmo, no DsrD) call with a complete core, because that call rests on a missing gene. |
| Low | Reductive (Qmo, no DsrD) with an incomplete core; Ambiguous; Direction unresolved |

## Results

64 of 402 MAGs carry *dsrA* or *dsrB*.

| Dsr direction | High | Medium | Low | Total |
|---|---|---|---|---|
| Reductive (DsrD) | 11 | 11 | 0 | 22 |
| Reductive (Qmo, no DsrD) | 0 | 12 | 5 | 17 |
| Oxidative (rDsr) | 16 | 1 | 0 | 17 |
| Direction unresolved | 0 | 0 | 8 | 8 |

**By phylum**

| Phylum (GTDB) | Reductive (DsrD) | Reductive (Qmo, no DsrD) | Oxidative (rDsr) | Direction unresolved |
|---|---|---|---|---|
| Acidobacteriota |  | 5 |  | 1 |
| Bacteroidota_A |  | 6 |  | 1 |
| Chloroflexota | 1 |  |  |  |
| Desulfobacterota | 17 | 4 |  | 3 |
| Desulfobacterota_I | 1 |  |  |  |
| Myxococcota |  | 1 |  | 1 |
| Nitrospirota | 3 |  |  | 1 |
| Pseudomonadota |  |  | 17 | 1 |
| Zixibacteria |  | 1 |  |  |

![Dsr pathway genes by KOfam and Pfam evidence, with Dsr direction and confidence](sulfate_reducer_screen_evidence_heatmap.png)

**Figure.** Dsr pathway genes in each MAG carrying *dsrA* or *dsrB*, grouped by function. Cell color gives the evidence on the same gene: KO+Pfam, KO with no Pfam to check, Pfam-defined marker (*dsrD*), KO only, Pfam only, or absent. Genes marked * are counted only within 10 genes of *dsrA*/*dsrB*. Row labels give the lowest GTDB rank (f = family) and are colored by the Dsr direction call; the confidence of each call is shown on the right. Dashed lines separate the direction groups.

| MAG | Lowest GTDB taxon | Class | Completion (%) | Redundancy (%) | Dsr direction | Confidence | sat | aprAB | qmoABC | dsrAB | dsrMKJOP | dsrD | dsrL | dsrEFH next to dsrAB | Flags |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Sep22_5cm_Bin_23 | *UBA877* | Anaerolineae | 95.8 | 1.4 | Reductive (DsrD) | Medium | – | 0/2 | 1/3 | 2/2 | 0/5 | + | – | 0/3 | no aprAB: may reduce sulfite or organosulfonates, not sulfate; no sat |
| 3300085507_s17 | *B25-G16 (f)* | DSM-4660 | 88.7 | 8.5 | Reductive (DsrD) | Medium | – | 0/2 | 2/3 | 2/2 | 5/5 | + | – | 0/3 | no aprAB: may reduce sulfite or organosulfonates, not sulfate; no sat |
| 3300085554_s10 | *B46-G9* | DSM-4660 | 70.4 | 2.8 | Reductive (DsrD) | High | + | 2/2 | 2/3 | 2/2 | 3/5 | + | – | 0/3 |  |
| 3300087037_s23 | *HGW-15 (f)* | DSM-4660 | 74.6 | 5.6 | Reductive (DsrD) | Medium | + | 0/2 | 1/3 | 2/2 | 0/5 | + | – | 0/3 | no aprAB: may reduce sulfite or organosulfonates, not sulfate |
| Jun23_30cm_Bin_44 | *JADFWK01* | DSM-4660 | 80.3 | 2.8 | Reductive (DsrD) | Medium | – | 0/2 | 0/3 | 2/2 | 5/5 | + | – | 0/3 | no aprAB: may reduce sulfite or organosulfonates, not sulfate; no sat |
| Sep22_20cm_Bin_18 | *JAFGDM01* | DSM-4660 | 80.3 | 1.4 | Reductive (DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 | KO-only: aprB |
| Sep22_20cm_Bin_44 | *JAFGDM01* | DSM-4660 | 90.1 | 1.4 | Reductive (DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 | KO-only: aprB |
| Sep24_5cm_Bin_30 | *JAFGDM01* | DSM-4660 | 90.1 | 2.8 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| Sep22_10cm_Bin_16 | *B30-G6 (f)* | Desulfobacteria | 91.5 | 2.8 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| Sep24_20cm_Bin_71 | *DAOUZN01* | Desulfobacteria | 93.0 | 7.0 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| 3300085504_s26 | *S5133MH16* | Desulfobacteria | 80.3 | 4.2 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| 3300085582_s59 | *S5133MH16* | Desulfobacteria | 70.4 | 7.0 | Reductive (DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 | KO-only: aprA |
| 3300085555_s1 | *UBA11574* | Desulfobacteria | 91.5 | 2.8 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| Desulfobacterota_002 | *Desulfomonilaceae (f)* | Desulfomonilia | 83.1 | 1.4 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| Jul25_TRAP_BET_A6_Bin_9_fix | *Halodesulfovibrio* | Desulfovibrionia | 94.4 | 2.8 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| Jun23_20_cm_Bin_74 | *UBA3076* | Dissulfuribacteria | 91.5 | 5.6 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| 3300085558_s105 | *RBG-13-43-22* | RBG-13-43-22 | 52.1 | 1.4 | Reductive (DsrD) | Medium | – | 0/2 | 2/3 | 2/2 | 5/5 | + | – | 0/3 | no aprAB: may reduce sulfite or organosulfonates, not sulfate; no sat; KO-only: qmoA |
| 3300085558_s12 | *RBG-13-43-22 (f)* | RBG-13-43-22 | 80.3 | 1.4 | Reductive (DsrD) | High | + | 2/2 | 2/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| Sep24_10cm_Bin_44 | *UBA5619* | Syntrophia | 83.1 | 1.4 | Reductive (DsrD) | Medium | – | 0/2 | 0/3 | 2/2 | 0/5 | + | – | 0/3 | no aprAB: may reduce sulfite or organosulfonates, not sulfate; no sat |
| Jun23_10_cm_Bin_41 | *DASPRG01* | Thermodesulfovibrionia | 85.9 | 1.4 | Reductive (DsrD) | Medium | + | 2/2 | 3/3 | 1/2 | 5/5 | + | – | 0/3 | only one of dsrA/dsrB |
| Sep22_30cm_Bin_23 | *JACAEY01* | Thermodesulfovibrionia | 88.7 | 2.8 | Reductive (DsrD) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 |  |
| Jun23_20_cm_Bin_30_1 | *RBG-13-39-12* | Thermodesulfovibrionia | 84.5 | 5.6 | Reductive (DsrD) | Medium | – | 0/2 | 3/3 | 2/2 | 5/5 | + | – | 0/3 | no aprAB: may reduce sulfite or organosulfonates, not sulfate; no sat |
| Jun23_10_cm_Bin_35 | *4484-190-2* | DSM-4660 | 63.4 | 2.8 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 0/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| 3300085506_s58 | *0-14-0-80-60-11* | Desulfobaccia | 71.8 | 2.8 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| 3300085512_s77 | *JBGSLA01* | Desulfobaccia | 87.3 | 11.3 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| 3300087037_s106 | *S5133MH16* | Desulfobacteria | 54.9 | 1.4 | Reductive (Qmo, no DsrD) | Low | + | 2/2 | 3/3 | 1/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD; only one of dsrA/dsrB; KO-only: aprA |
| Sep22_5cm_Bin_18 | *DATFVA01* | Ignavibacteria | 98.6 | 5.6 | Reductive (Qmo, no DsrD) | Low | + | 0/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | no aprAB: may reduce sulfite or organosulfonates, not sulfate; reductive inferred from Qmo and missing dsrD |
| 3300085558_s37 | *IGN2* | Ignavibacteria | 77.5 | 4.2 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| Sep22_10cm_Bin_1 | *IGN3* | Ignavibacteria | 97.2 | 5.6 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| 3300085502_s27 | *Ignavibacteriaceae (f)* | Ignavibacteria | 78.9 | 23.9 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 2/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| Jun23_30cm_Bin_5 | *Ignavibacteriaceae (f)* | Ignavibacteria | 98.6 | 2.8 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| 3300085512_s13 | *JAKAGZ01* | Ignavibacteria | 78.9 | 2.8 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD; KO-only: qmoA |
| 3300085776_s14 | *PGXB01 (f)* | MSB-5A5 | 93.0 | 2.8 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| 3300085582_s65 | *JAFGBI01* | Polyangia | 77.5 | 5.6 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 2/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| 3300085502_s8 | *PALSA-270* | Terriglobia | 64.8 | 2.8 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 2/3 | 2/2 | 3/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| Sep22_5cm_Bin_16 | *JBFMCD01* | Thermoanaerobaculia | 81.7 | 2.8 | Reductive (Qmo, no DsrD) | Low | – | 2/2 | 3/3 | 2/2 | 0/5 | – | – | 0/3 | no sat; reductive inferred from Qmo and missing dsrD |
| Sep24_5cm_Bin_10 | *RBG-13-68-16* | Thermoanaerobaculia | 90.1 | 2.8 | Reductive (Qmo, no DsrD) | Low | + | 2/2 | 3/3 | 1/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD; only one of dsrA/dsrB |
| 3300085512_s44 | *DSQY01 (f)* | UBA4820 | 90.1 | 1.4 | Reductive (Qmo, no DsrD) | Low | – | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | no sat; reductive inferred from Qmo and missing dsrD |
| 3300085508_s46 | *JAHECP01* | Vicinamibacteria | 85.9 | 5.6 | Reductive (Qmo, no DsrD) | Medium | + | 2/2 | 3/3 | 2/2 | 5/5 | – | – | 0/3 | reductive inferred from Qmo and missing dsrD |
| 3300085559_s24 | *Rhodoblastus* | Alphaproteobacteria | 94.4 | 5.6 | Oxidative (rDsr) | High | + | 2/2 | 0/3 | 2/2 | 4/5 | – | + | 3/3 |  |
| Sep22_20cm_Bin_49_1 | *Rhodoplanes* | Alphaproteobacteria | 76.1 | 5.6 | Oxidative (rDsr) | High | + | 1/2 | 3/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| 3300085502_s11 | *2-12-FULL-64-23* | Gammaproteobacteria | 90.1 | 7.0 | Oxidative (rDsr) | High | + | 2/2 | 2/3 | 2/2 | 1/5 | – | + | 0/3 |  |
| Sep22_5cm_Bin_15 | *2-12-FULL-64-23* | Gammaproteobacteria | 94.4 | 2.8 | Oxidative (rDsr) | High | + | 2/2 | 2/3 | 2/2 | 3/5 | – | + | 3/3 |  |
| 3300085554_s0 | *Gallionella* | Gammaproteobacteria | 95.8 | 4.2 | Oxidative (rDsr) | High | + | 2/2 | 0/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| 3300087914_s54 | *Gallionella* | Gammaproteobacteria | 88.7 | 4.2 | Oxidative (rDsr) | High | + | 0/2 | 0/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| Jul24_30cm_Bin_3 | *Gallionella* | Gammaproteobacteria | 81.7 | 1.4 | Oxidative (rDsr) | High | + | 2/2 | 0/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| Jun23_20_cm_Bin_26 | *Gallionella* | Gammaproteobacteria | 57.7 | 1.4 | Oxidative (rDsr) | High | – | 0/2 | 0/3 | 2/2 | 4/5 | – | + | 3/3 |  |
| Pseudomonadota_002 | *JAABRB01* | Gammaproteobacteria | 87.3 | 7.0 | Oxidative (rDsr) | High | – | 0/2 | 0/3 | 2/2 | 2/5 | – | – | 3/3 |  |
| Pseudomonadota_005 | *JARRNE01* | Gammaproteobacteria | 90.1 | 8.5 | Oxidative (rDsr) | High | + | 2/2 | 3/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| 3300085512_s97 | *Parasulfuritortus* | Gammaproteobacteria | 31.0 | 0.0 | Oxidative (rDsr) | High | + | 2/2 | 1/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| Sep22_5cm_Bin_20 | *SZUA-152 (f)* | Gammaproteobacteria | 91.5 | 7.0 | Oxidative (rDsr) | High | + | 2/2 | 0/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| Jun23_30cm_Bin_7 | *Sulfuricaulis* | Gammaproteobacteria | 91.5 | 5.6 | Oxidative (rDsr) | High | + | 2/2 | 2/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| 3300085508_s132 | *Thiobacillus* | Gammaproteobacteria | 0.0 | 0.0 | Oxidative (rDsr) | Medium | – | 1/2 | 2/3 | 1/2 | 5/5 | – | + | 0/3 | only one of dsrA/dsrB; completion missing or 0 in bins_summary; KO-only: aprA |
| 3300085559_s42 | *Thiobacillus* | Gammaproteobacteria | 90.1 | 7.0 | Oxidative (rDsr) | High | + | 2/2 | 1/3 | 2/2 | 5/5 | – | – | 3/3 |  |
| Jun23_20_cm_Bin_10 | *Thiobacillus* | Gammaproteobacteria | 95.8 | 4.2 | Oxidative (rDsr) | High | + | 2/2 | 1/3 | 2/2 | 5/5 | – | + | 3/3 |  |
| 3300085582_s13 | *Thiogranum* | Gammaproteobacteria | 94.4 | 5.6 | Oxidative (rDsr) | High | + | 2/2 | 2/3 | 2/2 | 5/5 | – | + | 0/3 |  |
| Jul24_30cm_Bin_34 | *B25-G16* | DSM-4660 | 56.3 | 2.8 | Direction unresolved | Low | – | 0/2 | 0/3 | 2/2 | 5/5 | – | – | 0/3 |  |
| 3300085504_s25 | *JAFGIC01* | DSM-4660 | 52.1 | 5.6 | Direction unresolved | Low | – | 0/2 | 1/3 | 1/2 | 1/5 | – | – | 0/3 | only one of dsrA/dsrB |
| 3300085512_s143 | *JAFDCJ01* | Desulfobacteria | 54.9 | 1.4 | Direction unresolved | Low | – | 2/2 | 1/3 | 1/2 | 5/5 | – | – | 0/3 | only one of dsrA/dsrB |
| 3300085566_s18 | *RI-121* | Gammaproteobacteria | 73.2 | 2.8 | Direction unresolved | Low | + | 0/2 | 0/3 | 2/2 | 5/5 | – | – | 0/3 | Pfam-only: sat |
| 3300085512_s51 | *JAKASW01* | Kryptoniia | 70.4 | 2.8 | Direction unresolved | Low | + | 2/2 | 1/3 | 2/2 | 5/5 | – | – | 0/3 | Pfam-only: sat |
| Sep22_10cm_Bin_14 | *Fen-1118* | Polyangia | 77.5 | 2.8 | Direction unresolved | Low | + | 0/2 | 1/3 | 2/2 | 5/5 | – | – | 0/3 |  |
| 3300085558_s0 | *RBG-13-68-16* | Thermoanaerobaculia | 97.2 | 0.0 | Direction unresolved | Low | – | 0/2 | 0/3 | 2/2 | 5/5 | – | – | 0/3 |  |
| Jun23_30cm_Bin_1 | *JARRRD01* | Thermodesulfovibrionia | 66.2 | 2.8 | Direction unresolved | Low | + | 2/2 | 0/3 | 2/2 | 5/5 | – | – | 0/3 |  |

**Notes**
- KOfam and Pfam agree closely for these genes. Of 1216 MAG × gene cells, 7 are KO only (*aprA*, *aprB* or *qmoA*) and 2 are Pfam only (*sat*). No call changes when only concordant evidence is used.
- The DsrC-like Pfam (PF04358) is not used on its own: most genes that carry it are *tusE* (K11179), not *dsrC*.
- 8 reductive MAGs lack *aprAB* (flagged). These may reduce sulfite, thiosulfate or organosulfonates rather than sulfate, or the genes may be missing from an incomplete MAG.
- Most Reductive (Qmo, no DsrD) calls are outside the Desulfobacterota (Ignavibacteria, Acidobacteriota, Zixibacteria, Myxococcota). Reductive-type *dsrAB* has been reported in several phyla outside the Desulfobacterota, including Acidobacteriota (Anantharaman et al. 2018; Hausmann et al. 2018), but here the direction is inferred from Qmo and a missing *dsrD*. A *dsrAB* phylogeny with reference sequences (Müller et al. 2015) is the stronger test of direction for these MAGs.
- All oxidative calls are Pseudomonadota (*Gallionella*, *Thiobacillus*, *Sulfuricaulis*, *Rhodoblastus* and relatives), consistent with known reverse-Dsr sulfur oxidizers.
- One MAG (Thiobacillus 3300085508_s132) has a completion of 0 in `bins_summary.txt`; its completeness is unknown.

**References**
- Anantharaman K, et al. (2018) Expanded diversity of microbial groups that shape the dissimilatory sulfur cycle. *ISME J* 12:1715–1728.
- Hausmann B, et al. (2018) Peatland Acidobacteria with a dissimilatory sulfur metabolism. *ISME J* 12:1729–1742.
- Müller AL, et al. (2015) Phylogenetic and environmental diversity of DsrAB-type dissimilatory (bi)sulfite reductases. *ISME J* 9:1152–1165.

## Running the script

Requirements: Python 3 with `pandas` and `matplotlib`. The script expects to sit in a folder (e.g. `ANVIO-METABOLISM/`) whose parent holds `GTDBtk-OUT/`, `bins_summary.txt` and `bin_by_bin/`; edit `AM`/`D` near the top if your layout differs. Then run:

```bash
python3 sulfate_reducer_screen_KO_Pfam.py
```

Outputs are written to `SULFATE-REDUCER-SCREEN-KO-PFAM/` next to the script. The run takes about 30 s for 402 MAGs.

## Script

<details>
<summary><code>sulfate_reducer_screen_KO_Pfam.py</code> (click to expand)</summary>

```python
#!/usr/bin/env python3
"""
Sulfate reducer screen: direction of the Dsr pathway (reductive sulfate reducers vs reverse-Dsr
sulfur oxidizers) from KOfam + Pfam annotations of anvi'o MAGs.

Inputs
  ../GTDBtk-OUT/classify/gtdbtk.bac120.summary.tsv    bacterial taxonomy (GTDB-Tk)
  ../GTDBtk-OUT/classify/gtdbtk.ar53.summary.tsv      archaeal taxonomy (GTDB-Tk)
  ../bins_summary.txt                                  MAG name -> bin_by_bin folder, completion
  ../bin_by_bin/<folder>/*gene_calls.txt               per-gene KOfam and Pfam annotations

Steps
  1. All MAGs are screened. Candidates are MAGs with dsrA or dsrB (K11180 / K11181).
  2. Expected Pfams per KO, derived from the data: Pfams on >= 50 % of all genes (all MAGs)
     that carry the KO. A Pfam is "diagnostic" of a KO when >= 90 % of the genes that carry
     the Pfam also carry that KO.
  3. Evidence per MAG and marker gene (on the same gene):
        KO+Pfam       the KO and one of its expected Pfams
        KO (no Pfam)  the KO, which has no consistent Pfam to check against
        Pfam (no KO)  marker defined by a Pfam only (dsrD, PF08679; KOfam has no DsrD model)
        KO only       the KO, but none of its expected Pfams
        Pfam only     no KO, but a diagnostic Pfam of that KO on an otherwise KO-less gene;
                      for the neighbourhood markers (dsrEFH) the DsrE/F (PF02635, PF13686) or
                      DsrH (PF04077) Pfam on a KO-less gene next to dsrAB
        absent
  4. Neighbourhood markers. dsrE/F/H (K07235/K07236/K07237) and dsrC as K11179 are the same
     KOs as the tRNA sulfur-relay genes tusD/C/B and tusE, which most bacteria carry. They count
     only when they lie within 10 genes of dsrA or dsrB on the same contig. dsrC as K23077
     ("dissimilatory sulfite reductase related protein") counts anywhere.
  5. Direction call, evaluated twice:
        any evidence : KO+Pfam, KO (no Pfam), Pfam (no KO), KO only, Pfam only count
        concordant   : KO+Pfam, KO (no Pfam), Pfam (no KO) count
     Oxidative evidence = dsrL (K27196) OR >= 2 of dsrE, dsrF, dsrH next to dsrAB.
     Reductive marker   = dsrD (PF08679).
        Oxidative (rDsr)          oxidative evidence and no dsrD. Qmo is not used here because
                                  sulfur oxidizers also carry Qmo-like genes.
        Reductive (DsrD)          dsrD and no oxidative evidence
        Reductive (Qmo, no DsrD)  >= 2 of qmoABC, no dsrD, no oxidative evidence
                                  (dsrD is short and divergent and can be missed by Pfam)
        Ambiguous direction       dsrD and oxidative evidence together
        Direction unresolved      dsrA/B but no directional marker
     The call uses the any-evidence tier.
  6. Confidence
        High    call supported by concordant genes alone, and core complete and concordant:
                reductive: sat, aprA, aprB, dsrA, dsrB;  oxidative: dsrA, dsrB
        Medium  call needs KO-only / Pfam-only genes, or the core is incomplete; or a
                Reductive (Qmo, no DsrD) call with a complete core (inferred from a missing gene)
        Low     Reductive (Qmo, no DsrD) with an incomplete core; Ambiguous; Unresolved

Marker KOs (names checked against the KOfam column of the gene-call tables)
  sat K00958; aprA K00394; aprB K00395; qmoA K16885; qmoB K16886; qmoC K16887;
  dsrA K11180; dsrB K11181; dsrC K23077, or K11179 next to dsrAB; dsrM K27187; dsrK K27188;
  dsrJ K27189; dsrO K27190; dsrP K27191; dsrD Pfam PF08679; dsrL K27196;
  dsrE K07235, dsrF K07236, dsrH K07237 (next to dsrAB only).

Outputs (ANVIO-METABOLISM/SULFATE-REDUCER-SCREEN-KO-PFAM/)
  sulfate_reducer_screen_KO_Pfam_classification.csv   one row per dsrAB MAG
  sulfate_reducer_screen_all_MAGs.csv                  every MAG, with its call (or No dsrAB)
  sulfate_reducer_screen_marker_evidence_long.csv      MAG x marker gene evidence
  sulfate_reducer_screen_KO_Pfam_map.csv               expected / diagnostic Pfams per KO
  sulfate_reducer_screen_evidence_heatmap.png/.svg

Run with:  python3 sulfate_reducer_screen_KO_Pfam.py      (from ANVIO-METABOLISM; ~30 s)
"""
import glob
import os
from collections import Counter, defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch, Rectangle
import pandas as pd

# Project directory holding GTDBtk-OUT/, bins_summary.txt and bin_by_bin/.
# Default: the parent of the folder this script sits in. Edit if your layout differs.
AM = os.path.dirname(os.path.abspath(__file__))
D = os.path.dirname(AM)
GTDB = [f"{D}/GTDBtk-OUT/classify/gtdbtk.bac120.summary.tsv",
        f"{D}/GTDBtk-OUT/classify/gtdbtk.ar53.summary.tsv"]
OUTD = f"{AM}/SULFATE-REDUCER-SCREEN-KO-PFAM"
EXPECT_FRAC = 0.5
DIAG_FRAC = 0.9
ADJ = 10          # genes either side of dsrA / dsrB
DSRAB = {"K11180", "K11181"}
EF_PFAMS = {"PF02635", "PF13686"}   # DsrE/DsrF-like
H_PFAMS = {"PF04077"}               # DsrH-like

# (block, gene, KOs counted anywhere, KOs counted only next to dsrAB, Pfam-defined marker)
MARKERS = [
    ("Sat", "sat", ["K00958"], [], []),
    ("Apr", "aprA", ["K00394"], [], []),
    ("Apr", "aprB", ["K00395"], [], []),
    ("Qmo", "qmoA", ["K16885"], [], []),
    ("Qmo", "qmoB", ["K16886"], [], []),
    ("Qmo", "qmoC", ["K16887"], [], []),
    ("Dsr core", "dsrA", ["K11180"], [], []),
    ("Dsr core", "dsrB", ["K11181"], [], []),
    ("Dsr core", "dsrC", ["K23077"], ["K11179"], []),
    ("DsrMKJOP", "dsrM", ["K27187"], [], []),
    ("DsrMKJOP", "dsrK", ["K27188"], [], []),
    ("DsrMKJOP", "dsrJ", ["K27189"], [], []),
    ("DsrMKJOP", "dsrO", ["K27190"], [], []),
    ("DsrMKJOP", "dsrP", ["K27191"], [], []),
    ("Reductive", "dsrD", [], [], ["PF08679"]),
    ("Oxidative", "dsrL", ["K27196"], [], []),
    ("Oxidative", "dsrE", [], ["K07235"], []),
    ("Oxidative", "dsrF", [], ["K07236"], []),
    ("Oxidative", "dsrH", [], ["K07237"], []),
]
GENES = [m[1] for m in MARKERS]
SPEC = {m[1]: m for m in MARKERS}
ALL_KOS = sorted({k for m in MARKERS for k in m[2] + m[3]})
ANY = {"KO+Pfam", "KO (no Pfam)", "Pfam (no KO)", "KO only", "Pfam only"}
CONCORDANT = {"KO+Pfam", "KO (no Pfam)", "Pfam (no KO)"}

EVID_ORDER = ["KO+Pfam", "KO (no Pfam)", "Pfam (no KO)", "KO only", "Pfam only", "absent"]
EVID_COLOR = {"KO+Pfam": "#1B6B7A", "KO (no Pfam)": "#5b9aa5", "Pfam (no KO)": "#7c6aa8",
              "KO only": "#b9d7dc", "Pfam only": "#e8b04b", "absent": "#ffffff"}
CALL_ORDER = ["Reductive (DsrD)", "Reductive (Qmo, no DsrD)", "Oxidative (rDsr)",
              "Ambiguous direction", "Direction unresolved", "No dsrAB"]
CALL_COLORS = {"Reductive (DsrD)": "#1B6B7A", "Reductive (Qmo, no DsrD)": "#2f8f9d",
               "Oxidative (rDsr)": "#B84A39", "Ambiguous direction": "#4A5878",
               "Direction unresolved": "#718096", "No dsrAB": "#a0a7b1"}
CONF_COLOR = {"High": "#2f6b3a", "Medium": "#b07d12", "Low": "#a33a2a"}


# ------------------------------------------------------------------------------ loading
def split(x):
    return [] if x != x else str(x).split("!!!")


def load_gene_calls():
    summ = pd.read_csv(f"{D}/bins_summary.txt", sep="\t")
    parts = []
    for mag, folder in zip(summ.bin_name_in_KO_tables, summ.bins):
        f = glob.glob(f"{D}/bin_by_bin/{folder}/*gene_calls*")
        if not f:
            print(f"  no gene_calls table for {mag}")
            continue
        d = pd.read_csv(f[0], sep="\t", usecols=["gene_callers_id", "contig", "start", "KOfam",
                                                 "KOfam (ACCESSION)", "Pfam", "Pfam (ACCESSION)"])
        d["MAG"] = mag
        parts.append(d)
    gc = pd.concat(parts, ignore_index=True)
    gc["kos"] = gc["KOfam (ACCESSION)"].map(lambda x: set(split(x)) - {""})
    gc["pfs"] = gc["Pfam (ACCESSION)"].map(lambda x: {p.split(".")[0] for p in split(x)} - {""})
    gc = gc.sort_values(["MAG", "contig", "start"]).reset_index(drop=True)
    gc["order"] = gc.groupby(["MAG", "contig"]).cumcount()
    return gc, summ


def load_taxonomy():
    tax = pd.concat([pd.read_csv(f, sep="\t", usecols=["user_genome", "classification"])
                     for f in GTDB if os.path.exists(f)])

    def lowest(c, ranks=("g", "f", "o", "c", "p")):
        parts = dict(p.split("__", 1) for p in str(c).split(";") if "__" in p)
        for r in ranks:
            if parts.get(r):
                return parts[r] if r == "g" else f"{parts[r]} ({r})"
        return "Unclassified"
    tax["Taxon"] = tax.classification.map(lowest)
    tax["Class"] = tax.classification.str.extract(r"c__([^;]*)")[0].fillna("")
    return tax.set_index("user_genome")


def build_ko_pfam_map(gc):
    pf_name = {}
    for acc, nm in zip(gc["Pfam (ACCESSION)"], gc["Pfam"]):
        for a, n in zip(split(acc), split(nm)):
            pf_name.setdefault(a.split(".")[0], n)
    pf_total = Counter(p for s in gc.pfs for p in s)
    rows, expected, diag_map = [], {}, defaultdict(set)
    for ko in ALL_KOS:
        g = gc[gc.kos.map(lambda s: ko in s)]
        name = Counter(n for x in g.KOfam for n in split(x)).most_common(1)
        c = Counter(p for s in g.pfs for p in s)
        exp = [p for p, n in c.items() if n / len(g) >= EXPECT_FRAC] if len(g) else []
        expected[ko] = set(exp)
        diag = [p for p in exp if c[p] / pf_total[p] >= DIAG_FRAC]
        for p in diag:
            diag_map[p].add(ko)
        gene = next(m[1] for m in MARKERS if ko in m[2] + m[3])
        rows.append({
            "gene": gene, "KO": ko, "counted": "next to dsrAB only" if ko in SPEC[gene][3] else "anywhere",
            "KOfam_name": name[0][0] if name else "(not found)",
            "n_genes_with_KO": len(g), "n_MAGs_with_KO": g.MAG.nunique(),
            "expected_Pfams": "; ".join(f"{p} {pf_name.get(p, '')} ({c[p] / len(g):.0%})"
                                        for p in sorted(exp, key=lambda p: -c[p])),
            "diagnostic_Pfams": "; ".join(diag),
            "Pfam_specificity": "; ".join(f"{p}: {c[p]}/{pf_total[p]} genes carry this KO"
                                          for p in exp),
        })
    for gene, pfs in (("dsrD", ["PF08679"]), ("dsrE/F (Pfam only)", sorted(EF_PFAMS)),
                      ("dsrH (Pfam only)", sorted(H_PFAMS))):
        for p in pfs:
            g = gc[gc.pfs.map(lambda s: p in s)]
            rows.append({"gene": gene, "KO": "(Pfam marker)",
                         "counted": "anywhere" if gene == "dsrD" else "next to dsrAB only",
                         "KOfam_name": "", "n_genes_with_KO": len(g),
                         "n_MAGs_with_KO": g.MAG.nunique(),
                         "expected_Pfams": f"{p} {pf_name.get(p, '')}",
                         "diagnostic_Pfams": "", "Pfam_specificity": ""})
    return pd.DataFrame(rows), expected, diag_map


# ------------------------------------------------------------------------------ evidence
def near_dsrab(g):
    """Boolean mask: gene lies within ADJ genes of a dsrA/dsrB gene on the same contig."""
    anchors = g[g.kos.map(lambda s: bool(s & DSRAB))]
    mask = pd.Series(False, index=g.index)
    for contig, orders in anchors.groupby("contig").order:
        on = g.contig == contig
        for o in orders:
            mask |= on & ((g.order - o).abs() <= ADJ)
    return mask


def ko_evidence(hits, kos, expected):
    exp = set().union(*(expected[k] for k in kos))
    if not exp:
        return "KO (no Pfam)"
    return "KO+Pfam" if any(s & exp for s in hits.pfs) else "KO only"


def gene_evidence(g, expected, diag_map):
    near = near_dsrab(g)
    no_ko = g.kos.map(len) == 0
    ev, used = {}, set()
    for _, gene, kos, adj_kos, pf_marker in MARKERS:
        if pf_marker:
            ev[gene] = "Pfam (no KO)" if g.pfs.map(lambda s: bool(s & set(pf_marker))).any() else "absent"
            continue
        hit = g.kos.map(lambda s: bool(s & set(kos)))
        if adj_kos:
            hit |= near & g.kos.map(lambda s: bool(s & set(adj_kos)))
        if hit.any():
            ev[gene] = ko_evidence(g[hit], kos + adj_kos, expected)
            continue
        if kos:   # Pfam only, anywhere: a diagnostic Pfam on a KO-less gene
            diag = {p for p, ks in diag_map.items() if ks & set(kos)}
            ev[gene] = "Pfam only" if (g.pfs.map(lambda s: bool(s & diag)) & no_ko).any() else "absent"
        else:
            ev[gene] = "absent"
    # Pfam only, next to dsrAB: DsrE/F- or DsrH-like domains on KO-less neighbours
    nb = g[near & no_ko]
    for idx, pfs in zip(nb.index, nb.pfs):
        if pfs & H_PFAMS and ev["dsrH"] == "absent":
            ev["dsrH"] = "Pfam only"
        elif pfs & EF_PFAMS:
            slot = next((s for s in ("dsrE", "dsrF") if ev[s] == "absent"), None)
            if slot:
                ev[slot] = "Pfam only"
    return ev


def direction(ev, ok):
    has = lambda x: ev[x] in ok
    if not (has("dsrA") or has("dsrB")):
        return "No dsrAB"
    n_efh = sum(has(x) for x in ("dsrE", "dsrF", "dsrH"))
    ox = has("dsrL") or n_efh >= 2
    red = has("dsrD")
    qmo = sum(has(x) for x in ("qmoA", "qmoB", "qmoC"))
    if ox and red:
        return "Ambiguous direction"
    if ox:
        return "Oxidative (rDsr)"
    if red:
        return "Reductive (DsrD)"
    if qmo >= 2:
        return "Reductive (Qmo, no DsrD)"
    return "Direction unresolved"


def confidence(call, source, ev):
    con = lambda genes: all(ev[x] in CONCORDANT for x in genes)
    if call == "Reductive (DsrD)":
        return "High" if source == "Genes (KO+Pfam)" and con(["sat", "aprA", "aprB", "dsrA", "dsrB"]) else "Medium"
    if call == "Oxidative (rDsr)":
        return "High" if source == "Genes (KO+Pfam)" and con(["dsrA", "dsrB"]) else "Medium"
    if call == "Reductive (Qmo, no DsrD)":
        return "Medium" if all(ev[x] in ANY for x in ["sat", "aprA", "aprB", "dsrA", "dsrB"]) else "Low"
    return "Low"


# ------------------------------------------------------------------------------ main
def main():
    os.makedirs(OUTD, exist_ok=True)
    print("Reading gene-call tables ...")
    gc, summ = load_gene_calls()
    kmap, expected, diag_map = build_ko_pfam_map(gc)
    kmap.to_csv(f"{OUTD}/sulfate_reducer_screen_KO_Pfam_map.csv", index=False)
    qual = summ.set_index("bin_name_in_KO_tables")[["percent_completion", "percent_redundancy"]]
    tax = load_taxonomy()

    rows, long_rows = [], []
    for mag, g in gc.groupby("MAG", sort=False):
        ev = gene_evidence(g, expected, diag_map)
        call, call_con = direction(ev, ANY), direction(ev, CONCORDANT)
        row = {"MAG_ID": mag,
               "Taxon": tax.Taxon.get(mag, "Unclassified"), "Class": tax.Class.get(mag, ""),
               "GTDB_Classification": tax.classification.get(mag, ""),
               "completion_pct": round(qual.percent_completion.get(mag, float("nan")), 1),
               "redundancy_pct": round(qual.percent_redundancy.get(mag, float("nan")), 1),
               "Dsr_Direction": call}
        if call == "No dsrAB":
            rows.append(row)
            continue
        source = "Genes (KO+Pfam)" if call_con == call else "Genes (incl. KO-only/Pfam-only)"
        conf = confidence(call, source, ev)
        present = lambda x: ev[x] in ANY
        flags = []
        if call.startswith("Reductive") and not (present("aprA") and present("aprB")):
            flags.append("no aprAB: may reduce sulfite or organosulfonates, not sulfate")
        if call.startswith("Reductive") and not present("sat"):
            flags.append("no sat")
        if call == "Reductive (Qmo, no DsrD)":
            flags.append("reductive inferred from Qmo and missing dsrD")
        if not (present("dsrA") and present("dsrB")):
            flags.append("only one of dsrA/dsrB")
        if not row["completion_pct"] > 0:
            flags.append("completion missing or 0 in bins_summary")
        for lab, cat in (("Pfam-only", "Pfam only"), ("KO-only", "KO only")):
            genes = [x for x, e in ev.items() if e == cat]
            if genes:
                flags.append(f"{lab}: " + ",".join(genes))
        n = lambda genes: sum(present(x) for x in genes)
        row.update({
            "Direction_Source": source, "Direction_Confidence": conf,
            "Direction_KO+Pfam_only": call_con,
            "sat": present("sat"), "aprAB": f"{n(['aprA', 'aprB'])}/2",
            "qmoABC": f"{n(['qmoA', 'qmoB', 'qmoC'])}/3", "dsrAB": f"{n(['dsrA', 'dsrB'])}/2",
            "dsrC": present("dsrC"), "dsrMKJOP": f"{n(['dsrM', 'dsrK', 'dsrJ', 'dsrO', 'dsrP'])}/5",
            "dsrD": present("dsrD"), "dsrL": present("dsrL"),
            "dsrEFH_next_to_dsrAB": f"{n(['dsrE', 'dsrF', 'dsrH'])}/3",
            "flags": "; ".join(flags),
        })
        rows.append(row)
        for gene, e in ev.items():
            long_rows.append({"MAG_ID": mag, "Taxon": row["Taxon"], "Dsr_Direction": call,
                              "gene": gene, "KOs": ";".join(SPEC[gene][2] + SPEC[gene][3]) or "PF08679",
                              "evidence": e})

    allm = pd.DataFrame(rows)
    allm["k"] = allm.Dsr_Direction.map(CALL_ORDER.index)
    allm = allm.sort_values(["k", "Class", "Taxon", "MAG_ID"]).drop(columns="k")
    allm[["MAG_ID", "Taxon", "Class", "GTDB_Classification", "completion_pct", "redundancy_pct",
          "Dsr_Direction"]].to_csv(f"{OUTD}/sulfate_reducer_screen_all_MAGs.csv", index=False)
    res = allm[allm.Dsr_Direction != "No dsrAB"]
    res.to_csv(f"{OUTD}/sulfate_reducer_screen_KO_Pfam_classification.csv", index=False)
    longdf = pd.DataFrame(long_rows)
    longdf.to_csv(f"{OUTD}/sulfate_reducer_screen_marker_evidence_long.csv", index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 60)
    cols = ["MAG_ID", "Taxon", "completion_pct", "Dsr_Direction", "Direction_Confidence",
            "aprAB", "qmoABC", "dsrD", "dsrL", "dsrEFH_next_to_dsrAB"]
    print(res[cols].to_string(index=False))
    print(f"\n{len(allm)} MAGs screened; {len(res)} carry dsrA/dsrB.")
    print("\nDirection x confidence:")
    print(pd.crosstab(res.Dsr_Direction, res.Direction_Confidence))
    heatmap(longdf, res)
    print(f"\nWrote outputs to {OUTD}")


def heatmap(longdf, res):
    mags = list(res.MAG_ID)
    blocks = []
    for blk, gene, *_ in MARKERS:
        if not blocks or blocks[-1][0] != blk:
            blocks.append([blk, []])
        blocks[-1][1].append(gene)
    xpos, x = {}, 0
    for _, gs in blocks:
        for g in gs:
            xpos[g] = x
            x += 1
        x += 0.6
    ev = longdf.set_index(["MAG_ID", "gene"]).evidence
    rr = res.set_index("MAG_ID")

    fig, ax = plt.subplots(figsize=(x * 0.24 + 9, len(mags) * 0.24 + 2.6))
    for i, m in enumerate(mags):
        for g in GENES:
            e = ev[(m, g)]
            ax.add_patch(Rectangle((xpos[g], i), 0.86, 0.86, facecolor=EVID_COLOR[e],
                                   edgecolor="#d0d4da" if e == "absent" else "none", lw=0.5))
    # separators between direction groups
    calls = list(rr.Dsr_Direction[mags])
    for i in range(1, len(mags)):
        if calls[i] != calls[i - 1]:
            ax.plot([-0.3, x + 13], [i - 0.07, i - 0.07], color="#9aa1ab", lw=0.6, ls=(0, (3, 2)))
    ax.set_xlim(-0.3, x + 13)
    ax.set_ylim(len(mags) + 0.2, -2.6)
    ax.set_xticks([xpos[g] + 0.43 for g in GENES])
    ax.set_xticklabels([g + ("*" if SPEC[g][3] else "") for g in GENES], rotation=90, fontsize=7.5)
    ax.set_yticks([i + 0.43 for i in range(len(mags))])
    ax.set_yticklabels([f"{rr.Taxon[m]}  {m}" for m in mags], fontsize=7)
    for t, m in zip(ax.get_yticklabels(), mags):
        t.set_color(CALL_COLORS[rr.Dsr_Direction[m]])
    for blk, gs in blocks:
        x0, x1 = xpos[gs[0]], xpos[gs[-1]] + 0.86
        ax.plot([x0, x1], [-0.5, -0.5], color="#4a4f57", lw=1)
        ax.text((x0 + x1) / 2, -0.8, blk, ha="center", va="bottom", fontsize=7.5, color="#333")
    cx = {"call": x + 0.3, "conf": x + 8.4}
    ax.text(cx["call"], -0.8, "Dsr direction", fontsize=8, va="bottom")
    ax.text(cx["conf"], -0.8, "Confidence", fontsize=8, va="bottom")
    for i, m in enumerate(mags):
        ax.text(cx["call"], i + 0.43, rr.Dsr_Direction[m], va="center", fontsize=7,
                color=CALL_COLORS[rr.Dsr_Direction[m]])
        c = rr.Direction_Confidence[m]
        ax.text(cx["conf"], i + 0.43, c, va="center", fontsize=7, color=CONF_COLOR[c],
                fontweight="bold")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    handles = [Patch(facecolor=EVID_COLOR[e], edgecolor="#d0d4da", label=e) for e in EVID_ORDER]
    ax.legend(handles=handles, title="Evidence on the same gene   (* counted only within "
              f"{ADJ} genes of dsrA/dsrB)", loc="upper left", bbox_to_anchor=(0, -0.035),
              ncol=6, frameon=False, fontsize=8, title_fontsize=8.5)
    ax.set_title("Sulfate reducer screen: Dsr pathway genes by KOfam and Pfam evidence, "
                 "Dsr direction and confidence", fontsize=10, loc="left", pad=6)
    for ext in ("png", "svg"):
        fig.savefig(f"{OUTD}/sulfate_reducer_screen_evidence_heatmap.{ext}", dpi=300,
                    bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
```

</details>
