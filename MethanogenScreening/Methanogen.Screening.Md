# Methanogen screening from KOfam and Pfam annotations

Methanogen metagenome-assembled genomes (MAGs) from Typha marsh sediments were identified and assigned to a methanogenic guild (hydrogenotrophic, acetoclastic or methylotrophic) with `methanogen_screen_KO_Pfam.py`. The script combines GTDB taxonomy with KOfam and Pfam annotations of each gene, and reports how well the genes support each call.

**Files in this folder**

| File | Contents |
|---|---|
| [`methanogen_screen_KO_Pfam.py`](methanogen_screen_KO_Pfam.py) | the screening script (also reproduced below) |
| [`methanogen_screen_KO_Pfam_classification.csv`](methanogen_screen_KO_Pfam_classification.csv) | one row per methanogen MAG: guild, confidence, gene counts, flags |
| [`methanogen_screen_KO_Pfam_map.csv`](methanogen_screen_KO_Pfam_map.csv) | expected and diagnostic Pfam domains for every marker KO |
| [`methanogen_screen_evidence_heatmap.png`](methanogen_screen_evidence_heatmap.png) / [`.svg`](methanogen_screen_evidence_heatmap.svg) | the figure below |

## Input data

- **Taxonomy:** GTDB-Tk archaeal classifications (`gtdbtk.ar53.summary.tsv`).
- **Gene annotations:** anvi'o per-MAG gene-call tables (`bin_by_bin/<MAG>/*-gene_calls.txt`). Each gene carries KOfam (KEGG Ortholog) and Pfam assignments.
- **MAG quality:** anvi'o completion and redundancy (`bins_summary.txt`).

## Screening rules

### 1. Candidate methanogen MAGs

An archaeal MAG is kept if its GTDB genus is a known methanogen genus **or** it carries a methyl-coenzyme M reductase gene (*mcrA*, *mcrB* or *mcrG*, found by KO or by a diagnostic Pfam).

Three lineages are excluded because they carry Mcr-like enzymes or are not methanogens:
- QENH01 (Alkanophagales): ANME-1-like alkane oxidizers with an Mcr-like alkyl-CoM reductase.
- Methanoperedenaceae (ANME-2d): anaerobic methane oxidizers.
- DHVEG-1 (Thermoplasmatota class E2).

### 2. Expected Pfam domains for each KO

Expected domains are derived from the data rather than set by hand. Across the genes of all 402 MAGs:
- A Pfam is **expected** for a KO when it is found on at least 50% of the genes assigned that KO.
- A Pfam is **diagnostic** of a KO when at least 90% of the genes carrying that Pfam are also assigned that KO.

### 3. Evidence for each marker gene

For each MAG and marker gene, the evidence is recorded on the same gene:

| Evidence | Meaning |
|---|---|
| KO+Pfam | the KO and one of its expected Pfams on the same gene |
| KO (no Pfam) | the KO is present; the KO has no consistent Pfam to check against (e.g. *fwdC*) |
| KO only | the KO is present, but none of its expected Pfams |
| Pfam only | no KO, but a diagnostic Pfam of that KO on a gene with no KO assignment (genes missed by KOfam, often partial genes) |
| absent | none of the above |

### 4. Marker genes

| Block | Gene | KO | Main expected Pfam (same gene) | MAGs with KO (of 402) |
|---|---|---|---|---|
| Core: methyl-CoM reductase | *mcrA* | K00399 | PF02745 Methyl-coenzyme M reductase alpha subunit, N-terminal domain | 16 |
| Core: methyl-CoM reductase | *mcrB* | K00401 | PF02241 Methyl-coenzyme M reductase beta subunit, C-terminal domain | 18 |
| Core: methyl-CoM reductase | *mcrG* | K00402 | PF02240 Methyl-coenzyme M reductase gamma subunit | 16 |
| Core: methyl-H4MPT:CoM methyltransferase | *mtrA* | K00577 | PF04208 Tetrahydromethanopterin S-methyltransferase, subunit A | 42 |
| Core: methyl-H4MPT:CoM methyltransferase | *mtrB* | K00578 | PF05440 Tetrahydromethanopterin S-methyltransferase subunit B | 20 |
| Core: methyl-H4MPT:CoM methyltransferase | *mtrC* | K00579 | PF04211 Tetrahydromethanopterin S-methyltransferase, subunit C | 20 |
| Core: methyl-H4MPT:CoM methyltransferase | *mtrD* | K00580 | PF04207 Tetrahydromethanopterin S-methyltransferase, subunit D | 20 |
| Core: methyl-H4MPT:CoM methyltransferase | *mtrE* | K00581 | PF04206 Tetrahydromethanopterin S-methyltransferase, subunit E | 21 |
| Core: methyl-H4MPT:CoM methyltransferase | *mtrF* | K00582 | PF09472 Tetrahydromethanopterin S-methyltransferase, F subunit (MtrF) | 14 |
| Core: methyl-H4MPT:CoM methyltransferase | *mtrG* | K00583 | PF04210 Tetrahydromethanopterin S-methyltransferase, subunit G | 13 |
| Core: methyl-H4MPT:CoM methyltransferase | *mtrH* | K00584 | PF02007 Tetrahydromethanopterin S-methyltransferase MtrH subunit | 44 |
| CO2 reduction | *fwdA* | K00200 | PF07969 Amidohydrolase family | 63 |
| CO2 reduction | *fwdB* | K00201 | PF00384 Molybdopterin oxidoreductase | 65 |
| CO2 reduction | *fwdC* | K00202 | none consistent | 61 |
| CO2 reduction | *ftr* | K00672 | PF02741 FTR, proximal lobe | 56 |
| CO2 reduction | *mch* | K01499 | PF02289 Cyclohydrolase (MCH) | 54 |
| CO2 reduction | *mtd* | K00319 | PF01993 methylene-5,6,7,8-tetrahydromethanopterin dehydrogenase | 30 |
| CO2 reduction | *mer* | K00320 | PF00296 Luciferase-like monooxygenase | 84 |
| H2 uptake | *mvhA* | K14126 | PF00374 Nickel-dependent hydrogenase | 140 |
| H2 uptake | *mvhD* | K14127 | PF02662 Methyl-viologen-reducing hydrogenase, delta subunit | 209 |
| H2 uptake | *mvhG* | K14128 | PF01058 NADH ubiquinone oxidoreductase, 20 Kd subunit | 144 |
| H2 uptake | *frhA* | K00440 | PF00374 Nickel-dependent hydrogenase | 10 |
| H2 uptake | *frhB* | K00441 | PF04432 Coenzyme F420 hydrogenase/dehydrogenase, beta subunit C terminus | 94 |
| H2 uptake | *frhD* | K00442 | PF01750 Hydrogenase maturation protease | 20 |
| H2 uptake | *frhG* | K00443 | PF01058 NADH ubiquinone oxidoreductase, 20 Kd subunit | 9 |
| Heterodisulfide reductase | *hdrA* | K03388 | PF00037 4Fe-4S binding domain | 232 |
| Heterodisulfide reductase | *hdrB* | K03389 | PF02754 Cysteine-rich domain | 204 |
| Heterodisulfide reductase | *hdrC* | K03390 | PF13534 4Fe-4S dicluster domain | 209 |
| Heterodisulfide reductase | *hdrD* | K08264 | PF02754 Cysteine-rich domain | 204 |
| Heterodisulfide reductase | *hdrE* | K08265 | none consistent | 6 |
| Acetate activation / CODH-ACS | *cdhA* | K00192 | PF03063 Prismane/CO dehydrogenase family | 39 |
| Acetate activation / CODH-ACS | *cdhB* | K00195 | PF02552 CO dehydrogenase beta subunit/acetyl-CoA synthase epsilon subunit | 35 |
| Acetate activation / CODH-ACS | *cdhC* | K00193 | PF19436 ACS/CODH beta subunit C-terminal | 34 |
| Acetate activation / CODH-ACS | *cdhD* | K00194 | PF03599 CO dehydrogenase/acetyl-CoA synthase delta subunit | 132 |
| Acetate activation / CODH-ACS | *cdhE* | K00197 | PF03599 CO dehydrogenase/acetyl-CoA synthase delta subunit | 141 |
| Acetate activation / CODH-ACS | *ackA* | K00925 | PF00871 Acetokinase family | 181 |
| Acetate activation / CODH-ACS | *pta* | K00625, K13788 | PF01515 Phosphate acetyl/butaryl transferase; PF07085 DRTGG domain | 39, 12 |
| Acetate activation / CODH-ACS | *acs* | K01895 | PF00501 AMP-binding enzyme | 235 |
| Energy conservation | *rnfA* | K03617 | PF02508 Rnf-Nqr subunit, membrane protein | 112 |
| Energy conservation | *rnfB* | K03616 | PF00037 4Fe-4S binding domain | 189 |
| Energy conservation | *rnfC* | K03615 | PF13375 RnfC Barrel sandwich hybrid domain | 110 |
| Energy conservation | *rnfD* | K03614 | PF03116 NQR2, RnfD, RnfE family | 111 |
| Energy conservation | *rnfE* | K03613 | PF02508 Rnf-Nqr subunit, membrane protein | 111 |
| Energy conservation | *rnfG* | K03612 | PF04205 FMN-binding domain | 106 |
| Energy conservation | *echA* | K14086 | PF00361 NADH:quinone oxidoreductase/Mrp antiporter, TM | 17 |
| Energy conservation | *echB* | K14087 | PF00146 NADH dehydrogenase | 17 |
| Energy conservation | *echC* | K14088 | PF01058 NADH ubiquinone oxidoreductase, 20 Kd subunit | 43 |
| Energy conservation | *echD* | K14089 | PF00329 Respiratory-chain NADH dehydrogenase, 30 Kd subunit | 19 |
| Energy conservation | *echE* | K14090 | PF00374 Nickel-dependent hydrogenase | 47 |
| Energy conservation | *echF* | K14091 | PF00037 4Fe-4S binding domain | 31 |
| Energy conservation | *fpo/nuo* | K22158–K22172, K00330–K00343 | NADH-quinone oxidoreductase / F420H2 dehydrogenase subunit domains (per KO) | — |
| Methyl transfer | *mtaA* | K14080 | PF01208 Uroporphyrinogen decarboxylase (URO-D) | 9 |
| Methyl transfer | *mtaB* | K04480 | PF12176 Methanol-cobalamin methyltransferase B subunit | 9 |
| Methyl transfer | *mtaC* | K14081 | PF02607 B12 binding domain | 3 |
| Methyl transfer | *mtmB* | K16176 | PF05369 Monomethylamine methyltransferase MtmB | 13 |
| Methyl transfer | *mtmC* | K16177 | PF02607 B12 binding domain | 2 |
| Methyl transfer | *mtbA* | K14082 | PF01208 Uroporphyrinogen decarboxylase (URO-D) | 1 |
| Methyl transfer | *mtbB* | K16178 | PF09505 Dimethylamine methyltransferase (Dimeth_PyL) | 3 |
| Methyl transfer | *mtbC* | K16179 | PF02607 B12 binding domain | 36 |
| Methyl transfer | *mttB* | K14083 | PF06253 Trimethylamine methyltransferase (MTTB) | 90 |
| Methyl transfer | *mttC* | K14084 | PF02607 B12 binding domain | 10 |
| Methyl transfer | *pylB* | K16180 | PF04055 Radical SAM superfamily | 3 |
| Methyl transfer | *pylC* | K16181 | PF02655 ATP-grasp domain | 3 |

KOfam assigns most archaeal F420H2 dehydrogenase (Fpo) genes to the NADH-quinone oxidoreductase (*nuo*) KOs, so both KO sets are counted together as "Fpo/Nuo-like". *pylB* and *pylC* (pyrrolysine synthesis, needed for the amine methyltransferases) are reported as supporting evidence only.

### 5. Pathway rules

Each rule is evaluated twice:
- **any evidence:** KO+Pfam, KO (no Pfam), KO only and Pfam only all count;
- **concordant:** only KO+Pfam and KO (no Pfam) count.

| Pathway | Rule |
|---|---|
| **Acetoclastic** | ≥ 3 of *cdhABCDE* **and** either the *Methanosarcina* route (*ackA* + *pta*, with ≥ 2 *rnf* or ≥ 2 *ech* subunits) or the *Methanothrix* route (*acs*, with ≥ 3 Fpo/Nuo-like KOs or ≥ 2 *rnf* subunits) |
| **Hydrogenotrophic** | ≥ 3 of *fwdABC*, *ftr*, *mch*, *mtd*, *mer* **and** (≥ 3 of *mvhADG* + *hdrABC*, or ≥ 2 of *frhABDG*); not applied to the obligate acetoclasts *Methanothrix*, *Methanosaeta* and *Methanocrinis* |
| **Methylotrophic** | ≥ 1 substrate-specific methyltransferase **with its corrinoid protein** (*mtaB*+*mtaC* methanol; *mtmB*+*mtmC* monomethylamine; *mtbB*+*mtbC* dimethylamine; *mttB*+*mttC* trimethylamine) **and** ≥ 1 of *hdrABCDE* |

**Guild assignment.** The guild is the pathway whose rule is met using any evidence. A MAG that meets more than one rule would be called "Multi-pathway"; none did. If no rule is met, the guild comes from the genus (e.g. *Methanothrix*: acetoclastic). Otherwise the MAG is "Unassigned".

### 6. Confidence

| Confidence | Criteria |
|---|---|
| High | the guild's rule is met with concordant (KO+Pfam) genes, **and** the methanogenesis core is present: ≥ 2 of *mcrABG* and ≥ 4 of *mtrA–H*, concordant |
| Medium | the rule is met only when KO-only or Pfam-only genes are counted, **or** the core is incomplete |
| Medium (taxonomy) | no rule is met; the guild comes from the genus |
| Low | Unassigned |

## Results

21 MAGs passed the screen.

| Guild | High | Low | Medium | Medium (taxonomy) | Total |
|---|---|---|---|---|---|
| Acetoclastic | 1 | 0 | 0 | 3 | 4 |
| Hydrogenotrophic | 10 | 0 | 4 | 0 | 14 |
| Methylotrophic | 0 | 0 | 2 | 0 | 2 |
| Unassigned | 0 | 1 | 0 | 0 | 1 |

![Methanogen marker genes by KOfam and Pfam evidence, with guild and confidence](methanogen_screen_evidence_heatmap.png)

**Figure.** Methanogen marker genes in each MAG, grouped by pathway. Cell color gives the evidence on the same gene: KO+Pfam, KO with no Pfam to check, KO only, Pfam only, or absent. Row labels are colored by the assigned guild; the confidence of each call is shown on the right.

| MAG | Genus (GTDB) | Completion (%) | Redundancy (%) | Guild | Confidence | mcrABG | mtrA–H | Methyl pairs |
|---|---|---|---|---|---|---|---|---|
| 3300085507_s100 | *Methanosarcina* | 75.0 | 3.9 | Methylotrophic | Medium | 1/3 | 8/8 | methanol (mtaBC); MMA (mtmBC) |
| Jul24_5cm_Bin_2 | *Methanosarcina* | 69.7 | 6.6 | Methylotrophic | Medium | 1/3 | 8/8 | methanol (mtaBC); MMA (mtmBC); DMA (mtbBC); TMA (mttBC) |
| 3300085504_s99 | *Methanocrinis* | 80.3 | 5.3 | Acetoclastic | Medium (taxonomy) | 1/3 | 8/8 |  |
| 3300085512_s19 | *Methanothrix* | 85.5 | 0.0 | Acetoclastic | High | 3/3 | 8/8 |  |
| 3300085558_s93 | *Methanothrix* | 73.7 | 0.0 | Acetoclastic | Medium (taxonomy) | 3/3 | 8/8 |  |
| Jul24_10cm_Bin_4 | *Methanothrix* | 68.4 | 1.3 | Acetoclastic | Medium (taxonomy) | 0/3 | 8/8 |  |
| Jul25_TRAP_TMA_B5_Bin_5_fix | *Methanobacterium* | 96.1 | 0.0 | Hydrogenotrophic | High | 3/3 | 8/8 |  |
| Sep24_20cm_Bin_28 | *Methanobacterium_A* | 63.2 | 0.0 | Hydrogenotrophic | Medium | 3/3 | 2/8 |  |
| 3300085512_s91 | *Methanobacterium_B* | 86.8 | 0.0 | Hydrogenotrophic | High | 3/3 | 8/8 |  |
| Jul25_TRAP_BET_A6_Bin_6_fix | *Methanocorpusculum* | 78.9 | 5.3 | Hydrogenotrophic | High | 2/3 | 7/8 |  |
| 3300085505_s22 | *Methanolinea_B* | 84.2 | 0.0 | Hydrogenotrophic | High | 3/3 | 7/8 |  |
| Jul25_TRAP_TMA_B5_Bin_1_fix | *Methanomicrobium* | 89.5 | 6.6 | Hydrogenotrophic | High | 3/3 | 5/8 |  |
| 3300085504_s115 | *Methanoregula* | 42.1 | 11.8 | Hydrogenotrophic | Medium | 0/3 | 1/8 |  |
| 3300085512_s106 | *Methanoregula* | 52.6 | 6.6 | Hydrogenotrophic | Medium | 0/3 | 2/8 |  |
| Jul24_10cm_Bin_13 | *Methanoregula* | 97.4 | 6.6 | Hydrogenotrophic | High | 3/3 | 5/8 |  |
| Sep24_10cm_Bin_7 | *Methanoregula* | 92.1 | 6.6 | Hydrogenotrophic | High | 3/3 | 7/8 |  |
| Jul25_TRAP_BET_A6_Bin_5_fix | *Methanospirillum* | 75.0 | 11.8 | Hydrogenotrophic | High | 3/3 | 7/8 |  |
| 3300085559_s63 | *UBA467* | 94.7 | 21.1 | Hydrogenotrophic | Medium | 3/3 | 1/8 |  |
| 3300085553_s43 | *UBA9949* | 89.5 | 13.2 | Hydrogenotrophic | High | 2/3 | 5/8 |  |
| 3300085504_s1 | *Unclassified* | 96.1 | 0.0 | Hydrogenotrophic | High | 3/3 | 8/8 |  |
| 3300085504_s36 | *UBA467* | 63.2 | 1.3 | Unassigned | Low | 3/3 | 2/8 |  |

**Notes**
- No MAG met the rules for more than one pathway. The two *Methanosarcina* MAGs (70–75% complete) are each one gene set short of also meeting the acetoclastic rule: 3300085507_s100 lacks three *cdh* subunits, and Jul24_5cm_Bin_2 lacks *ackA*/*pta* and *acs*. This may reflect incomplete MAGs rather than missing capacity.
- Three of the four acetoclastic calls (*Methanothrix*/*Methanocrinis*) rest on taxonomy: these MAGs carry only 0–2 of the five *cdh* subunits.
- The CO2-reduction and *cdh* genes also serve carbon fixation in hydrogenotrophs, and *acs* is widespread. Gene content alone therefore cannot separate acetoclasty from autotrophy, and taxonomy carries most of the weight for acetoclast calls.
- Domains common outside methanogens (e.g. the *hdrA*, *mvhD*, *mer* and *mttB* families) agree between KO and Pfam but are not specific to methanogens. Methanogen specificity comes from *mcr*, *mtr* and the methyltransferase domains.

## Running the script

Requirements: Python 3 with `pandas` and `matplotlib`. The script expects to sit in a folder (e.g. `ANVIO-METABOLISM/`) whose parent holds `GTDBtk-OUT/`, `bins_summary.txt` and `bin_by_bin/`; edit `AM`/`D` near the top if your layout differs. Then run:

```bash
python3 methanogen_screen_KO_Pfam.py
```

Outputs are written to `METHANOGEN-SCREEN-KO-PFAM/` next to the script. The run takes about 30 s for 402 MAGs.

## Script

<details>
<summary><code>methanogen_screen_KO_Pfam.py</code> (click to expand)</summary>

```python
#!/usr/bin/env python3
"""
Methanogen screen and guild classification from KOfam + Pfam annotations of anvi'o MAGs.

Inputs
  ../GTDBtk-OUT/classify/gtdbtk.ar53.summary.tsv      archaeal taxonomy (GTDB-Tk)
  ../bins_summary.txt                                  MAG name -> bin_by_bin folder, completion
  ../bin_by_bin/<folder>/*gene_calls.txt               per-gene KOfam and Pfam annotations

Steps
  1. Candidate MAGs: archaeal MAGs (GTDB ar53) that are not in an excluded lineage, and whose
     genus is a known methanogen genus OR that carry mcrA/B/G (KO or diagnostic Pfam).
     Excluded lineages: QENH01 (Alkanophagales; ANME-1-like alkane oxidisers with Mcr-like
     alkyl-CoM reductase), Methanoperedenaceae (ANME-2d) and DHVEG-1 (Thermoplasmatota E2).
  2. Expected Pfams per KO, derived from the data: Pfams on >= 50 % of all genes (all MAGs)
     that carry the KO. A Pfam is "diagnostic" of a KO when >= 90 % of the genes that carry
     the Pfam also carry that KO.
  3. Evidence per MAG and marker gene (on the same gene):
        KO+Pfam      the KO and one of its expected Pfams
        KO (no Pfam) the KO, which has no consistent Pfam to check against (e.g. fwdC)
        KO only      the KO, but none of its expected Pfams
        Pfam only    no KO, but a diagnostic Pfam of that KO on an otherwise KO-less gene
                     (genes missed by KOfam, e.g. partial mcr / mtr genes)
        absent
  4. Pathway rules, evaluated twice:
        any evidence : KO+Pfam, KO (no Pfam), KO only, Pfam only count
        concordant   : KO+Pfam and KO (no Pfam) count
     Acetoclastic     cdh >= 3 of cdhABCDE AND
                      [ackA + pta AND (rnf >= 2 OR ech >= 2)]          (Methanosarcina type)
                      OR [acs AND (>= 3 Fpo/Nuo-like KOs OR rnf >= 2)] (Methanothrix type)
     Hydrogenotrophic >= 3 of fwdABC, ftr, mch, mtd, mer AND
                      (>= 3 of mvhADG + hdrABC OR >= 2 of frhABDG),
                      not Methanothrix / Methanosaeta / Methanocrinis
     Methylotrophic   >= 1 methyltransferase + corrinoid pair (mtaB+mtaC, mtmB+mtmC,
                      mtbB+mtbC, mttB+mttC) AND >= 1 of hdrABCDE
     Guild = the one pathway met; "Multi-pathway" when > 1; when none, the genus fallback;
     otherwise "Unassigned". The guild uses the any-evidence calls.
  5. Confidence
        High               guild supported by concordant genes, and core present
                           (>= 2 of mcrABG and >= 4 of mtrA-H, concordant)
        Medium             guild supported only when KO-only / Pfam-only genes count, or
                           the core is incomplete
        Medium (taxonomy)  no pathway rule met; guild from the genus fallback
        Low                Unassigned

Marker KOs (names checked against the KOfam column of the gene-call tables)
  mcrABG K00399/K00401/K00402; mtrA-H K00577-K00584; fwdABC K00200-K00202; ftr K00672;
  mch K01499; mtd K00319; mer K00320; mvhA K14126, mvhD K14127, mvhG K14128;
  frhA K00440, frhB K00441, frhD K00442, frhG K00443; hdrABC K03388-K03390, hdrDE K08264/K08265;
  cdhA K00192, cdhB K00195, cdhC K00193, cdhD K00194, cdhE K00197; ackA K00925;
  pta K00625/K13788; acs K01895; rnfA K03617, rnfB K03616, rnfC K03615, rnfD K03614,
  rnfE K03613, rnfG K03612; echA-F K14086-K14091; Fpo/Nuo-like K22158-K22172 and K00330-K00343
  (KOfam assigns most archaeal Fpo genes to the nuo KOs); mtaA K14080, mtaB K04480,
  mtaC K14081; mtmB K16176, mtmC K16177; mtbA K14082, mtbB K16178, mtbC K16179;
  mttB K14083, mttC K14084; pylB K16180, pylC K16181 (pyrrolysine synthesis; support only).

Outputs (ANVIO-METABOLISM/METHANOGEN-SCREEN-KO-PFAM/)
  methanogen_screen_KO_Pfam_classification.csv   one row per candidate MAG
  methanogen_screen_marker_evidence_long.csv      MAG x marker gene evidence
  methanogen_screen_KO_Pfam_map.csv               expected / diagnostic Pfams per KO
  methanogen_screen_excluded_mcr_MAGs.csv         mcr-carrying MAGs removed by the lineage filter
  methanogen_screen_evidence_heatmap.png/.svg

Run with:  python3 methanogen_screen_KO_Pfam.py      (from ANVIO-METABOLISM; ~30 s)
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
GTDB_AR = f"{D}/GTDBtk-OUT/classify/gtdbtk.ar53.summary.tsv"
OUTD = f"{AM}/METHANOGEN-SCREEN-KO-PFAM"
EXPECT_FRAC = 0.5
DIAG_FRAC = 0.9
FPO_MIN = 3

EXCLUDED_TAXA = ["g__QENH01", "f__Methanoperedenaceae", "o__DHVEG-1"]

GENUS_FALLBACK_GUILD = {
    "Methanothrix": "Acetoclastic", "Methanosaeta": "Acetoclastic",
    "Methanocrinis": "Acetoclastic",
    "Methanosarcina": "Multi-pathway",
    **{g: "Hydrogenotrophic" for g in [
        "Methanoregula", "Methanobacterium", "Methanobacterium_A", "Methanobacterium_B",
        "Methanospirillum", "Methanocorpusculum", "Methanolinea", "Methanolinea_B",
        "Methanocella", "Methanobrevibacter", "Methanoculleus", "Methanofollis",
        "Methanogenium", "Methanomicrobium", "Methanothermobacter", "Methanocaldococcus"]},
    **{g: "Methylotrophic" for g in [
        "Methanolobus", "Methanomethylovorans", "Methanococcoides", "Methanomassiliicoccus",
        "Methanofastidiosum", "Methermicoccus", "Methanohalophilus", "Methanosalsum",
        "Methanimicrococcus", "Methanoplasma", "Methanomethylophilus"]},
}
NOT_HYDROGENOTROPHIC = {"Methanothrix", "Methanosaeta", "Methanocrinis"}

MARKERS = [  # (block, gene, [KOs])
    ("Core: mcr", "mcrA", ["K00399"]), ("Core: mcr", "mcrB", ["K00401"]),
    ("Core: mcr", "mcrG", ["K00402"]),
    ("Core: mtr", "mtrA", ["K00577"]), ("Core: mtr", "mtrB", ["K00578"]),
    ("Core: mtr", "mtrC", ["K00579"]), ("Core: mtr", "mtrD", ["K00580"]),
    ("Core: mtr", "mtrE", ["K00581"]), ("Core: mtr", "mtrF", ["K00582"]),
    ("Core: mtr", "mtrG", ["K00583"]), ("Core: mtr", "mtrH", ["K00584"]),
    ("CO2 reduction", "fwdA", ["K00200"]), ("CO2 reduction", "fwdB", ["K00201"]),
    ("CO2 reduction", "fwdC", ["K00202"]), ("CO2 reduction", "ftr", ["K00672"]),
    ("CO2 reduction", "mch", ["K01499"]), ("CO2 reduction", "mtd", ["K00319"]),
    ("CO2 reduction", "mer", ["K00320"]),
    ("H2 uptake", "mvhA", ["K14126"]), ("H2 uptake", "mvhD", ["K14127"]),
    ("H2 uptake", "mvhG", ["K14128"]),
    ("H2 uptake", "frhA", ["K00440"]), ("H2 uptake", "frhB", ["K00441"]),
    ("H2 uptake", "frhD", ["K00442"]), ("H2 uptake", "frhG", ["K00443"]),
    ("Hdr", "hdrA", ["K03388"]), ("Hdr", "hdrB", ["K03389"]), ("Hdr", "hdrC", ["K03390"]),
    ("Hdr", "hdrD", ["K08264"]), ("Hdr", "hdrE", ["K08265"]),
    ("Acetate", "cdhA", ["K00192"]), ("Acetate", "cdhB", ["K00195"]),
    ("Acetate", "cdhC", ["K00193"]), ("Acetate", "cdhD", ["K00194"]),
    ("Acetate", "cdhE", ["K00197"]),
    ("Acetate", "ackA", ["K00925"]), ("Acetate", "pta", ["K00625", "K13788"]),
    ("Acetate", "acs", ["K01895"]),
    ("Energy conservation", "rnfA", ["K03617"]), ("Energy conservation", "rnfB", ["K03616"]),
    ("Energy conservation", "rnfC", ["K03615"]), ("Energy conservation", "rnfD", ["K03614"]),
    ("Energy conservation", "rnfE", ["K03613"]), ("Energy conservation", "rnfG", ["K03612"]),
    ("Energy conservation", "echA", ["K14086"]), ("Energy conservation", "echB", ["K14087"]),
    ("Energy conservation", "echC", ["K14088"]), ("Energy conservation", "echD", ["K14089"]),
    ("Energy conservation", "echE", ["K14090"]), ("Energy conservation", "echF", ["K14091"]),
    ("Energy conservation", "fpo/nuo",
     [f"K{n:05d}" for n in range(22158, 22173)] + [f"K{n:05d}" for n in range(330, 344)]),
    ("Methyl", "mtaA", ["K14080"]), ("Methyl", "mtaB", ["K04480"]), ("Methyl", "mtaC", ["K14081"]),
    ("Methyl", "mtmB", ["K16176"]), ("Methyl", "mtmC", ["K16177"]),
    ("Methyl", "mtbA", ["K14082"]), ("Methyl", "mtbB", ["K16178"]), ("Methyl", "mtbC", ["K16179"]),
    ("Methyl", "mttB", ["K14083"]), ("Methyl", "mttC", ["K14084"]),
    ("Methyl", "pylB", ["K16180"]), ("Methyl", "pylC", ["K16181"]),
]
GENE_KOS = {g: kos for _, g, kos in MARKERS}
ALL_KOS = sorted({k for _, _, ks in MARKERS for k in ks})
FPO_KOS = set(GENE_KOS["fpo/nuo"])
METHYL_PAIRS = {"methanol (mtaBC)": ("mtaB", "mtaC"), "MMA (mtmBC)": ("mtmB", "mtmC"),
                "DMA (mtbBC)": ("mtbB", "mtbC"), "TMA (mttBC)": ("mttB", "mttC")}
ANY = {"KO+Pfam", "KO (no Pfam)", "KO only", "Pfam only"}
CONCORDANT = {"KO+Pfam", "KO (no Pfam)"}

EVID_ORDER = ["KO+Pfam", "KO (no Pfam)", "KO only", "Pfam only", "absent"]
EVID_COLOR = {"KO+Pfam": "#1B6B7A", "KO (no Pfam)": "#5b9aa5", "KO only": "#b9d7dc",
              "Pfam only": "#e8b04b", "absent": "#ffffff"}
GUILD_ORDER = ["Methylotrophic", "Acetoclastic", "Multi-pathway", "Hydrogenotrophic", "Unassigned"]
GUILD_COLORS = {"Acetoclastic": "#B84A39", "Hydrogenotrophic": "#1B6B7A",
                "Methylotrophic": "#3F7D58", "Multi-pathway": "#4A5878",
                "Unassigned": "#718096"}
CONF_COLOR = {"High": "#2f6b3a", "Medium": "#b07d12", "Medium (taxonomy)": "#b07d12",
              "Low": "#a33a2a"}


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
        d = pd.read_csv(f[0], sep="\t", usecols=["gene_callers_id", "contig", "KOfam",
                                                 "KOfam (ACCESSION)", "Pfam", "Pfam (ACCESSION)"])
        d["MAG"] = mag
        parts.append(d)
    gc = pd.concat(parts, ignore_index=True)
    gc["kos"] = gc["KOfam (ACCESSION)"].map(lambda x: set(split(x)))
    gc["pfs"] = gc["Pfam (ACCESSION)"].map(lambda x: {p.split(".")[0] for p in split(x)})
    return gc, summ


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
        gene = next(gn for gn, kos in GENE_KOS.items() if ko in kos)
        rows.append({
            "gene": gene, "KO": ko, "KOfam_name": name[0][0] if name else "(not found)",
            "n_genes_with_KO": len(g), "n_MAGs_with_KO": g.MAG.nunique(),
            "expected_Pfams": "; ".join(f"{p} {pf_name.get(p, '')} ({c[p] / len(g):.0%})"
                                        for p in sorted(exp, key=lambda p: -c[p])),
            "diagnostic_Pfams": "; ".join(diag),
            "Pfam_specificity": "; ".join(f"{p}: {c[p]}/{pf_total[p]} genes carry this KO"
                                          for p in exp),
        })
    return pd.DataFrame(rows), expected, diag_map


# ------------------------------------------------------------------------------ evidence
def gene_evidence(g, expected, diag_map):
    ev = {}
    no_ko = g.kos.map(lambda s: len(s - {""}) == 0)
    for gene, kos in GENE_KOS.items():
        kos = set(kos)
        with_ko = g[g.kos.map(lambda s: bool(s & kos))]
        if len(with_ko):
            exp = set().union(*(expected[k] for k in kos))
            if not exp:
                ev[gene] = "KO (no Pfam)"
            elif any(s & exp for s in with_ko.pfs):
                ev[gene] = "KO+Pfam"
            else:
                ev[gene] = "KO only"
            continue
        diag = {p for p, ks in diag_map.items() if ks & kos}
        ev[gene] = "Pfam only" if (g.pfs.map(lambda s: bool(s & diag)) & no_ko).any() else "absent"
    return ev


def fpo_count(g, expected, tier):
    genes = g[g.kos.map(lambda s: bool(s & FPO_KOS))]
    found = set()
    for kos, pfs in zip(genes.kos, genes.pfs):
        for k in kos & FPO_KOS:
            if tier == "any" or not expected[k] or pfs & expected[k]:
                found.add(k)
    return len(found)


def counts(ev, ok):
    has = lambda gname: ev[gname] in ok
    n = lambda genes: sum(has(x) for x in genes)
    return dict(
        mcr=n(["mcrA", "mcrB", "mcrG"]),
        mtr=n(["mtrA", "mtrB", "mtrC", "mtrD", "mtrE", "mtrF", "mtrG", "mtrH"]),
        cdh=n(["cdhA", "cdhB", "cdhC", "cdhD", "cdhE"]),
        rnf=n(["rnfA", "rnfB", "rnfC", "rnfD", "rnfE", "rnfG"]),
        ech=n(["echA", "echB", "echC", "echD", "echE", "echF"]),
        co2=n(["fwdA", "fwdB", "fwdC", "ftr", "mch", "mtd", "mer"]),
        mvh_hdr=n(["mvhA", "mvhD", "mvhG", "hdrA", "hdrB", "hdrC"]),
        frh=n(["frhA", "frhB", "frhD", "frhG"]),
        hdr=n(["hdrA", "hdrB", "hdrC", "hdrD", "hdrE"]),
        ack_pta=has("ackA") and has("pta"), acs=has("acs"),
        pairs=[k for k, (a, b) in METHYL_PAIRS.items() if has(a) and has(b)],
    )


def pathways(c, fpo_n, genus):
    aceto = c["cdh"] >= 3 and ((c["ack_pta"] and (c["rnf"] >= 2 or c["ech"] >= 2)) or
                               (c["acs"] and (fpo_n >= FPO_MIN or c["rnf"] >= 2)))
    hydro = (c["co2"] >= 3 and (c["mvh_hdr"] >= 3 or c["frh"] >= 2)
             and genus not in NOT_HYDROGENOTROPHIC)
    methyl = len(c["pairs"]) >= 1 and c["hdr"] >= 1
    return [p for p, v in (("Methylotrophic", methyl), ("Acetoclastic", aceto),
                           ("Hydrogenotrophic", hydro)) if v]


def guild_of(paths):
    return "Multi-pathway" if len(paths) > 1 else paths[0] if paths else None


# ------------------------------------------------------------------------------ main
def main():
    os.makedirs(OUTD, exist_ok=True)
    print("Reading gene-call tables ...")
    gc, summ = load_gene_calls()
    kmap, expected, diag_map = build_ko_pfam_map(gc)
    kmap.to_csv(f"{OUTD}/methanogen_screen_KO_Pfam_map.csv", index=False)
    qual = summ.set_index("bin_name_in_KO_tables")[["percent_completion", "percent_redundancy"]]

    tax = pd.read_csv(GTDB_AR, sep="\t", usecols=["user_genome", "classification"])
    tax["Genus"] = (tax.classification.str.extract(r"g__([^;]+)")[0]
                    .fillna("Unclassified").replace("", "Unclassified"))
    tax["excluded_lineage"] = tax.classification.map(
        lambda c: next((e for e in EXCLUDED_TAXA if e in str(c)), ""))

    rows, long_rows, excluded = [], [], []
    for t in tax.itertuples():
        g = gc[gc.MAG == t.user_genome]
        if not len(g):
            continue
        ev = gene_evidence(g, expected, diag_map)
        c_any, c_con = counts(ev, ANY), counts(ev, CONCORDANT)
        if t.excluded_lineage:
            if c_any["mcr"]:
                excluded.append({"MAG_ID": t.user_genome, "excluded_by": t.excluded_lineage,
                                 "GTDB": t.classification, "mcr": f"{c_any['mcr']}/3",
                                 "mtr": f"{c_any['mtr']}/8"})
            continue
        if not (t.Genus in GENUS_FALLBACK_GUILD or c_any["mcr"] > 0):
            continue

        fpo_any, fpo_con = fpo_count(g, expected, "any"), fpo_count(g, expected, "concordant")
        p_any = pathways(c_any, fpo_any, t.Genus)
        p_con = pathways(c_con, fpo_con, t.Genus)
        guild = guild_of(p_any)
        if guild:
            source = "Genes (KO+Pfam)" if guild_of(p_con) == guild else "Genes (incl. KO-only/Pfam-only)"
        elif t.Genus in GENUS_FALLBACK_GUILD:
            guild, source = GENUS_FALLBACK_GUILD[t.Genus], "Genus fallback"
        else:
            guild, source = "Unassigned", "Unassigned"

        core_ok = c_con["mcr"] >= 2 and c_con["mtr"] >= 4
        if source == "Genes (KO+Pfam)" and core_ok:
            conf = "High"
        elif source.startswith("Genes"):
            conf = "Medium"
        elif source == "Genus fallback":
            conf = "Medium (taxonomy)"
        else:
            conf = "Low"

        flags = []
        if c_any["mcr"] == 0:
            flags.append("no mcrABG (retained by genus)")
        elif c_con["mcr"] < 2:
            flags.append(f"mcr {c_con['mcr']}/3 concordant")
        if c_con["mtr"] < 4:
            flags.append(f"mtr {c_con['mtr']}/8 concordant")
        if source == "Genus fallback":
            flags.append("no pathway rule met")
        pf_only = [x for x, e in ev.items() if e == "Pfam only"]
        ko_only = [x for x, e in ev.items() if e == "KO only"]
        if pf_only:
            flags.append("Pfam-only: " + ",".join(pf_only))
        if ko_only:
            flags.append("KO-only: " + ",".join(ko_only))

        row = {
            "MAG_ID": t.user_genome, "Genus": t.Genus, "GTDB_Classification": t.classification,
            "completion_pct": round(qual.percent_completion.get(t.user_genome, float("nan")), 1),
            "redundancy_pct": round(qual.percent_redundancy.get(t.user_genome, float("nan")), 1),
            "Guild": guild, "Classification_Source": source, "Guild_Confidence": conf,
            "Detected_Pathways": " + ".join(p_any) or "None",
            "Detected_Pathways_KO+Pfam": " + ".join(p_con) or "None",
            "mcr": f"{c_con['mcr']}/3", "mtr": f"{c_con['mtr']}/8",
            "cdh": f"{c_any['cdh']}/5", "co2_core": f"{c_any['co2']}/7",
            "mvh_hdr": f"{c_any['mvh_hdr']}/6", "frh": f"{c_any['frh']}/4",
            "hdr": f"{c_any['hdr']}/5", "fpo_nuo_KOs": fpo_any,
            "rnf": f"{c_any['rnf']}/6", "ech": f"{c_any['ech']}/6",
            "ack+pta": c_any["ack_pta"], "acs": c_any["acs"],
            "methyl_pairs": "; ".join(c_any["pairs"]),
            "pyl_genes": ";".join(x for x in ("pylB", "pylC") if ev[x] != "absent"),
            "flags": "; ".join(flags),
        }
        rows.append(row)
        for gene, e in ev.items():
            long_rows.append({"MAG_ID": t.user_genome, "Genus": t.Genus, "Guild": guild,
                              "gene": gene, "KOs": ";".join(GENE_KOS[gene]), "evidence": e})

    res = pd.DataFrame(rows)
    res["k"] = res.Guild.map(GUILD_ORDER.index)
    res = res.sort_values(["k", "Genus", "MAG_ID"]).drop(columns="k")
    res.to_csv(f"{OUTD}/methanogen_screen_KO_Pfam_classification.csv", index=False)
    longdf = pd.DataFrame(long_rows)
    longdf.to_csv(f"{OUTD}/methanogen_screen_marker_evidence_long.csv", index=False)
    pd.DataFrame(excluded).to_csv(f"{OUTD}/methanogen_screen_excluded_mcr_MAGs.csv", index=False)

    pd.set_option("display.width", 250)
    pd.set_option("display.max_colwidth", 70)
    cols = ["MAG_ID", "Genus", "completion_pct", "Guild", "Guild_Confidence", "mcr", "mtr",
            "methyl_pairs"]
    print(res[cols].to_string(index=False))
    print("\nGuild x confidence:")
    print(pd.crosstab(res.Guild, res.Guild_Confidence))
    if excluded:
        print("\nmcr-carrying MAGs removed by the lineage filter:")
        print(pd.DataFrame(excluded)[["MAG_ID", "excluded_by", "mcr", "mtr"]].to_string(index=False))
    heatmap(longdf, res)
    print(f"\nWrote outputs to {OUTD}")


def heatmap(longdf, res):
    mags = list(res.MAG_ID)
    blocks = []
    for blk, gene, _ in MARKERS:
        if not blocks or blocks[-1][0] != blk:
            blocks.append([blk, []])
        blocks[-1][1].append(gene)
    genes = [g for _, gs in blocks for g in gs]
    xpos, x = {}, 0
    for _, gs in blocks:
        for g in gs:
            xpos[g] = x
            x += 1
        x += 0.6
    ev = longdf.set_index(["MAG_ID", "gene"]).evidence
    rr = res.set_index("MAG_ID")

    fig, ax = plt.subplots(figsize=(x * 0.21 + 8, len(mags) * 0.27 + 2.6))
    for i, m in enumerate(mags):
        for g in genes:
            e = ev[(m, g)]
            ax.add_patch(Rectangle((xpos[g], i), 0.86, 0.86, facecolor=EVID_COLOR[e],
                                   edgecolor="#d0d4da" if e == "absent" else "none", lw=0.5))
    ax.set_xlim(-0.3, x + 14)
    ax.set_ylim(len(mags) + 0.2, -2.6)
    ax.set_xticks([xpos[g] + 0.43 for g in genes])
    ax.set_xticklabels(genes, rotation=90, fontsize=7.5)
    ax.set_yticks([i + 0.43 for i in range(len(mags))])
    ax.set_yticklabels([f"{rr.Genus[m]}  {m}" for m in mags], fontsize=7.5)
    for t, m in zip(ax.get_yticklabels(), mags):
        t.set_color(GUILD_COLORS[rr.Guild[m]])
    for blk, gs in blocks:
        x0, x1 = xpos[gs[0]], xpos[gs[-1]] + 0.86
        ax.plot([x0, x1], [-0.5, -0.5], color="#4a4f57", lw=1)
        ax.text((x0 + x1) / 2, -0.8, blk, ha="center", va="bottom", fontsize=8, color="#333")
    cx = {"guild": x + 0.3, "conf": x + 7.0}
    ax.text(cx["guild"], -0.8, "Guild", fontsize=8, va="bottom")
    ax.text(cx["conf"], -0.8, "Confidence", fontsize=8, va="bottom")
    for i, m in enumerate(mags):
        ax.text(cx["guild"], i + 0.43, rr.Guild[m], va="center", fontsize=7.5,
                color=GUILD_COLORS[rr.Guild[m]])
        c = rr.Guild_Confidence[m]
        ax.text(cx["conf"], i + 0.43, c, va="center", fontsize=7.5, color=CONF_COLOR[c],
                fontweight="bold")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    handles = [Patch(facecolor=EVID_COLOR[e], edgecolor="#d0d4da", label=e) for e in EVID_ORDER]
    ax.legend(handles=handles, title="Evidence on the same gene", loc="upper left",
              bbox_to_anchor=(0, -0.16), ncol=5, frameon=False, fontsize=8, title_fontsize=8.5)
    ax.set_title("Methanogen screen: marker genes by KOfam and Pfam evidence, guild and "
                 "confidence", fontsize=10, loc="left", pad=6)
    for ext in ("png", "svg"):
        fig.savefig(f"{OUTD}/methanogen_screen_evidence_heatmap.{ext}", dpi=300,
                    bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
```

</details>
