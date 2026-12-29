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
