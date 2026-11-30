"""Reproducible four-study and ACTA2 figures from archived rows and original arrays.

Two cohort panels have different measurement scales and are never pooled.
Per-study gene-set CSVs are missing; full-overlap CSVs support the heatmap and
comparator transition without inventing unavailable partial Venn regions.
"""

import csv
import gzip
import hashlib
import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "analysis"
FIGURES = ROOT / "figures"
SERIES = ["GSE12768", "GSE25628", "GSE5108", "GSE11691"]
HIGH = "#a93750"
LOW = "#307da6"
GRAY = "#9da8b0"


def overlap(name, expected, up, down):
    data = pd.read_csv(ROOT / "upload" / name)
    assert len(data) == expected and data.approved_gene.is_unique
    assert data.approved_gene.notna().all()
    fc = data[[f"{s}_logFC" for s in SERIES]].astype(float)
    pv = data[[f"{s}_P.Value" for s in SERIES]].astype(float)
    assert np.isfinite(fc.values).all() and (fc.abs() > 1).all().all()
    assert ((pv > 0) & (pv < .05)).all().all()
    above, below = (fc > 0).all(axis=1), (fc < 0).all(axis=1)
    assert (int(above.sum()), int(below.sum())) == (up, down)
    assert (data.loc[above, "direction"] == "higher in lesions").all()
    assert (data.loc[below, "direction"] == "lower in lesions").all()
    result = data.copy()
    result["group"] = np.select([above, below], [0, 1], default=2)
    return result


def heatmap(primary):
    data = primary.sort_values(["group", "approved_gene"], kind="stable").reset_index(drop=True)
    matrix = np.sign(data[[f"{s}_logFC" for s in SERIES]].to_numpy(dtype=float))
    assert (matrix != 0).all() and (data.group.value_counts().sort_index().tolist() == [86, 45, 3])
    discord = data.loc[data.group == 2, "approved_gene"].tolist()
    assert set(discord) == {"CELSR1", "HPGD", "PLA2G5"}
    fig, ax = plt.subplots(figsize=(8.2, 5.15), facecolor="white")
    fig.subplots_adjust(left=.24, right=.68, top=.85, bottom=.13)
    color = ListedColormap([LOW, HIGH])
    ax.imshow(matrix, cmap=color, norm=BoundaryNorm([-1.5, 0, 1.5], 2),
              interpolation="nearest", aspect="auto")
    ax.set_xticks(range(4), SERIES, rotation=25, ha="right", fontsize=10)
    special = ["ACTA2", "MYH11"]
    indices = [data.index[data.approved_gene == gene][0] for gene in special]
    ax.set_yticks(indices, special, fontsize=10, fontweight="bold")
    ax.tick_params(axis="y", length=0, pad=7)
    for boundary in [85.5, 130.5]:
        ax.axhline(boundary, color="white", linewidth=3)
    ax.set_xlim(-.5, 3.5)
    ax.set_title("Four-study direction agreement: all 134 shared genes", loc="left",
                 fontsize=12, fontweight="bold", color="#263849", pad=13)
    legend = [Patch(fc=HIGH, label="Lesion higher"), Patch(fc=LOW, label="Lesion lower")]
    fig.legend(handles=legend, loc="lower left", bbox_to_anchor=(.70,.02), ncol=1, frameon=False,
               fontsize=9.3)
    fig.text(.71,.77,"Three conflicting genes",fontsize=11,fontweight="bold",color="#263849")
    for i,gene in enumerate(discord):
        row=data.loc[data.approved_gene==gene].iloc[0]
        pattern="  ".join("+" if row[f"{s}_logFC"]>0 else "−" for s in SERIES)
        fig.text(.71,.70-i*.12,gene,fontsize=10.3,fontweight="bold",color="#263849")
        fig.text(.71,.66-i*.12,pattern,fontsize=11,color="#445768",family="DejaVu Sans Mono")
    fig.text(.71,.275,"Symbols follow column order.\nColors show direction only,\nnot effect size or adjusted\nsignificance.",
             fontsize=9.15,linespacing=1.5,color="#516373")
    return fig


def source_rows(path, probe_ids, expected_accessions, source_sha):
    assert hashlib.sha256(path.read_bytes()).hexdigest() == source_sha
    hits = {}
    with gzip.open(path, "rt") as handle:
        for line in handle:
            if line.strip() == "!series_matrix_table_begin":
                break
        rows = csv.reader(handle, delimiter="\t")
        header = next(rows)
        assert header[0] == "ID_REF" and header[1:] == expected_accessions
        for row in rows:
            if len(row) == 1 and row[0] == "!series_matrix_table_end":
                break
            if row[0] in probe_ids:
                assert row[0] not in hits
                hits[row[0]] = np.asarray(row[1:], dtype=float)
    assert set(hits) == set(probe_ids)
    assert all(np.isfinite(v).all() for v in hits.values())
    return hits


def acta2_pairs():
    older = json.loads((OUT / "independent_nine_gene_validation_full.json").read_text())
    newer = json.loads((OUT / "GSE7305_ACTA2_locked_result.json").read_text())
    older_meta = older["paired_metadata"]
    old_accessions = [s for p in older_meta for s in (p["eutopic_sample"], p["lesion_sample"])]
    old_gene = next(g for g in older["primary_median_centered"]["gene_results"] if g["gene"] == "ACTA2")
    assert len(older_meta) == 18 and old_gene["probes"] == ["A_23_P150053"]
    old_row = source_rows(ROOT / "upload/GSE37837_series_matrix.txt.gz", old_gene["probes"],
                          old_accessions, older["source_sha256"]["GSE37837_series_matrix.txt.gz"])
    offsets = np.array([older["sample_median_offsets"][accession] for accession in old_accessions])
    old_signal = old_row[old_gene["probes"][0]] - offsets
    old_eu, old_les = old_signal[::2], old_signal[1::2]
    for k,p in enumerate(older_meta):
        assert np.isclose(old_les[k]-old_eu[k], old_gene["pair_differences"][p["subject"]], atol=1e-9)
    assert int(sum(old_les > old_eu)) == 15

    new_meta = newer["patients"]
    new_accessions = [p["lesion_accession"] for p in new_meta] + [p["eutopic_accession"] for p in new_meta]
    assert len(new_meta) == 10 and len(newer["fixed_probes"]) == 3
    new_rows = source_rows(ROOT / "upload/GSE7305_series_matrix.txt.gz",newer["fixed_probes"],
                           new_accessions, newer["source_sha256"]["GSE7305_series_matrix.txt.gz"])
    new_signal = np.median(np.log2(np.stack([new_rows[p] for p in newer["fixed_probes"]])),axis=0)
    new_les, new_eu = new_signal[:10], new_signal[10:]
    for k,p in enumerate(new_meta):
        assert np.isclose(new_les[k]-new_eu[k],
                          newer["primary_unmodified_after_log2"]["patient_paired_log2_differences"][p["id"]],
                          atol=1e-9)
    assert int(sum(new_les > new_eu)) == 10
    return (old_eu,old_les),(new_eu,new_les)


def acta2_pair_figure():
    cohorts=acta2_pairs()
    fig,axes=plt.subplots(1,2,figsize=(10.2,4.35),facecolor="white")
    fig.subplots_adjust(left=.09,right=.98,bottom=.20,top=.79,wspace=.35)
    titles=["GSE37837 · secondary ACTA2 check · 15/18 higher",
            "GSE7305 · prespecified ACTA2 test · 10/10 higher"]
    units=["Deposited intensity after array median centering\n(native signal units)",
           "Log2 microarray signal\n(three-probe median)"]
    for ax,(eu,les),title,unit in zip(axes,cohorts,titles,units):
        for y0,y1 in zip(eu,les):
            color=HIGH if y1>y0 else LOW
            ax.plot([0,1],[y0,y1],marker="o",markersize=3.2,lw=1.0,alpha=.55,color=color)
        ax.plot([0,1],[np.median(eu),np.median(les)],color="#192d3c",lw=2.4,
                marker="D",markersize=6,label="group medians")
        ax.set(xlim=(-.16,1.16),xticks=[0,1],xticklabels=["Patient eutopic","Own lesion"])
        ax.set_ylabel(unit,fontsize=9.2)
        ax.set_title(title,fontsize=10.1,fontweight="bold",loc="left",pad=10)
        ax.grid(axis="y",color="#e9edf0",lw=.7)
        ax.spines[["top","right"]].set_visible(False)
    fig.suptitle("ACTA2 within-patient comparisons in two separate cohorts",x=.09,ha="left",
                 fontsize=13.6,fontweight="bold",color="#263849")
    fig.text(.09,.045,"Each line is one patient; red rises and blue falls. Panels have different assays and units; compare directions, not vertical distances.",
             fontsize=8.8,color="#526475")
    return fig


def comparator_figure(primary,sensitivity):
    a=set(primary.loc[primary.group<2,"approved_gene"])
    b=set(sensitivity.loc[sensitivity.group<2,"approved_gene"])
    retained=a&b;lost=a-b;added=b-a
    assert (len(a),len(b),len(retained),len(lost),len(added)) == (131,93,88,43,5)
    assert added=={"CHL1","DMD","EN2","FAM107A","ITGBL1"}
    fig,ax=plt.subplots(figsize=(9.6,4.35),facecolor="white")
    fig.subplots_adjust(left=.085,right=.985,top=.81,bottom=.28)
    ax.set_xlim(0,155);ax.set_ylim(-.15,1.75)
    ax.barh([1.15,.36],[88,88],height=.45,color="#476887",label="Retained in both")
    ax.barh(1.15,43,left=88,height=.45,color="#aeb8c0",label="Lost in 8/8")
    ax.barh(.36,5,left=88,height=.45,color="#218d84",label="New in 8/8")
    ax.text(44,1.15,"88 retained",va="center",ha="center",color="white",fontsize=11,fontweight="bold")
    ax.text(109.5,1.15,"43 lost",va="center",ha="center",color="#273843",fontsize=10.5,fontweight="bold")
    ax.text(44,.36,"88 retained",va="center",ha="center",color="white",fontsize=11,fontweight="bold")
    ax.annotate("5 new",xy=(90.5,.36),xytext=(105,.43),fontsize=10,ha="left",
                arrowprops={"arrowstyle":"->","lw":1,"color":"#218d84"},color="#125f57")
    ax.set_yticks([1.15,.36],["8/14 mixed  ·  131", "8/8 patient eutopic  ·  93"],fontsize=10.3)
    ax.tick_params(axis="y",length=0,pad=12)
    ax.set_xticks([0,40,80,120,150]);ax.set_xlabel("Four-study genes with consistent direction",fontsize=9.6)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.grid(axis="x",color="#e8ecef",zorder=0)
    ax.set_axisbelow(True)
    ax.set_title("Changing GSE25628's comparator changes the shared candidate list",
                 fontsize=12.6,fontweight="bold",loc="left",pad=13,color="#263849")
    fig.text(.085,.043,"New in 8/8: CHL1, DMD, EN2, FAM107A, ITGBL1. All 43 lost genes fail the 8/8 selected-gene screen; none reappears reversed.",
             fontsize=8.8,color="#526475")
    return fig


def build_all():
    first=overlap("four_series_primary_overlap_134.csv",134,86,45)
    second=overlap("four_series_sensitivity_8v8_overlap_94.csv",94,74,19)
    result={
        "four_series_direction_heatmap.png":heatmap(first),
        "ACTA2_two_cohort_paired_samples.png":acta2_pair_figure(),
        "GSE25628_comparator_gene_transition.png":comparator_figure(first,second),
    }
    for name,fig in result.items():
        fig.savefig(FIGURES/name,dpi=215,bbox_inches="tight",facecolor="white")
    return result


if __name__ == "__main__":
    figs=build_all()
    for name in figs:
        print(FIGURES/name)
        plt.close(figs[name])
