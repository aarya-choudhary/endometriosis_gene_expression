"""Draw the observed four-study intersection from archived gene-list counts and CSV rows.

The original four per-study CSV exports were not retained. Their gene counts
were recorded in the interactive R output, while the saved intersection CSVs
let us independently check the central and directional counts. Pairwise and
three-way set regions are unavailable, so this figure does not invent a Venn.
"""

from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = Path(__file__).resolve().parents[1]
SERIES = ("GSE12768", "GSE25628", "GSE5108", "GSE11691")
# Recorded per-study approved-gene counts, in the original interactive R output.
PRIMARY_GENE_COUNTS = (2612, 928, 1469, 1171)


def audit_overlap(file_name, expected, higher, lower):
    rows = pd.read_csv(ROOT / "upload" / file_name)
    assert len(rows) == expected
    assert rows.approved_gene.is_unique and rows.approved_gene.notna().all()
    fc = rows[[f"{study}_logFC" for study in SERIES]].astype(float)
    p = rows[[f"{study}_P.Value" for study in SERIES]].astype(float)
    assert (fc.abs() > 1).all().all()
    assert ((p > 0) & (p < 0.05)).all().all()
    up = (fc > 0).all(axis=1)
    down = (fc < 0).all(axis=1)
    assert (int(up.sum()), int(down.sum())) == (higher, lower)
    return rows, int(up.sum()), int(down.sum()), int((~(up | down)).sum())


def rounded_box(ax, x, y, w, h, fill, edge=None, radius=0.02):
    box = FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.01,rounding_size={radius}",
                         transform=ax.transAxes, fc=fill, ec=edge or fill, lw=1)
    ax.add_patch(box)


def arrow(ax, x0, y0, x1, y1, color="#8295a2", width=1.25):
    ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>",
                                 mutation_scale=11, color=color, lw=width,
                                 transform=ax.transAxes, connectionstyle="arc3,rad=0"))


def build_figure():
    primary, up, down, discord = audit_overlap("four_series_primary_overlap_134.csv", 134, 86, 45)
    sensitivity, alt_up, alt_down, alt_discord = audit_overlap(
        "four_series_sensitivity_8v8_overlap_94.csv", 94, 74, 19)
    assert discord == 3 and alt_discord == 1
    assert set(primary.loc[~((primary[[f"{s}_logFC" for s in SERIES]] > 0).all(axis=1) |
                             (primary[[f"{s}_logFC" for s in SERIES]] < 0).all(axis=1)),
                           "approved_gene"]) == {"CELSR1", "HPGD", "PLA2G5"}
    fig, ax = plt.subplots(figsize=(10.3, 5.8), facecolor="white")
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    fig.subplots_adjust(left=.03, right=.97, top=.94, bottom=.05)
    ax.text(.025, .985, "Four studies: screened genes and their shared directions",
            ha="left", va="top", fontsize=14.0, weight="bold", color="#23364b", transform=ax.transAxes)
    ax.text(.025, .882, "Study gene totals", ha="left", fontsize=10.4,
            weight="bold", color="#526778", transform=ax.transAxes)
    ys=(.745,.602,.459,.316)
    for label,n,y in zip(SERIES,PRIMARY_GENE_COUNTS,ys):
        rounded_box(ax,.025,y,.245,.108,"#eaf0f5")
        ax.text(.043,y+.067,label,fontsize=11.5,weight="bold",color="#23364b",transform=ax.transAxes)
        ax.text(.043,y+.021,f"{n:,} approved genes",fontsize=9.8,color="#435b6b",transform=ax.transAxes)
        arrow(ax,.28,y+.054,.405,.532)
    ax.text(.445,.745,"Gene names present",ha="center",fontsize=10.4,
            color="#526778",transform=ax.transAxes)
    ax.text(.445,.715,"in all four lists",ha="center",fontsize=10.4,
            color="#526778",transform=ax.transAxes)
    rounded_box(ax,.362,.452,.187,.182,"#f5e4bd")
    ax.text(.455,.562,"134",ha="center",va="center",fontsize=28,weight="bold",
            color="#23364b",transform=ax.transAxes)
    ax.text(.455,.489,"shared genes",ha="center",fontsize=10.4,
            color="#344f61",transform=ax.transAxes)
    for target_y in (.671,.522,.372):
        arrow(ax,.555,.535,.659,target_y,"#647987",1.45)
    ax.text(.761,.766,"Direction across all four",ha="center",fontsize=10.4,
            weight="bold",color="#526778",transform=ax.transAxes)
    for y,n,label,fill in ((.616,86,"Higher in lesions","#f4d8dc"),
                           (.466,45,"Lower in lesions","#d9e9f5"),
                           (.316,3,"Direction disagrees","#ebedf0")):
        rounded_box(ax,.665,y,.275,.113,fill)
        ax.text(.692,y+.055,str(n),fontsize=19,weight="bold",va="center",
                color="#23364b",transform=ax.transAxes)
        ax.text(.755,y+.054,label,fontsize=9.7,va="center",
                color="#23364b",transform=ax.transAxes)
    rounded_box(ax,.032,.11,.916,.115,"#f2f5f7")
    ax.text(.053,.182,"Comparator check: GSE25628 8 lesions vs 8 patient eutopic samples",
            fontsize=10.3,weight="bold",color="#23364b",transform=ax.transAxes)
    ax.text(.053,.137,"380 GSE25628 genes  →  94 shared across four  →  74 higher + 19 lower + 1 disagreement",
            fontsize=9.4,color="#334e62",transform=ax.transAxes)
    ax.text(.025,.037,"Counts are genes, not probes. Screening used raw P < 0.05 and |logFC| > 1. Boxes are not area-scaled.",
            fontsize=8.25,color="#526778",transform=ax.transAxes)
    return fig


if __name__ == "__main__":
    fig=build_figure()
    out=ROOT / "figures/four_series_overlap_flow.png"
    fig.savefig(out,dpi=200,facecolor="white")
    plt.close(fig)
    print(out)
