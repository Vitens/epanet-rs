"""Rebuild the OWA example-network supplement from the saved measurements."""
from pathlib import Path
from statistics import median

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.lib.utils import simpleSplit
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen.canvas import Canvas

from summarize import summarize

HERE = Path(__file__).resolve().parent
OUT = HERE.parents[2] / "output/pdf/EPANET-RS-example-networks.pdf"
W, H = A4
L, R = 36, W - 36
INK, DIM, GRID, WASH = map(HexColor, ["#142D40", "#475F70", "#CBD8DE", "#EFF4F7"])
BLUE, GREEN, RUST = map(HexColor, ["#2357A2", "#007267", "#994411"])
FONT, BOLD = "Helvetica", "Helvetica-Bold"
fonts = Path("/System/Library/Fonts/Supplemental")
if (fonts / "Arial.ttf").exists() and (fonts / "Arial Bold.ttf").exists():
    FONT, BOLD = "Arial", "ArialBold"
    for alias, file in [(FONT, "Arial.ttf"), (BOLD, "Arial Bold.ttf")]:
        pdfmetrics.registerFont(TTFont(alias, str(fonts / file)))


def text(x, y, value, size=9, color=INK, bold=False, right=False, width=None):
    font = BOLD if bold else FONT
    if width and pdfmetrics.stringWidth(value, font, size) > width:
        raise ValueError(f"Too long for column at {x},{y}: {value}")
    pdf.setFillColor(color)
    pdf.setFont(font, size)
    (pdf.drawRightString if right else pdf.drawString)(x, H-y, value)


def paragraph(y, value, size=10, color=DIM):
    for line in simpleSplit(value, FONT, size, R-L):
        text(L, y, line, size, color)
        y += 1.36*size
    return y


def rule(y, color=GRID):
    pdf.setStrokeColor(color)
    pdf.setLineWidth(0.55)
    pdf.line(L, H-y, R, H-y)


def box(x, y, width, height, color=WASH):
    pdf.setFillColor(color)
    pdf.rect(x, H-y-height, width, height, stroke=0, fill=1)


def page(number, title, section):
    pdf.bookmarkPage(str(number))
    pdf.addOutlineEntry(title, str(number))
    text(L, 34, "EPANET-RS   /   PERFORMANCE", 9, GREEN, True)
    text(R, 34, "OWA EXAMPLES   /   "+section, 8.5, DIM, True, True)
    rule(44, INK)
    text(L, 80, title, 23, INK, True, width=R-L)
    rule(789)
    text(L, 806, "49a15bb    /    Apple M2 Pro    /    Single thread    /    Release builds", 8.5, DIM)
    text(R, 806, f"{number}   /   3", 9, INK, True, True)


def med(rows, key):
    return median(r[key] for r in rows)


def wins(rows, key):
    return sum(r[key] > 1 for r in rows)


def overview(rows, steady, extended):
    small = [r for r in rows if r["nodes"] < 20]
    middle = [r for r in rows if 20 <= r["nodes"] < 100]
    large = [r for r in rows if r["nodes"] >= 1000]
    page(1, "How well do the gains carry over?", "OVERVIEW")
    paragraph(106, f"EPANET-RS improved on the original Rust solver on all {len(rows)} passing files, with a median "
              f"solve speedup of {med(rows,'solve_vs_baseline'):.2f}×. It solved {wins(rows,'solve_vs_epanet')} of "
              f"{len(rows)} files faster than EPANET 2.3.5, including {wins(extended,'solve_vs_epanet')} of "
              f"{len(extended)} extended simulations. EPANET usually solved the smallest networks faster.", 10.8, INK)
    text(L, 172, "Median solve speedup by network size", 13, INK, True)
    for x, label, color in [(L,"vs EPANET 2.3.5",BLUE), (177,"vs original Rust",GREEN)]:
        box(x, 189, 16, 5, color)
        text(x+21, 195, label, 9)
    text(R, 195, "1× = equal solve time", 9, DIM, right=True)
    for i, (label, group) in enumerate([("2-19 nodes", small), ("20-99 nodes", middle),
                                        ("1,000+ nodes", large)]):
        y = 225+43*i
        text(L, y, label, 10, INK, True)
        text(L, y+13, f"{len(group)} files", 9, DIM)
        for j, (field, color) in enumerate([("solve_vs_epanet", BLUE), ("solve_vs_baseline", GREEN)]):
            value = med(group, field)
            box(156, y-8+j*14, 180*value, 9, color)
            text(162+180*value, y+j*14, f"{value:.2f}×", 9, color, True)
    pdf.setDash(2, 2)
    pdf.setStrokeColor(RUST)
    pdf.line(336, H-209, 336, H-332)
    pdf.setDash()
    text(336, 343, "1×", 8.5, RUST, True)
    text(L, 375, "Solve time and total time", 13, INK, True)
    cols = [230, 297, 361, 433, 502, R-4]
    box(L, 388, R-L, 20)
    text(L+4, 401, "Passing files", 8.5, DIM, True)
    for x, label in zip(cols, ["Files", "C solve", "RS solve", "Solve vs C", "Total vs C", "Wins¹"]):
        text(x, 401, label, 8.5, DIM, True, True)
    for i, (label, group) in enumerate([("Steady state", steady), ("Extended period", extended),
                                        ("All passing files", rows)]):
        y = 424+i*22
        text(L+4, y, label, 9.5, INK, i==2)
        vals = [str(len(group)), f"{med(group,'epanet_solve_us'):.2f}", f"{med(group,'current_solve_us'):.2f}",
                f"{med(group,'solve_vs_epanet'):.2f}×", f"{med(group,'total_vs_epanet'):.2f}×",
                f"{wins(group,'solve_vs_epanet')}/{len(group)}"]
        for x, value in zip(cols, vals):
            text(x, y, value, 9.5, INK, i==2, True)
        rule(y+6)
    paragraph(492, "¹ Files where EPANET-RS solved faster than EPANET (C). Times are medians in microseconds. "
              "Speedups are medians of the per-file ratios. Each file has equal weight.", 9)
    text(L, 538, "Where the time goes below 20 nodes", 12, INK, True)
    box(L, 549, R-L, 17)
    text(L+4, 561, "Median time (µs)", 8.5, DIM, True)
    for x, label, phase in zip([257, 351, 455, R-4], ["Read", "Initialize", "Solve", "Total"],
                               ["read", "init", "solve", "total"]):
        text(x, 561, label, 8.5, DIM, True, True)
        for i, key in enumerate(["epanet", "current"]):
            value = med(small, f"{key}_{phase}_us")
            text(x, 579+18*i, f"{value:.2f}", 9.2, INK, phase=="solve", True)
    for i, name in enumerate(["EPANET 2.3.5", "EPANET-RS"]):
        text(L+4, 579+18*i, name, 9.2)
        rule(585+18*i)
    paragraph(620, f"With input and initialization included, EPANET-RS was faster on {wins(rows,'total_vs_epanet')} "
              f"of {len(rows)} passing files. EPANET formats report text during setup even when output goes to "
              "/dev/null. Totals use per-run sums.", 9)
    text(L, 665, "Why benchmark.inp had a larger gain", 12, INK, True)
    paragraph(684, "The one-day benchmark measured a 6.60× solve speedup against EPANET. Reduction requires "
              "at least 256 unknown heads and an extended simulation. Every large example here is steady-state. "
              "The extended examples have at most 92 junctions. None can use reduced paths or ordered workers.", 9.6)
    paragraph(732, f"Relative to the version before the last three changes (c00e048), median solve speedup was "
              f"{med(rows,'solve_vs_prev'):.2f}×. Earlier optimizations account for most of the gain over the "
              "original Rust version (45f6740).", 9.6)
    text(L, 774, "All 56 files were timed. The six known validation failures appear separately on page 3.", 9, GREEN, True)
    pdf.showPage()


def table(top, rows, height=15):
    box(L, top, R-L, 18)
    text(L+4, top+12, "Input file", 8.3, DIM, True)
    cols = [176, 215, 272, 330, 388, 442, 496, R-4]
    labels = ["Nodes", "Reports", "C", "Original", "Current", "vs C", "vs orig.", "Total vs C"]
    for x, label in zip(cols, labels):
        text(x, top+12, label, 8.3, DIM, True, True)
    for i, row in enumerate(rows):
        y = top + 18 + height*i
        if i%2:
            box(L, y, R-L, height, HexColor("#F6F9FB"))
        baseline = y + height/2 + 3
        name = Path(row["file"]).name + (" *" if row["epanet_warning_mask"] else "")
        text(L+4, baseline, name, 8.4, width=100)
        times = [row[v+"_solve_us"] for v in ("epanet", "baseline", "current")]
        ratios = [row[k] for k in ("solve_vs_epanet", "solve_vs_baseline", "total_vs_epanet")]
        fields = [f"{row['nodes']:,}", str(row["reports"])]
        fields.extend(f"{v:,.2f}" if v < 1000 else f"{v:,.0f}" for v in times)
        fields.extend(f"{v:.2f}×" for v in ratios)
        for j, (x, value) in enumerate(zip(cols, fields)):
            color = (GREEN if ratios[0] > 1 else RUST) if j==5 else INK
            text(x, baseline, value, 8.5, color, j in (4,5), True, width=x-(cols[j-1] if j else 142)-3)
    rule(top+18+height*len(rows))


def steady_page(rows):
    page(2, "Steady-state results", "40 PASSING FILES")
    paragraph(104, "Median solve times in microseconds for EPANET 2.3.5 (C), original Rust (45f6740) and current Rust "
              "(49a15bb). Ratios above 1× favor current Rust. Total includes reading and initialization.", 9.7)
    table(141, rows, 14)
    clean = [r for r in rows if not r["epanet_warning_mask"]]
    paragraph(738, f"* EPANET returned a hydraulic warning and completed the run. Warning handling can add work. "
              f"For the {len(clean)} steady-state files without warnings, median solve speedup against C was "
              f"{med(clean, 'solve_vs_epanet'):.2f}×.", 9.2)
    pdf.showPage()


def extended_page(extended, ignored):
    page(3, "Extended simulations and exceptions", "VALIDATION")
    paragraph(104, "Solve times in microseconds. Reports start at time zero. "
              "Both libraries retained heads, flows and demands in memory. An asterisk marks an EPANET warning.", 9.7)
    text(L, 152, "Extended simulations that passed validation", 12, INK, True)
    table(165, extended, 17)
    text(L, 385, "Known failures excluded from the speedup summaries", 12, INK, True)
    table(398, ignored, 17)
    text(L, 548, "Why six files were excluded", 11.5, INK, True)
    paragraph(567, "The validate.yml checks passed on 50 files with no unexpected failures or timeouts. "
              "The check flagged one flow each on 2fcvs and exnet-3 and five on wolf-3. On exnet-3H, "
              "145 heads and 336 flows fell outside tolerance.", 9.6)
    paragraph(616, "The two identical Net3 inputs request an average. The validator stopped with an indexing error. "
              "Comparing all 361 raw hourly reports against EPANET 2.3.5 also showed 3,349 flow differences "
              "outside tolerance on each file. These were present in the original Rust solver.", 9.6)
    rule(661)
    text(L, 682, "Measurement and validation", 11.5, INK, True)
    paragraph(701, "Each file ran in 11 randomized rounds. Files under 1,000 nodes used the median of 15 fresh "
              "simulations per round after one warm-up. Timings exclude CLI work, result files and validation. "
              "The library benchmark used EPANET 2.3.5. The workflow used upstream revision 610d4eb.", 9.5)
    paragraph(751, "All three Rust versions returned identical values for all 56 files. See benchmarks/performance/"
              "examples for phase timings, numerical checks, source revisions and reproduction instructions.", 9.5)
    pdf.showPage()


if __name__ == "__main__":
    data = summarize(HERE)
    passed = [r for r in data if r["status"] == "pass"]
    ignored = [r for r in data if r["status"] == "ignored"]
    steady = [r for r in passed if r["reports"] == 1]
    extended = [r for r in passed if r["reports"] > 1]
    if (len(data), len(steady), len(extended), len(ignored)) != (56, 40, 10, 6):
        raise ValueError("This report describes the pinned OWA suite")
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pdf = Canvas(str(OUT), pagesize=A4, invariant=1)
    pdf.setTitle("EPANET-RS on the OWA example networks")
    pdf.setAuthor("EPANET-RS")
    overview(passed, steady, extended)
    steady_page(steady)
    extended_page(extended, ignored)
    pdf.save()
