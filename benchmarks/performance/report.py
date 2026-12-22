"""Generate summary.csv and the five-page vector report from saved samples."""
import csv
from functools import partial
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.lib.pagesizes import A4
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas

from summary import COMMITS, ROOT, saving, summarize

DATA = ROOT / "data"
OUT = ROOT.parents[1] / "output" / "pdf" / "EPANET-RS-performance.pdf"
LABELS = [
    "Original solver", "Optimize INP parsing", "Build matrix by column",
    "Reuse Cholesky traversal", "Precompute link data", "Reuse report buffers",
    "Share first factorization", "Reuse periodic reports", "Batch pipe coefficients",
    "Simplify sparse rows", "Pair reports with SIMD", "Remove dead ends",
    "Condense series paths",
]
with (DATA / "accuracy.csv").open() as f:
    ERR = {(int(r["days"]), r["stage"], r["mode"], r["reference"], r["field"]): r
           for r in csv.DictReader(f)}


# All geometry uses points from the top left of an A4 page.
W, H = A4
L, R = 36, W - 36
INK, DIM, GRID, WASH = "#142D40", "#475F70", "#CBD8DE", "#F0F5F7"
SEQ, PAR, C = "#2357A2", "#007267", "#994411"
FONT, BOLD = "Helvetica", "Helvetica-Bold"
fonts = Path("/System/Library/Fonts/Supplemental")
if (fonts / "Arial.ttf").exists() and (fonts / "Arial Bold.ttf").exists():
    FONT, BOLD = "Arial", "ArialBold"
    for alias, file in [(FONT, "Arial.ttf"), (BOLD, "Arial Bold.ttf")]:
        pdfmetrics.registerFont(TTFont(alias, str(fonts / file)))


def text(x, y, value, size=9, color=INK, bold=False, align="left", width=None):
    value = str(value)
    font = BOLD if bold else FONT
    if width and pdfmetrics.stringWidth(value, font, size) > width:
        raise ValueError(f"Text too long at {x},{y}: {value}")
    pdf.setFillColor(HexColor(color))
    pdf.setFont(font, size)
    fn = {"left": pdf.drawString, "right": pdf.drawRightString, "center": pdf.drawCentredString}
    fn[align](x, H-y, value)


def line(x1, y1, x2, y2, color=GRID, weight=0.55):
    pdf.setStrokeColor(HexColor(color))
    pdf.setLineWidth(weight)
    pdf.line(x1, H-y1, x2, H-y2)


def rect(x, y, w, h, color):
    pdf.setFillColor(HexColor(color))
    pdf.rect(x, H-y-h, w, h, fill=1, stroke=0)


def paragraph(x, y, value, width, size=10, leading=14, color=DIM):
    current = ""
    for word in value.split():
        trial = (current + " " + word).strip()
        if pdfmetrics.stringWidth(trial, FONT, size) > width:
            text(x, y, current, size, color)
            current = word
            y += leading
        else:
            current = trial
    text(x, y, current, size, color)
    return y


def page(n, title, section):
    text(L, 34, "EPANET-RS   /   PERFORMANCE", 9, PAR, True)
    text(R, 34, section.upper(), 8.5, DIM, True, "right")
    line(L, 44, R, 44, INK, 0.9)
    text(L, 80, title, 24, INK, True, width=R-L)
    line(L, 789, R, 789)
    text(L, 806, "benchmark.inp    /    Apple M2 Pro    /    Release builds", 8.5, DIM)
    text(R, 806, f"{n}   /   5", 9, INK, True, "right")


def overview_panel(days, y):
    is_one = days == 1
    text(L, y, "One day" if is_one else "Five days", 14, INK, True)
    runs = len(SAMPLES[days, "C", "collect"])
    text(R, y, f"{days*96+1} reports    /    {runs} runs per variant    /    median ms",
         9, DIM, False, "right")
    rows = [
        ("EPANET 2.3.5", "C", "collect", C),
        ("EPANET, no collection", "C", "no-output", DIM),
        ("Original RS, sequential", "00", "seq", SEQ),
        ("Original RS, parallel", "00", "par", PAR),
        ("Final RS, sequential", "12", "seq", SEQ),
        ("Final RS, parallel", "12", "par", PAR),
    ]
    mx = max(M[days, s, m][2] for _, s, m, _ in rows)
    ref = M[days, "C", "collect"][2]
    cols = [302, 354, 418, 482, R-5]
    rect(L, y+10, R-L, 20, WASH)
    text(L+5, y+23, "Version", 8.5, DIM, True)
    text(161, y+23, "Solve time", 8.5, DIM, True)
    for x, v in zip(cols, ["Read", "Init", "Solve", "Total", "vs EPANET"]):
        text(x, y+23, v, 8.5, DIM, True, "right")
    for j, (name, s, m, color) in enumerate(rows):
        yy = y+46+23*j
        vals = M[days, s, m]
        text(L+5, yy, name, 9.2, INK, s=="12", width=117)
        rect(161, yy-7, 92*vals[2]/mx, 6, color)
        for k, (x, v) in enumerate(zip(cols, vals)):
            text(x, yy, f"{v:,.2f}", 9.2, INK, k==2, "right")
        ratio = f"{ref/vals[2]:.2f}×" if m != "no-output" else "-"
        text(cols[-1], yy, ratio, 9.2, color, True, "right")
        line(L, yy+7, R, yy+7)


def overview():
    page(1, "Hydraulic performance by optimization", "Results")
    seq, par = [M[1, "C", "collect"][2]/M[1, "12", m][2] for m in ("seq","par")]
    paragraph(L, 106, f"On the one-day simulation, EPANET-RS solved the network {seq:.2f}× as fast as "
              f"EPANET 2.3.5 sequentially and {par:.2f}× as fast with 10 workers. Both libraries retained "
              "all heads, flows and demands in memory. Neither wrote result files during timing.",
              R-L, 11, 15, INK)
    overview_panel(1, 173)
    overview_panel(5, 379)
    text(L, 589, "How to read the comparison", 13, INK, True)
    paragraph(L, 609, "Read includes the INP file and network construction. Init prepares the hydraulic "
              "solver. Solve includes hydraulic simulation and in-memory results. Total is the median "
              "of each run’s three phases added together. The speed ratio compares solve time with "
              "EPANET collecting results. The extra EPANET row measures the cost without collection.", R-L)
    text(L, 674, "Why five days differ", 12, INK, True)
    paragraph(L, 693, "The five-day input repeats the same 96 pattern intervals. From step 07 onward, "
              "parallel runs solve one cycle and copy the repeated reports. Sequential EPANET and "
              "EPANET-RS solve every step. The five-day parallel ratio applies to this repeating workload.", R-L)
    rect(L, 739, 2, 34, C)
    paragraph(L+10, 751, "Sequential results stayed within tolerance against EPANET. "
              "About 2.2% of parallel flow values differed beyond tolerance, including before optimization. "
              "See page 5 for the checks.", R-L-10, 9.7, 13, INK)
    pdf.showPage()


def trace(days, phase, x, w, top, height):
    series = [[M[days, s, mode][phase] for s in COMMITS] for mode in ("seq","par")]
    ref = M[days, "C", "collect"][phase]
    limit = max([ref] + series[0] + series[1])
    step = next(v for v in (1, 2, 5, 8, 10, 20, 50, 100, 200, 225, 250, 500, 1000, 1100, 1250, 2000, 5000) if 4*v >= limit)
    title = ["Input reading", "Initialization", "Hydraulic solve"][phase]
    text(x, top-14, title, 10.5, INK, True)
    left = x + 26
    right = x+w-3
    scale = lambda v: top+height*(1-v/(4*step))
    for j in range(5):
        y = scale(j*step)
        line(left, y, right, y)
        text(left-5, y+2.6, f"{j*step}", 7.4, DIM, False, "right")
    px = lambda j: left+j*(right-left)/12
    pdf.setDash(3, 2)
    line(left, scale(ref), right, scale(ref), C, 1)
    pdf.setDash()
    for points, color in zip(series, (SEQ, PAR)):
        for j in range(1, 13):
            line(px(j-1), scale(points[j-1]), px(j), scale(points[j]), color, 1.4)
        for j, val in enumerate(points):
            pdf.setFillColor(HexColor(color))
            pdf.circle(px(j), H-scale(val), 1.85, stroke=0, fill=1)
    for j in range(0, 13, 2):
        text(px(j), top+height+13, f"{j:02}", 7.5, DIM, False, "center")


def target_phase(i):
    return 0 if i == 1 else 1 if i == 2 else 2


def savings():
    page(2, "What each commit saved", "Change from previous step")
    paragraph(L, 106, "Bars show the percentage of time saved in the phase each commit targets. "
              "A bar left of zero means that phase took longer. Step 00 is the original EPANET-RS "
              f"solver ({COMMITS['00'][:7]}). Each commit builds on the one above it.", R-L, 10.5, 14)
    for x, name, color in [(L,"Sequential",SEQ),(150,"Parallel",PAR)]:
        rect(x, 147, 18, 6, color)
        text(x+24,153,name,9,INK)
    text(L, 178, "Step and change", 9.5, INK, True)
    panels = [(1, 233), (5, 404)]
    for days, x in panels:
        text(x, 178, "One day" if days == 1 else "Five days", 10.5, INK, True)
        for k in (-20, 0, 20, 40, 60, 80):
            vert = x + (20+k)*1.12
            line(vert,202,vert,662, DIM if k==0 else GRID, 0.7 if k==0 else 0.4)
            text(vert,196,f"{k}%",7.3,DIM,False,"center")
    for i, stage in enumerate(list(COMMITS)[1:], 1):
        y = 221 + (i-1)*38.4
        text(L, y-1, stage, 9.5, DIM, True)
        text(L+23, y-1, LABELS[i], 9.5, INK, True, width=158)
        phase = target_phase(i)
        name = ["Read", "Init", "Solve"][phase]
        text(L+23, y+11, f"{COMMITS[stage][:7]}   /   {name}", 8, DIM)
        for days, x in panels:
            zero = x + 20*1.12
            for offset, mode, color in [(-9, "seq", SEQ), (2, "par", PAR)]:
                value = gain(days, stage, mode, phase)
                w = value * 1.12
                rect(zero+min(0,w), y+offset, abs(w), 7, color)
                text(x+150, y+offset+6.6, f"{value:+.1f}%", 8.5, color, False, "right")
        line(L, y+18, R, y+18, GRID, 0.4)
    text(L, 695, "Which gains carry over?", 12, INK, True)
    paragraph(L, 714, "Reusing the sparse traversal and preparing link data once saved time in both modes. "
              "Pairing reports with SIMD helped parallel runs. Copying repeated reports made a large "
              "difference only for the five-day input. Combining series paths more than offset the "
              "parallel slowdown from removing dead ends.", R-L, 9.8, 13.5, INK)
    paragraph(L, 769, "Steps 07, 10 and 12 match perf-opt, perf-opt-simd and perf-opt-reduction respectively.", R-L, 9)
    pdf.showPage()


def detail(days):
    one = days == 1
    page(3 if one else 4, "One day, 97 reports" if one else "Five days, 481 reports",
         "Optimization steps")
    text(L, 104, "Median time in milliseconds by step. Lower is faster.", 10.5, DIM)
    for x, name, color in [(L,"Sequential",SEQ),(150,"Parallel",PAR),(244,"EPANET 2.3.5",C)]:
        if color == C:
            pdf.setDash(3, 2)
        line(x, 123, x+19, 123, color, 1.6)
        pdf.setDash()
        text(x+24, 126, name, 9, INK)
    for k in range(3):
        trace(days, k, L+k*178, 165, 165, 102)
    text(L, 312, "Time saved at each step", 13, INK, True)
    paragraph(L, 330, "Saving compares the highlighted phase with the previous commit. It uses read time for 01, "
              "initialization for 02, and solve time for 03-12. Negative values mean the phase took longer.",
              R-L, 9.4, 12.5)
    cols = [221, 261, 310, 351, 422, 461, 510, R-3]
    for x, width, name, color in [(187,168,"SEQUENTIAL",SEQ),(387,R-387,"PARALLEL",PAR)]:
        text(x+width/2, 365, name, 8.5, color, True, "center")
        line(x,370,x+width,370,color,1.1)
    rect(L, 375, R-L, 18, WASH)
    text(L+4, 387, "Step", 8, DIM, True)
    text(L+32, 387, "Change", 8, DIM, True)
    for x, name in zip(cols, ["Read","Init","Solve","Saving"]*2):
        text(x,387,name,8,DIM,True,"right")
    for i, stage in enumerate(COMMITS):
        yy = 408+i*21.2
        if not i or i == 12:
            rect(L,yy-13,R-L,20,"#F3F7F9")
        text(L+4, yy, stage, 8.7, DIM, True)
        text(L+32, yy, LABELS[i], 8.6, INK, i in [0,12], width=119)
        target = target_phase(i)
        for offset, mode, color in [(0,"seq",SEQ),(4,"par",PAR)]:
            for k, val in enumerate(M[days,stage,mode][:3]):
                highlight = k==target and i>0
                text(cols[offset+k], yy, f"{val:.2f}", 8.5, color if highlight else INK, highlight, "right")
            value = gain(days, stage, mode, target) if i else None
            label = "-" if not i else f"{value:+.1f}%"
            text(cols[offset+3], yy, label, 8.4, C if i and value < -3 else DIM, False, "right")
        line(L,yy+6.6,R,yy+6.6,GRID,0.35)
    text(L, 696, "What changed", 11.5, INK, True)
    if one:
        finding = ("The sparse solver and prepared link data cut sequential solve time substantially at steps 03 and 04. "
                   "Step 11 made the parallel solve slower on its own. Combining it with series path reduction "
                   "at step 12 produced the fastest parallel solve.")
    else:
        saving = gain(days, "07", "par", 2)
        finding = (f"Step 07 cut parallel solve time by {saving:.1f}% because 384 reports could be copied from "
                   "the first cycle. Step 12 reduced the matrix from 17,674 unknowns after dead-end removal to "
                   "2,026, while still reporting every original node and link.")
    paragraph(L,714,finding,R-L,9.5,13,INK)
    paragraph(L,761,"The order of runs was randomized. Small changes can reflect measurement noise, particularly "
              "when a commit only targets the other execution mode.", R-L, 9, 12)
    pdf.showPage()


def methods():
    page(5, "Method and numerical checks", "Benchmark design")
    text(L, 112, "One input, two durations", 12.5, INK, True)
    paragraph(L, 131, "The network has 25,742 nodes and 26,683 links. The only input change was the "
              "duration. Hydraulic and reporting intervals were both 15 minutes. Each variant ran once "
              "to warm the file cache and collect validation data, then in a fresh process in each "
              "randomized round. The charts show medians of nine one-day runs and five five-day runs.", R-L)
    paragraph(L, 198, "Apple M2 Pro, 10 cores, 16 GB, macOS 26.5. EPANET 2.3.5 used Apple Clang 17 "
              "with -O3. EPANET-RS used Rust 1.95.0 release builds and 10 Rayon workers in parallel mode.", R-L)
    text(L, 246, "Where the clocks start and stop", 12.5, INK, True)
    for i, (name, explanation) in enumerate([
        ("Read", "EN_open and Simulation::from_file each read the INP and construct the network. "
                 "The file cache was warm, so the times mainly reflect parsing and setup."),
        ("Init", "EN_openH and EN_initH with saving disabled prepare EPANET. EPANET-RS calls "
                 "initialize_hydraulics to prepare the matrix and initial state."),
        ("Solve", "EN_runH and EN_nextH advance the C solver. Bulk getters collect heads, flows and "
                  "demands. solve_hydraulics includes per-run preparation and the same result arrays."),
    ]):
        y = 269 + 42*i
        line(L, y-13, R, y-13)
        text(L, y, name, 10, INK, True)
        paragraph(L+56, y, explanation, R-L-56, 9.5, 13)
    line(L, 382, R, 382)
    paragraph(L, 400, "The timed runs exclude process startup, CLI work, water quality, report files, output "
              "serialization, validation and cleanup. The extra C control omits result storage and bulk getters.", R-L, 9.5, 13)
    text(L, 448, "How closely did the final results agree?", 12.5, INK, True)
    paragraph(L, 467, "Each row compares step 12 with EPANET or with the same mode of step 00. The table "
              "shows maximum absolute differences and the number of flow values outside tolerance.", R-L, 9.5, 13)
    rect(L, 494, R-L, 19, WASH)
    text(L+5, 507, "Run", 8.5, DIM, True)
    text(147, 507, "Reference", 8.5, DIM, True)
    for x, label in [(303, "Head (m)"), (388, "Flow (m³/h)"), (R-5, "Flows outside / checked")]:
        text(x, 507, label, 8.5, DIM, True, "right")
    for idx, (days, mode, ref) in enumerate((d, m, r) for d in (1, 5)
                                           for r in ("EPANET", "RS00") for m in ("seq", "par")):
        y = 527 + 17.5*idx
        def error(field):
            return ERR[days, "12", mode, ref, field]
        head, flow = error("head"), error("flow")
        outside = int(flow["outside_tolerance"])
        label = "sequential" if mode == "seq" else "parallel"
        text(L+5, y, ("1 day" if days == 1 else "5 days") + ", " + label, 9)
        text(147, y, "EPANET" if ref == "EPANET" else "RS step 00", 9)
        for x, field in [(303,head), (388,flow)]:
            v = float(field["max_abs"])
            text(x, y, f"{v:.3e}" if v < 1e-4 else f"{v:.6f}", 9, INK, False, "right")
        text(R-5, y, f"{outside:,} / {int(flow['count']):,}", 9, C if outside else INK,
             bool(outside), "right")
        line(L, y+5, R, y+5, GRID, 0.8 if idx==3 else 0.4)
    paragraph(L, 679, "The tolerance is 0.01 + 0.001 × max(|a|, |b|) in the reported units. All heads and "
              "junction demands passed. The EPANET comparison excludes eight reservoir demands because "
              "the libraries define them differently. All steps passed against their own step 00 mode.", R-L, 9.5, 13)
    paragraph(L, 735, "Sequential solves start from the preceding result. Parallel reports start from time zero. "
              "The difference in flows was present at step 00, with 57,209 one-day values and 286,054 "
              "five-day values outside tolerance against EPANET.", R-L, 9.5, 13, INK)
    pdf.showPage()


if __name__ == "__main__":
    SAMPLES, M = summarize(DATA)
    gain = partial(saving, M)
    OUT.parent.mkdir(parents=True, exist_ok=True)
    pdf = canvas.Canvas(str(OUT), pagesize=A4, invariant=1)
    pdf.setTitle("EPANET-RS hydraulic performance by optimization")
    pdf.setAuthor("EPANET-RS")
    pdf.setCreator("benchmarks/performance/report.py")
    pdf.setSubject("Comparison with EPANET 2.3.5 on benchmark.inp over one and five days")
    overview()
    savings()
    detail(1)
    detail(5)
    methods()
    pdf.save()
