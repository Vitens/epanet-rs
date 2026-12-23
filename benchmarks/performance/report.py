"""Generate summary.csv and the vector report from saved samples."""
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
    key = f"page-{n}"
    pdf.bookmarkPage(key)
    pdf.addOutlineEntry(title, key)
    text(L, 34, "EPANET-RS   /   PERFORMANCE", 9, PAR, True)
    heading, separator, revision = section.partition("   /   ")
    text(R, 34, heading.upper() + separator + revision, 8.5, DIM, True, "right")
    line(L, 44, R, 44, INK, 0.9)
    text(L, 80, title, 24, INK, True, width=R-L)
    line(L, 789, R, 789)
    text(L, 806, "benchmark.inp    /    Apple M2 Pro    /    Release builds", 8.5, DIM)
    text(R, 806, f"{n}   /   8", 9, INK, True, "right")


def overview_panel(days, y, current=False):
    is_one = days == 1
    text(L, y, "One day" if is_one else "Five days", 14, INK, True)
    if current:
        runs = LATEST[days, "final"]["runs"]
        variants = [("EPANET 2.3.5", "EPANET", C), ("Previous RS, 1 thread", "baseline", DIM),
                    ("Group paths", "grouped", SEQ), ("Use flow continuity", "continuity", SEQ),
                    ("Current RS, 1 thread", "final", SEQ), ("Current RS, 4 workers", "final-4", PAR)]
        rows = [(label, [float(LATEST[days, key][k]) for k in PHASES], color)
                for label, key, color in variants]
    else:
        runs = len(SAMPLES[days, "C", "collect"])
        variants = [("EPANET 2.3.5", "C", "collect", C), ("EPANET, no collection", "C", "no-output", DIM),
                    ("00, sequential", "00", "seq", SEQ), ("00, independent", "00", "par", PAR),
                    ("12, sequential", "12", "seq", SEQ), ("12, independent", "12", "par", PAR)]
        rows = [(label, M[days, key, mode], color) for label, key, mode, color in variants]
    text(R, y, f"{days*96+1} reports    /    {runs} runs per variant    /    median ms",
         9, DIM, False, "right")
    mx = max(v[2] for _, v, _ in rows)
    ref = rows[0][1][2]
    cols = [302, 354, 418, 482, R-5]
    rect(L, y+10, R-L, 20, WASH)
    text(L+5, y+23, "Version", 8.5, DIM, True)
    text(161, y+23, "Solve time", 8.5, DIM, True)
    for x, v in zip(cols, ["Read", "Init", "Solve", "Total", "vs EPANET"]):
        text(x, y+23, v, 8.5, DIM, True, "right")
    for j, (name, vals, color) in enumerate(rows):
        yy = y+46+23*j
        text(L+5, yy, name, 9.2, INK, j>=4, width=117)
        rect(161, yy-7, 92*vals[2]/mx, 6, color)
        for k, (x, v) in enumerate(zip(cols, vals)):
            text(x, yy, f"{v:,.2f}", 9.2, INK, k==2, "right")
        ratio = f"{ref/vals[2]:.2f}×" if current or j != 1 else "-"
        text(cols[-1], yy, ratio, 9.2, color, True, "right")
        line(L, yy+7, R, yy+7)


def records(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def measurements(folder):
    return {(int(row["days"]), row["variant"]): row for row in records(folder / "summary.csv")}


ORDERED = ROOT / "ordered"
SERIAL = ORDERED / "serial"
WORKERS = measurements(ORDERED)
LATEST = measurements(SERIAL)
TRIALS = records(SERIAL / "runs.csv")
CHECKS = {(int(r["days"]), r["variant"], r["reference"], r["field"]): r
          for r in records(SERIAL / "accuracy.csv")}
PHASES = ("read_ms", "init_ms", "solve_ms", "total_ms")


def ms(series, days, name):
    return float(series[days, name]["solve_ms"])


def reduction(series, days, old, new):
    return 100 * (1 - ms(series, days, new) / ms(series, days, old))


def dot(x, y, color, radius=3):
    pdf.setFillColor(HexColor(color))
    pdf.circle(x, H-y, radius, stroke=0, fill=1)


def guide(x1, y1, x2, y2, color=C):
    pdf.setDash(3, 2)
    line(x1, y1, x2, y2, color, 1)
    pdf.setDash()


def latest_results():
    page(1, "Hydraulic performance on benchmark.inp", "Ordered solves   /   03282bb")
    one = LATEST[1, "final"]
    solve = ms(LATEST, 1, "final")
    multi = ms(LATEST, 1, "final-4")
    paragraph(L, 106, f"EPANET-RS solved one day in {solve:.2f} ms on one thread and {multi:.2f} ms with four workers. "
              f"The single-thread solve took {reduction(LATEST, 1, 'baseline', 'final'):.1f}% less time than the previous "
              f"version and ran {float(one['epanet_over_solve']):.2f}× as fast as EPANET 2.3.5. Both Rust modes "
              "advanced every timestep in order and returned identical values.", R-L, 10.8, 15, INK)
    for days, y in [(1, 172), (5, 372)]:
        overview_panel(days, y, current=True)
    text(L, 575, "How often did the solve finish below 100 ms?", 13, INK, True)
    for x, name, color in [(L, "One thread", SEQ), (142, "Four workers", PAR)]:
        dot(x+3, 594, color)
        text(x+12, 597, name, 9.2)
    guide(266, 594, 284, 594)
    text(290, 597, "100 ms target", 9.2)
    text(R, 597, "One day   /   solve time in ms", 9, DIM, False, "right")
    # Show each timed run, including the slowest round in each mode.
    left, right = L+28, R-11
    py = lambda v: 701 - (v-60)*0.95
    for v in (60, 80, 100, 120, 140, 160):
        text(left-7, py(v)+3, v, 8, DIM, False, "right")
        if v == 100:
            guide(left, py(v), right, py(v))
        else:
            line(left, py(v), right, py(v))
    counts = []
    for mode, color in [("final", SEQ), ("final-4", PAR)]:
        trials = {int(r["round"]): int(r["solve_ns"])/1e6 for r in TRIALS
                  if r["days"] == "1" and r["variant"] == mode}
        counts.append(sum(t < 100 for t in trials.values()))
        for i, t in trials.items():
            x = left + (i-1)*(right-left)/(len(trials)-1)
            dot(x, py(t), color)
            if t == max(trials.values()):
                text(x+8, py(t)+3, f"{t:.2f}", 8.5, color, True)
            if mode == "final":
                text(x, 714, i, 8, DIM, False, "center")
    text(L, 714, "Run", 8, DIM)
    paragraph(L, 739, f"One thread finished below 100 ms in {counts[0]} of {one['runs']} runs and four workers in "
              f"{counts[1]} of {one['runs']}. The middle 50% of single-thread solves took "
              f"{float(one['solve_q1_ms']):.2f} to {float(one['solve_q3_ms']):.2f} ms. Including reading and initialization, "
              f"the median single-thread total was {float(one['total_ms']):.2f} ms. Each total uses the sum of all three "
              "phases in each run.",
              R-L, 9.6, 13, INK)
    pdf.showPage()


def single_thread():
    page(2, "What brought the solve below 100 ms?", "Single-thread changes")
    paragraph(L, 106, "The custom sparse solver, convergence settings and 15-minute report interval stayed the same. "
              "The three changes below reduced the work on individual pipes and junctions. "
              "Each saving compares solve time with the preceding revision in the same experiment.", R-L, 10.5, 14)
    rows = [("baseline", "c00e048", "Previous solver"),
            ("grouped", "181c9e6", "Group paths by length"),
            ("continuity", "dd3b55b", "Use flow continuity"),
            ("final", "03282bb", "Sum gradients directly")]
    text(L, 171, "Median solve time", 13, INK, True)
    text(R, 171, "One thread    /    milliseconds", 9, DIM, False, "right")
    for x, days, limit in [(207, 1, 135), (393, 5, 640)]:
        text(x, 193, "One day" if days == 1 else "Five days", 10, INK, True)
        text(x+161, 193, "Saved", 8.5, DIM, True, "right")
        for i, (name, commit, label) in enumerate(rows):
            y = 217+i*38
            value = ms(LATEST, days, name)
            if days == 1:
                line(L, y-15, R, y-15)
                text(L+3, y, label, 10, INK, True, width=160)
                text(L+3, y+13, commit, 8.7, DIM)
            rect(x, y-7, value / limit * 81, 11, SEQ if i else DIM)
            text(x+119, y+2, f"{value:.2f}", 9.4, INK, True, "right")
            saving_label = "-"
            if i:
                pct = reduction(LATEST, days, rows[i-1][0], name)
                saving_label = f"{pct:.1f}%"
            text(x+161, y+2, saving_label, 9.3, SEQ, True, "right")
    line(L, 354, R, 354)
    for x, days in [(207, 1), (393, 5)]:
        saved = ms(LATEST, days, "baseline") - ms(LATEST, days, "final")
        text(x+119, 373, f"{saved:.2f} ms", 9.5, INK, True, "right")
        text(x+161, 373, f"{reduction(LATEST, days, 'baseline', 'final'):.1f}%", 9.5, SEQ, True, "right")
    text(L+3, 373, "Total time saved", 10, INK, True)
    line(L, 384, R, 384, INK)
    explanations = [
        ("Group paths and prepare fixed terms",
         "Processing paths of equal length together makes the number of operations in each loop more "
         "predictable. The solver prepares the flow thresholds for pipes and constant valve gradients once, "
         "while preserving the order in which paths contribute to the matrix."),
        ("Calculate flows from demand",
         "Each pipe in a series carries the incoming flow minus upstream withdrawals. A dead-end branch "
         "carries its downstream demand after the first undamped iteration. The solver checks convergence "
         "on all links and reconstructs interior heads only after convergence."),
        ("Sum head loss gradients along each path",
         "The Darcy-Weisbach calculation now supplies the gradient and offset of the linearized head loss directly. "
         "That avoids taking a reciprocal for each pipe and reversing the operation when combining pipes into paths."),
    ]
    for i, (name, explanation) in enumerate(explanations):
        y = 416 + 82*i
        text(L, y, f"{i+1:02}", 11, SEQ, True)
        text(L+25, y, name, 11.6, INK, True)
        paragraph(L+25, y+18, explanation, R-L-25, 9.9, 13.5)
    line(L, 649, R, 649)
    text(L, 673, "Where the optimization applies", 12, INK, True)
    paragraph(L, 693, "This network has 25,734 unknown junction heads. Removing 8,060 dead ends and combining "
              "15,648 intermediate junctions leaves 2,026 heads in the matrix. Every original node and link still "
              "appears in the results.", R-L, 10, 14)
    paragraph(L, 745, "Reduction requires a suitable demand-driven network with passive links. Networks with tanks, "
              "controls or pressure-dependent demand use the standard sequential solver in ordered mode.", R-L, 9.6, 13)
    pdf.showPage()


def worker_study():
    page(3, "Sharing work within a timestep", "Earlier worker study   /   2e7d921")
    paragraph(L, 106, "Workers can evaluate different paths during the same hydraulic iteration. Each timestep starts "
              "from the previous converged solution. This study measured the worker count before the single-thread "
              "changes on page 2. The latest measurements cover one and four workers.", R-L, 10.5, 14)
    text(L, 167, "Solve time by worker count", 13, INK, True)
    text(R, 167, "One day    /    9 runs per count    /    median ms", 9, DIM, False, "right")
    left = L+31
    base = 335
    scale = lambda v: base-v*.95
    for tick in (0, 25, 50, 75, 100, 125, 150):
        line(left, scale(tick), R, scale(tick))
        text(left-7, scale(tick)+3, tick, 8, DIM, False, "right")
    for i, n in enumerate((1, 2, 3, 4, 5, 6, 8, 10)):
        x = left+(i+.5)*(R-left)/8
        value = ms(WORKERS, 1, f"ordered-{n}")
        color = PAR if n == 4 else SEQ
        rect(x-18, scale(value), 36, base-scale(value), color)
        text(x, base-10, f"{value:.2f}", 8.8, "#FFFFFF", True, "center")
        text(x, base+15, n, 9, INK, True, "center")
    line(left, scale(100), R, scale(100), "#FFFFFF", 2)
    guide(left, scale(100), R, scale(100))
    text((left+R)/2, scale(100)-7, "100 ms target", 9, C, True, "center")
    text((left+R)/2, base+31, "CPU workers", 9, DIM, False, "center")
    paragraph(L, 391, f"Four workers gave the lowest one-day median at {ms(WORKERS, 1, 'ordered-4'):.2f} ms. "
              f"Five workers took {ms(WORKERS, 1, 'ordered-5'):.2f} ms. The two middle 50% ranges overlapped. "
              "Each iteration still required a serial matrix solve. Only one and five workers were tested over five days.", R-L, 9.8, 13.5)
    text(L, 453, "Changes leading to ordered parallelism", 12.5, INK, True)
    rect(L, 466, R-L, 19, WASH)
    text(L+4, 479, "Revision", 8.5, DIM, True)
    text(106, 479, "Change", 8.5, DIM, True)
    for x, label in [(374, "1 day (ms)"), (419, "Saved"), (498, "5 days (ms)"), (R-4, "Saved")]:
        text(x, 479, label, 8.4, DIM, True, "right")
    rows = [("baseline", "9fe5ff6", "Custom solver, one thread"),
            ("patterns", "f373665", "Reuse demand pattern multipliers"),
            ("paths", "4765eaa", "Group paths and prepare pipe data"),
            ("ordered-5", "2e7d921", "Use five workers within each step")]
    for i, (name, commit, label) in enumerate(rows):
        y = 501 + i*22
        text(L+4, y, commit, 9, DIM)
        text(106, y, label, 9.4, INK, i==3)
        for days, x, sx in [(1, 374, 419), (5, 498, R-4)]:
            text(x, y, f"{ms(WORKERS, days, name):.2f}", 9.3, INK, True, "right")
            change = f"{reduction(WORKERS, days, rows[i-1][0], name):.1f}%" if i else "-"
            text(sx, y, change, 9, PAR, True, "right")
        line(L, y+7, R, y+7)
    paragraph(L, 594, "The last row includes the change from one to five workers. All ordered results matched "
              "9fe5ff6 exactly. The next study retimed this solver with one thread at c00e048. Its solve time "
              f"was {ms(LATEST, 1, 'baseline'):.2f} ms, compared with {ms(WORKERS, 1, 'ordered-1'):.2f} ms here.", R-L, 9.6, 13)
    line(L, 639, R, 639)
    text(L, 663, "Could the GPU help with pipe calculations?", 12, INK, True)
    paragraph(L, 683, "The Metal test suggests little benefit from moving pipe calculations alone to this GPU. "
              "Over 15 runs, 238 synchronized dispatches took a median 39.31 ms for synthetic pipe calculations "
              "and 39.11 ms for copying alone. Batching up to 32 independent dispatches took 2.78 ms, but each "
              "Newton iteration needs the preceding flow update.",
              R-L, 9.8, 13.5)
    paragraph(L, 746, "The test used single precision and excluded the sparse solve. The Metal compiler rejected "
              "double precision. These measurements cover dispatch and waiting costs for the isolated operation.", R-L, 9.4, 12.7)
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
    page(5, "What each commit saved", "Steps 01-12   /   ORIGINAL STUDY")
    paragraph(L, 106, "Bars show the percentage of time saved in the phase each commit targets. "
              "A bar left of zero means that phase took longer. Step 00 is the original EPANET-RS "
              f"solver ({COMMITS['00'][:7]}). Each commit builds on the one above it.", R-L, 10.5, 14)
    for x, name, color in [(L,"Sequential",SEQ),(150,"Independent",PAR)]:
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
              "Pairing independent reports with SIMD saved time. Copying repeated reports made a large "
              "difference only for the five-day input. Combining series paths more than offset the "
              "initial slowdown from removing dead ends.", R-L, 9.8, 13.5, INK)
    paragraph(L, 769, "Steps 07, 10 and 12 match perf-opt, perf-opt-simd and perf-opt-reduction respectively.", R-L, 9)
    pdf.showPage()


def detail(days):
    one = days == 1
    page(6 if one else 7, "One day, 97 reports" if one else "Five days, 481 reports",
         "Steps 00-12   /   ORIGINAL STUDY")
    text(L, 104, "Median time in milliseconds by step. Lower is faster.", 10.5, DIM)
    for x, name, color in [(L,"Sequential",SEQ),(150,"Independent",PAR),(244,"EPANET 2.3.5",C)]:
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
    for x, width, name, color in [(187,168,"SEQUENTIAL",SEQ),(387,R-387,"INDEPENDENT REPORTS",PAR)]:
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
                   "Removing dead ends slowed independent solves at step 11. Combining series paths at step 12 "
                   "more than recovered that loss.")
    else:
        saving = gain(days, "07", "par", 2)
        finding = (f"Step 07 cut independent solve time by {saving:.1f}% because 384 reports could be copied from "
                   "the first cycle. Step 12 reduced the matrix from 17,674 unknowns after dead-end removal to "
                   "2,026, while still reporting every original node and link.")
    paragraph(L,714,finding,R-L,9.5,13,INK)
    paragraph(L,761,"The order of runs was randomized. Small changes can reflect measurement noise, particularly "
              "when a commit only targets the other execution mode.", R-L, 9, 12)
    pdf.showPage()


def historical_overview():
    page(4, "The original optimization series", "Steps 00-12   /   OVERVIEW")
    paragraph(L, 106, "The first study compared sequential solves with independent reports on 10 workers. "
              "Independent reports start from time zero. Over five days, they reuse 384 reports from the first "
              "pattern cycle. The ordered solves on pages 1-3 calculate every step from the preceding solution.",
              R-L, 10.5, 14)
    overview_panel(1, 171)
    overview_panel(5, 369)
    text(L, 568, "How closely did step 12 agree?", 12.5, INK, True)
    flow = ERR[1, "12", "par", "EPANET", "flow"]
    missed = 100 * int(flow["outside_tolerance"]) / int(flow["count"])
    paragraph(L, 586, f"Against EPANET, {missed:.2f}% of independent one-day flows exceeded tolerance. This difference "
              "was present at step 00. The table shows maximum absolute errors. Step 00 uses the same mode as the run.",
              R-L, 9.4, 12.5)
    rows = []
    for days in (1, 5):
        for ref in ("EPANET", "RS00"):
            for mode in ("seq", "par"):
                name = ("1 day" if days == 1 else "5 days") + (", sequential" if mode == "seq" else ", independent")
                errors = [ERR[days, "12", mode, ref, f] for f in ("head", "flow")]
                rows.append((name, "EPANET" if ref == "EPANET" else "RS step 00", *errors))
    accuracy_table(607, rows, 16.7)
    pdf.showPage()


def accuracy_table(top, rows, height):
    rect(L, top, R-L, 19, WASH)
    text(L+5, top+13, "Run", 8.5, DIM, True)
    text(156, top+13, "Reference", 8.5, DIM, True)
    for x, label in [(311, "Head (m)"), (398, "Flow (m³/h)"), (R-5, "Flows outside / checked")]:
        text(x, top+13, label, 8.5, DIM, True, "right")
    for idx, (name, ref, head, flow) in enumerate(rows):
        y = top + 19 + height * (idx+0.69)
        text(L+5, y, name, 9, width=110)
        text(156, y, ref, 9, width=84)
        for x, field in [(311, head), (398, flow)]:
            v = float(field["max_abs"])
            value = "0" if v == 0 else (f"{v:.3e}" if v < 1e-4 else f"{v:.6f}")
            text(x, y, value, 9, INK, False, "right")
        outside = int(flow["outside_tolerance"])
        text(R-5, y, f"{outside:,} / {int(flow['count']):,}", 9, C if outside else INK,
             bool(outside), "right")
        bottom = top+19+(idx+1)*height
        line(L, bottom, R, bottom, GRID, 0.9 if idx+1 == len(rows)//2 else 0.4)


def methods():
    page(8, "Method and numerical checks", "Benchmark design")
    text(L, 112, "One input, three experiments", 12.5, INK, True)
    paragraph(L, 131, "The network has 25,742 nodes and 26,683 links. Only the duration changed. Both hydraulic "
              "and reporting intervals were 15 minutes. Each variant ran once for validation and warm-up. Timed "
              "rounds used fresh processes in randomized order, one process at a time.", R-L, 9.9, 13.5)
    paragraph(L, 184, "The original and worker studies used nine one-day rounds each. The latest study used 15. "
              "All three used five rounds for five days. We kept every sample, including the 25.97 s EPANET solve "
              "in round 13 of the latest one-day study. Each comparison uses its own measured baseline.",
              R-L, 9.9, 13.5)
    text(L, 243, "What the library timers include", 12.5, INK, True)
    for i, (name, explanation) in enumerate([
        ("Read", "EN_open and Simulation::from_file each read the INP and construct the network. The file "
                 "cache was warm, so the times mainly reflect parsing and setup."),
        ("Init", "EN_openH and EN_initH with saving disabled prepare EPANET. EPANET-RS calls "
                 "initialize_hydraulics to prepare the matrix and initial state."),
        ("Solve", "EN_runH and EN_nextH advance the C solver. Bulk getters collect heads, flows and demands. "
                  "EPANET-RS includes per-run preparation, worker creation when needed and the same result arrays."),
    ]):
        y = 267 + 42*i
        line(L, y-13, R, y-13)
        text(L, y, name, 10, INK, True)
        paragraph(L+56, y, explanation, R-L-56, 9.5, 12.5)
    line(L, 379, R, 379)
    paragraph(L, 398, "Timing excludes process startup, CLI work, water quality, result files, serialization, validation "
              "and cleanup. Speed ratios use EPANET solve times with collection. The extra control on page 4 skips "
              "result storage and bulk getters.", R-L, 9.5, 13)
    text(L, 448, "Numerical agreement at 03282bb", 12.5, INK, True)
    paragraph(L, 467, "Columns show maximum absolute differences. The one-thread and four-worker results matched "
              "exactly. Changing how the solver calculates flows and gradients introduced small rounding differences "
              "relative to c00e048. All comparisons below passed.", R-L, 9.7, 13)
    rows = []
    for days in (1, 5):
        for name, ref, label in [("final", "EPANET", "EPANET 2.3.5"),
                                 ("final", "baseline", "RS c00e048"),
                                 ("final-4", "final", "RS one thread")]:
            run = ("1 day" if days == 1 else "5 days") + (", one thread" if name == "final" else ", four workers")
            rows.append((run, label, CHECKS[days, name, ref, "head"], CHECKS[days, name, ref, "flow"]))
    accuracy_table(506, rows, 19)
    paragraph(L, 660, "A value passes if |a - b| is at most 0.01 + 0.001 × max(|a|, |b|) in the reported units. "
              "Junction demands matched exactly. Comparisons with EPANET exclude eight reservoir demands because "
              "the two libraries define them differently. Rust-to-Rust comparisons include them.", R-L, 9.6, 13)
    line(L, 704, R, 704)
    text(L, 724, "Builds and source data", 10.5, INK, True)
    paragraph(L, 742, "Apple M2 Pro, 10 cores, 16 GB, macOS 26.5. EPANET 2.3.5 used Apple Clang 17.0.0. "
              "EPANET-RS used Rust 1.95.0 release builds. See benchmarks/performance/README.md for the data, "
              "build instructions and links to both follow-up studies.", R-L, 9.5, 12.5)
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
    latest_results()
    single_thread()
    worker_study()
    historical_overview()
    savings()
    detail(1)
    detail(5)
    methods()
    pdf.save()
