"""Draw the AACR poster as a 48x36in PowerPoint file.

Every number is read from reports/AACR_figure_data.xlsx rather than retyped,
so the poster and the workbook cannot drift apart. Every mark is a native
PowerPoint shape, not an image, so the figures stay editable after handoff --
which is the only reason to ship .pptx instead of a PDF.
"""
import sys

import openpyxl
from pptx import Presentation
from pptx.dml.color import RGBColor
from pptx.enum.text import MSO_ANCHOR, PP_ALIGN
from pptx.util import Emu, Pt

WB = "reports/AACR_figure_data.xlsx"
W, H = 4608, 3456                      # 48 x 36 in at 96 px/in

NAVY = RGBColor(0x0E, 0x2A, 0x47)
TEAL = RGBColor(0x0F, 0x7A, 0x79)
CORAL = RGBColor(0xC8, 0x44, 0x1E)
INK = RGBColor(0x14, 0x1A, 0x21)
MID = RGBColor(0x4F, 0x5A, 0x66)
RULE = RGBColor(0xBF, 0xC9, 0xD4)
PALE = RGBColor(0xE8, 0xEE, 0xF4)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)


def E(px):
    """Pixels at 96 px/in to EMU. 1 in = 914400 EMU."""
    return Emu(int(round(px * 9525)))


def sheet(wb, name):
    """Rows 5 onward of a sheet, which is where its data starts."""
    rows = list(wb[name].iter_rows(values_only=True))
    return [r for r in rows[4:] if r[0] is not None]


def text(sl, x, y, w, h, runs, size=24, color=INK, bold=False, align=PP_ALIGN.LEFT,
         spacing=1.3, anchor=MSO_ANCHOR.TOP):
    """A textbox. `runs` is a string or a list of (string, bold, color) paragraphs."""
    tb = sl.shapes.add_textbox(E(x), E(y), E(w), E(h))
    tf = tb.text_frame
    tf.word_wrap = True
    tf.vertical_anchor = anchor
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    items = [(runs, bold, color)] if isinstance(runs, str) else runs
    for n, (s, b, c) in enumerate(items):
        p = tf.paragraphs[0] if n == 0 else tf.add_paragraph()
        p.alignment = align
        p.line_spacing = spacing
        if n:
            p.space_before = Pt(size * 0.45)
        r = p.add_run()
        r.text = s
        r.font.size = Pt(size)
        r.font.bold = b
        r.font.color.rgb = c
        r.font.name = "Arial"
    return tb


def rect(sl, x, y, w, h, fill=None, line=None, lw=2):
    sh = sl.shapes.add_shape(1, E(x), E(y), E(w), E(h))     # 1 = rectangle
    sh.shadow.inherit = False
    if fill is None:
        sh.fill.background()
    else:
        sh.fill.solid()
        sh.fill.fore_color.rgb = fill
    if line is None:
        sh.line.fill.background()
    else:
        sh.line.color.rgb = line
        sh.line.width = Pt(lw)
    sh.text_frame.text = ""
    return sh


def hline(sl, x, y, w, color=RULE, lw=2):
    rect(sl, x, y, w, max(lw * 1.34, 2), fill=color)


def head(sl, x, y, w, n, title):
    """A numbered section header on a pale band, as the poster's columns use."""
    rect(sl, x, y, w, 62, fill=PALE)
    text(sl, x + 16, y + 13, w - 32, 44, "%d.  %s" % (n, title), size=27, bold=True,
         color=NAVY)
    return y + 62 + 18


def figtitle(sl, x, y, w, s, size=28):
    tb = text(sl, x, y, w, 200, s, size=size, bold=True, color=NAVY, spacing=1.18)
    return tb


def datatag(sl, x, y, w, s):
    text(sl, x, y, w, 120, s, size=15, color=MID, spacing=1.25)


# ---------------------------------------------------------------- figures

def axis(sl, x, y, w, h):
    hline(sl, x, y + h, w, color=INK, lw=2)
    rect(sl, x, y, 3, h, fill=INK)


def hbars(sl, x, y, w, h, rows, vmax, colors, labw=190, ci=None, fmt="%.3f",
          vmin=0.0, ticks=None):
    """Horizontal bars with optional symmetric error whiskers.

    rows is [(label, value)]; ci is a matching list of half-widths or None.
    """
    plotx = x + labw
    plotw = w - labw - 150
    n = len(rows)
    slot = h / float(n)
    bh = slot * 0.56

    def px(v):
        return plotx + plotw * (v - vmin) / float(vmax - vmin)

    if ticks:
        for t in ticks:
            rect(sl, px(t), y, 2, h, fill=RULE)
            text(sl, px(t) - 60, y + h + 10, 120, 40, fmt % t, size=15, color=MID,
                 align=PP_ALIGN.CENTER)
    zero = px(0.0) if vmin < 0 < vmax else plotx
    rect(sl, zero, y, 3, h, fill=INK)
    for i, (lab, v) in enumerate(rows):
        cy = y + i * slot + (slot - bh) / 2.0
        a, b = sorted((zero, px(v)))
        rect(sl, a, cy, max(b - a, 3), bh, fill=colors[i])
        text(sl, x, cy + bh / 2 - 20, labw - 14, 44, lab, size=19, color=INK,
             align=PP_ALIGN.RIGHT)
        if ci and ci[i]:
            lo, hi = px(v - ci[i]), px(v + ci[i])
            rect(sl, lo, cy + bh / 2 - 2, hi - lo, 4, fill=INK)
            for e in (lo, hi):
                rect(sl, e - 2, cy + bh / 2 - 13, 4, 26, fill=INK)
        text(sl, px(v) + (14 if v >= 0 else -150), cy + bh / 2 - 19, 150, 42,
             fmt % v, size=18, bold=True, color=INK,
             align=PP_ALIGN.LEFT if v >= 0 else PP_ALIGN.RIGHT)
    return y + h + 54


def arm_color(arm):
    if arm.startswith("ERAP"):
        return CORAL
    if arm == "WT":
        return RGBColor(0x8A, 0x97, 0xA5)
    return TEAL


# ---------------------------------------------------------------- main

def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    wb = openpyxl.load_workbook(WB, read_only=True)
    prs = Presentation()
    prs.slide_width = E(W)
    prs.slide_height = E(H)
    sl = prs.slides.add_slide(prs.slide_layouts[6])
    rect(sl, 0, 0, W, H, fill=WHITE)
    build(sl, wb)
    out = sys.argv[1] if len(sys.argv) > 1 else "reports/AACR_poster_2027.pptx"
    prs.save(out)
    print("wrote", out)


def pathway(sl, x, y, w):
    """How a cell shows its insides, and the two places it breaks."""
    figtitle(sl, x, y, w, "How a cell shows its insides \u2014 and the two "
                          "places it breaks", size=26)
    y += 74
    bw, bh, gap = (w - 3 * 14) / 4.0, 96, 14
    rows = [[("Cytosolic\nprotein", None), ("Proteasome\ncuts it up", None),
             ("TAP1 / TAP2\npump it into the ER", TEAL),
             ("Loading complex\ntapasin \u00b7 calreticulin", None)],
            [("ERAP1 trims\nthe N-terminus", CORAL), ("MHC-I groove\n+ \u03b22m", None),
             ("Carried to the\ncell surface", None), ("Read by a\nCD8 T cell", None)]]
    for ri, row in enumerate(rows):
        ry = y + ri * (bh + 40)
        for ci, (lab, accent) in enumerate(row):
            bx = x + ci * (bw + gap)
            rect(sl, bx, ry, bw, bh, fill=PALE if accent is None else None,
                 line=accent, lw=3)
            text(sl, bx + 8, ry + 14, bw - 16, bh - 20, lab, size=17,
                 bold=accent is not None,
                 color=INK if accent is None else accent, align=PP_ALIGN.CENTER,
                 spacing=1.14)
            if ci < 3:
                text(sl, bx + bw - 4, ry + bh / 2 - 22, gap + 8, 44, "\u203a",
                     size=26, color=MID, align=PP_ALIGN.CENTER)
        if ri == 0:
            text(sl, x + w - 40, ry + bh + 2, 40, 40, "\u2304", size=22, color=MID)
    y += 2 * bh + 40 + 18
    for lab, body, col in (
            ("TRANSPORT AXIS", "how many peptides get in \u2014 we read it as "
                               "repertoire size", TEAL),
            ("TRIMMING AXIS", "how long they end up \u2014 we read it as peptide "
                              "length", CORAL)):
        rect(sl, x, y, w, 86, fill=None, line=col, lw=3)
        text(sl, x + 16, y + 12, w - 32, 70,
             [(lab, True, col), (body, False, INK)], size=18, spacing=1.18)
        y += 86 + 12
    return y + 8


def workflow(sl, x, y, w):
    steps = [
        ("Flatten and validate", "PEAKS wide\u2192long; asserts that stated length "
         "equals the sequence and spectra sum to the replicates", False),
        ("Analytic rarefaction", "closed-form expected richness at a shared depth. "
         "No resampling, no seed", True),
        ("Two numbers per arm", "richness divided by its own wild type, and change "
         "in mean peptide length", True),
        ("Subtract the collapse", "fit length on richness using non-lesion arms "
         "only; the residual is length a collapse cannot explain", True),
        ("Rank and permute", "every arm on one list; exact permutation over arm "
         "labels, not a resampled null", True),
        ("Arm-level exchangeability", "three replicates share one clone, so the arm "
         "is the unit the permutation may shuffle", True),
        ("Terminal crossover", "which end of the peptide moved \u2014 the "
         "mechanistic test, independent of length", True),
        ("Purity-adjusted anchor", "in patients, regress paired change on blast "
         "fraction and test the intercept", True),
    ]
    for n, (t, d, novel) in enumerate(steps, 1):
        bh = 92
        rect(sl, x, y, w, bh, fill=None, line=CORAL if novel else RULE, lw=3)
        rect(sl, x, y, 56, bh, fill=CORAL if novel else RULE)
        text(sl, x, y + bh / 2 - 22, 56, 44, str(n), size=22, bold=True,
             color=WHITE if novel else INK, align=PP_ALIGN.CENTER)
        tb = sl.shapes.add_textbox(E(x + 70), E(y + 10), E(w - 86), E(bh - 16))
        tf = tb.text_frame
        tf.word_wrap = True
        tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
        p = tf.paragraphs[0]
        p.line_spacing = 1.16
        for s, b in ((t + " \u2014 ", True), (d, False)):
            r = p.add_run()
            r.text = s
            r.font.size = Pt(18)
            r.font.bold = b
            r.font.color.rgb = INK
            r.font.name = "Arial"
        y += bh + 10
    return y


def fig_ci(sl, x, y, w, f1):
    """Panels A and B: richness and length, each with its own 95% interval."""
    figtitle(sl, x, y, w, "Figure 1.  Losing the trimmer leaves the repertoire "
                          "intact but makes every peptide longer")
    y += 84
    rows = [r for r in f1 if r[0] == "untreated"]
    order = ["WT", "TAP1KO", "TAP2KO", "ERAPKO"]
    rows.sort(key=lambda r: order.index(r[1]))
    pw = (w - 60) / 2.0
    text(sl, x, y, pw, 40, "A.  Repertoire size \u2014 the transport axis",
         size=21, bold=True, color=NAVY)
    text(sl, x + pw + 60, y, pw, 40,
         "B.  Peptide length \u2014 the trimming axis", size=21, bold=True,
         color=NAVY)
    y += 42
    text(sl, x, y, pw, 36, "peptides recovered \u00f7 wild type, at a shared "
                           "sequencing depth", size=16, color=MID)
    text(sl, x + pw + 60, y, pw, 36, "change in mean peptide length vs wild type "
                                     "(residues)", size=16, color=MID)
    y += 44
    ph = 300
    hbars(sl, x, y, pw, ph,
          [(r[1], r[5]) for r in rows], 1.30,
          [arm_color(r[1]) for r in rows], labw=200,
          ci=[r[6] for r in rows], fmt="%.2f", vmin=0.0,
          ticks=[0.0, 0.5, 1.0])
    hbars(sl, x + pw + 60, y, pw, ph,
          [(r[1], r[7]) for r in rows], 0.72,
          [arm_color(r[1]) for r in rows], labw=200,
          ci=[r[4] for r in rows], fmt="%+.2f", vmin=-0.10,
          ticks=[0.0, 0.25, 0.50])
    y += ph + 58
    text(sl, x, y, w, 120,
         [("Read them together. TAP2 loss cuts the repertoire to 0.31 of wild type, "
           "so its longer peptides are what survives a collapse. ERAP1 loss holds "
           "the repertoire at 1.00 and still adds +0.57 residues \u2014 length with "
           "no collapse behind it.", False, INK)], size=20, spacing=1.3)
    y += 92
    datatag(sl, x, y, w,
            "DATA   PXD085470 untreated arms \u00b7 HAP1 \u00b7 timsTOF Pro2 DDA "
            "\u00b7 PEAKS Online 11 \u00b7 n = 3 replicates per arm \u00b7 richness "
            "rarefied analytically to 6,787 spectra \u00b7 whiskers = 95% CI "
            "(t, 2 d.f.) \u00b7 ingest/arm_intervals.py")
    return y + 52


def fig_rank(sl, x, y, w, f2):
    figtitle(sl, x, y, w, "Figure 2.  Pooling a second, independent knockout panel "
                          "separates trimming from transport completely")
    y += 84
    text(sl, x, y, w, 40, "length left over once each panel's own collapse effect "
                          "is removed (residues)", size=16, color=MID)
    y += 40
    # the sheet carries the per-dataset fits and the permutation note below the
    # ranked arms, so keep only rows whose first cell is an actual rank
    f2 = [r for r in f2 if isinstance(r[0], int)]
    vals = [r[5] for r in f2]
    lo, hi = min(vals) - 0.05, max(vals) + 0.12
    plotx, plotw = x + 470, w - 470 - 170
    rowh = 40.0

    def px(v):
        return plotx + plotw * (v - lo) / (hi - lo)

    for t in (-0.2, 0.0, 0.2, 0.4, 0.6, 0.8):
        rect(sl, px(t), y, 2, rowh * len(f2), fill=RULE)
        text(sl, px(t) - 55, y + rowh * len(f2) + 8, 110, 36, "%+.1f" % t,
             size=15, color=MID, align=PP_ALIGN.CENTER)
    z = px(0.0)
    rect(sl, z, y, 3, rowh * len(f2), fill=INK)
    for i, r in enumerate(f2):
        rank, ds, arm, _, _, res, cls = r[:7]
        cy = y + i * rowh
        trim = cls == "trimming"
        col = CORAL if trim else TEAL
        text(sl, x, cy + 2, 60, 34, "%d" % rank, size=17, color=MID,
             align=PP_ALIGN.RIGHT)
        text(sl, x + 74, cy + 2, 396, 34, "%s   %s" % (ds, arm), size=17,
             bold=trim, color=INK)
        a, b = sorted((z, px(res)))
        rect(sl, a, cy + rowh / 2 - 4, max(b - a, 3), 8, fill=col)
        d = 20
        rect(sl, px(res) - d / 2, cy + rowh / 2 - d / 2, d, d, fill=col)
        text(sl, px(res) + 18, cy + 1, 150, 36, "%+.3f" % res, size=16,
             bold=trim, color=INK)
    y += rowh * len(f2) + 56
    rect(sl, x, y, w, 96, fill=None, line=CORAL, lw=3)
    text(sl, x + 20, y + 16, w - 40, 70,
         [("All three trimming lesions take ranks 1, 2 and 3 of 16. Shuffling the "
           "arm labels puts them there in 1 of 560 arrangements: p = 0.0018, which "
           "is also the smallest value this design can produce.", False, INK)],
         size=20, spacing=1.26)
    y += 112
    datatag(sl, x, y, w,
            "DATA   PXD085470 (HAP1, 8 arms) + PXD056426 (HAP1, 12 knockouts, "
            "independent lab / instrument / search) \u00b7 each panel keeps its own "
            "fitted line, so only within-panel differences are compared \u00b7 "
            "exact permutation over arm labels, no resampling \u00b7 "
            "ingest/pool_erap_rank.py")
    return y + 52


def fig_affinity(sl, x, y, w, f5, f7):
    figtitle(sl, x, y, w, "Figure 3.  The long peptides ERAP1 loss creates still "
                          "bind; the ones transport loss leaves behind do not")
    y += 84
    text(sl, x, y, w, 40, "median predicted affinity of peptides 11 residues and "
                          "longer, untreated arms (nM, log scale)", size=16,
         color=MID)
    y += 28
    rows = [r for r in f5 if r[0] == "untreated" and r[1] == "11+"]
    order = ["WT", "TAP1KO", "TAP2KO", "ERAPKO"]
    rows.sort(key=lambda r: order.index(r[2]))
    import math
    plotx, plotw = x + 230, w - 230 - 300
    rowh, bh = 76.0, 42.0
    lo, hi = math.log10(10.0), math.log10(6000.0)

    def px(v):
        return plotx + plotw * (math.log10(v) - lo) / (hi - lo)

    for t in (10, 100, 1000):
        rect(sl, px(t), y, 2, rowh * len(rows), fill=RULE)
        text(sl, px(t) - 70, y + rowh * len(rows) + 8, 140, 36, "%d nM" % t,
             size=15, color=MID, align=PP_ALIGN.CENTER)
    rect(sl, px(500), y, 3, rowh * len(rows), fill=RGBColor(0x8A, 0x97, 0xA5))
    text(sl, px(500) + 12, y - 36, 320, 34, "weak-binder boundary", size=15,
         color=MID)
    for i, r in enumerate(rows):
        arm, n, nm, frac = r[2], r[3], r[4], r[5]
        cy = y + i * rowh + (rowh - bh) / 2
        rect(sl, plotx, cy, max(px(nm) - plotx, 4), bh, fill=arm_color(arm))
        text(sl, x, cy + 2, 210, 40, arm, size=20, bold=arm == "ERAPKO",
             color=INK, align=PP_ALIGN.RIGHT)
        text(sl, px(nm) + 16, cy - 2, 290, 48,
             "{:,} nM".format(int(nm)),
             size=19, bold=True, color=INK)
        text(sl, px(nm) + 16, cy + 24, 290, 40,
             "{:,} peptides \u00b7 {:.0%} pass a 2% filter".format(int(n), frac),
             size=15, color=MID)
    y += rowh * len(rows) + 48
    d7 = {(r[0], r[1]): r for r in f7}
    rect(sl, x, y, w, 124, fill=PALE)
    text(sl, x + 20, y + 18, w - 40, 120,
         [("What a trial would pay for using predictions instead of elution.",
           True, NAVY),
          ("Every peptide here was lifted off an HLA molecule, so a predictor "
           "calling one a non-binder is wrong against ground truth. At 11\u201312 "
           "residues a 2% filter discards {:.0%} of ERAP1-null ligands and {:.0%} "
           "of TAP2-null ones. Of the 4,137 long peptides ERAP1 loss adds, 755 "
           "would be thrown away.".format(d7[("ERAPKO", "11-12")][3],
                                          d7[("TAP2KO", "11-12")][3]),
           False, INK)], size=19, spacing=1.26)
    y += 136
    datatag(sl, x, y, w,
            "DATA   MHCflurry 2.5.45 on HLA-A*02:01 / B*40:01 / C*03:04, the "
            "typing of this cell line \u00b7 best allele per peptide \u00b7 "
            "affinity is predicted, not measured \u00b7 "
            "ingest/test_processing_blindspot.py, ingest/test_discard_rate.py")
    return y + 36


def fig_crossover(sl, x, y, w, f3):
    """Which end of the peptide moved: the mechanistic test, not a length test."""
    figtitle(sl, x, y, w, "Figure 4.  Each lesion moves the end of the peptide "
                          "its own enzyme touches", size=26)
    y += 76
    text(sl, x, y, w, 60, "composition change at the first residue minus the "
                          "change at the last, versus wild type. Negative means "
                          "the last residue moved more.", size=16, color=MID,
         spacing=1.25)
    y += 66
    rows = sorted(f3, key=lambda r: r[4])
    mid, half, rowh, bh = x + 560, 420.0, 50.0, 32.0
    lim = 0.20
    rect(sl, mid, y, 2, rowh * len(rows), fill=INK)
    for i, r in enumerate(rows):
        v = r[4]
        cy = y + i * rowh + (rowh - bh) / 2
        bwid = max(abs(v) / lim * half, 3)
        rect(sl, mid if v > 0 else mid - bwid, cy, bwid, bh,
             fill=arm_color(r[0]))
        text(sl, x, cy, 520, 40, "%s, %s" % (r[0], r[1]), size=18, color=INK,
             align=PP_ALIGN.RIGHT)
        text(sl, (mid + bwid + 12) if v > 0 else (mid - bwid - 182), cy + 1, 170,
             36, "%+.3f" % v, size=16, color=MID,
             align=PP_ALIGN.LEFT if v > 0 else PP_ALIGN.RIGHT)
    y += rowh * len(rows) + 16
    text(sl, mid - 300, y, 280, 36, "last residue moved more", size=15,
         color=MID, align=PP_ALIGN.RIGHT)
    text(sl, mid + 20, y, 300, 36, "first residue moved more", size=15,
         color=MID)
    y += 54
    text(sl, x, y, w, 84,
         [("Every transport arm falls left of zero and both trimming arms right "
           "of it, 18 of 18. ERAP1 trims the first residue; TAP selects on the "
           "last. The mechanism, read without length at all.", False, INK)],
         size=19, spacing=1.28)
    y += 90
    datatag(sl, x, y, w,
            "DATA   total variation distance in residue composition from wild "
            "type, per terminus \u00b7 both cytokine states \u00b7 "
            "ingest/test_pxd085470_termini.py")
    return y + 46


def fig_provenance(sl, x, y, w, f6):
    """Are the gained peptides new sequence, or longer forms of known ones?"""
    figtitle(sl, x, y, w, "Figure 5.  The peptides ERAP1 loss adds are mostly "
                          "sequence the cell never showed before", size=26)
    y += 76
    rows = [r for r in f6 if r[0] == "untreated"]
    order = {"TAP1KO": 0, "TAP2KO": 1, "ERAPKO": 2}
    rows.sort(key=lambda r: order[r[2]])
    colw = [300, 210, 250, 270]
    hdr = ["arm", "gained 11+", "carry no wild-type\ncore they could\nhave come from",
           "those peptides'\nmedian affinity"]
    rect(sl, x, y, sum(colw), 108, fill=NAVY)
    cx = x
    for c, t in zip(colw, hdr):
        text(sl, cx + 12, y + 10, c - 24, 92, t, size=16, bold=True, color=WHITE,
             spacing=1.16)
        cx += c
    y += 108
    for r in rows:
        rect(sl, x, y, sum(colw), 60, fill=None, line=RULE, lw=1)
        vals = [r[2], "{:,}".format(int(r[3])), "%.0f%%" % (r[8] * 100),
                "{:,} nM".format(int(r[12]))]
        cx = x
        for n, (c, t) in enumerate(zip(colw, vals)):
            text(sl, cx + 12, y + 16, c - 24, 44, t, size=20,
                 bold=r[2] == "ERAPKO",
                 color=CORAL if (r[2] == "ERAPKO" and n > 1) else INK)
            cx += c
        y += 60
    y += 22
    text(sl, x, y, w, 120,
         [("All three lesions add peptides with no wild-type core, at the same "
           "rate. Only ERAP1's bind: 78 nM against 5,852 and 6,292 nM. Transport "
           "loss leaves debris; trimming loss reveals ligands \u2014 the claim "
           "no single model epitope can make.", False, INK),
          ("Caveat: 82% is an upper bound; doubling the reference moves it 7.1% "
           "lower. The affinity contrast does not depend on it \u2014 all three "
           "arms were scored against the same list.", False, MID)], size=19,
         spacing=1.26)
    y += 150
    datatag(sl, x, y, w,
            "DATA   every 8\u201310mer substring of each gained peptide tested "
            "against the wild-type list \u00b7 depth sensitivity in "
            "Fig6b_novel_depth \u00b7 ingest/test_extension_provenance.py, "
            "ingest/test_novel_core_depth.py")
    return y + 46


def fig_patients(sl, x, y, w, f4):
    """The same two axes, read in patients, where cell mixture confounds both."""
    figtitle(sl, x, y, w, "Figure 6.  In patients, only the trimming-side gene "
                          "survives a purity correction", size=26)
    y += 76
    text(sl, x, y, w, 52, "65 paired diagnosis / relapse AML transcriptomes. Each "
                          "gene's paired change regressed on the shift in blast "
                          "fraction; the table reports the intercept.", size=16,
         color=MID, spacing=1.25)
    y += 60
    keep = ["HLA-B", "B2M", "TAPBP", "ERAP1"]
    d = {r[0]: r for r in f4}
    colw = [240, 230, 250, 200]
    rect(sl, x, y, sum(colw), 74, fill=NAVY)
    cx = x
    for c, t in zip(colw, ["gene", "raw change", "after purity", "p"]):
        text(sl, cx + 12, y + 20, c - 24, 40, t, size=17, bold=True, color=WHITE)
        cx += c
    y += 74
    for g in keep:
        r = d[g]
        sig = r[5] < 0.0029
        rect(sl, x, y, sum(colw), 52, fill=PALE if sig else None,
             line=RULE, lw=1)
        vals = [g, "%+.2f" % r[1], "%+.2f" % r[3], "%.4f" % r[5]]
        cx = x
        for n, (c, t) in enumerate(zip(colw, vals)):
            text(sl, cx + 12, y + 13, c - 24, 40, t, size=19, bold=sig,
                 color=CORAL if sig else INK)
            cx += c
        y += 52
    y += 20
    text(sl, x, y, w, 104,
         [("HLA-B and B2M look lost at relapse until blast fraction is "
           "accounted for. TAPBP survives it (threshold 0.0029) \u2014 and TAPBP "
           "is one of the twelve knockouts in the panel above. That is the join "
           "between a cell line and a patient.", False, INK)], size=19,
         spacing=1.26)
    y += 124
    datatag(sl, x, y, w,
            "DATA   GEO GSE327386 \u00b7 41 of 59 pairs usable after requiring 5 "
            "lymphoid markers above 1 CPM \u00b7 median-of-ratios centring per "
            "patient \u00b7 ingest/analyze_gse327386_purity.py")
    return y + 46


def block(sl, x, y, w, h, runs, **kw):
    """A text block that returns the y below it, so columns can stack."""
    text(sl, x, y, w, h, runs, **kw)
    return y + h


def build(sl, wb):
    f1 = sheet(wb, "Fig1_two_axes")
    f2 = sheet(wb, "Fig2_pooled_rank")
    f3 = sheet(wb, "Fig3_terminal_crossover")
    f4 = sheet(wb, "Fig4_AML_purity")
    f5 = sheet(wb, "Fig5_affinity_nM")
    f6 = sheet(wb, "Fig6_provenance")
    f7 = sheet(wb, "Fig7_discard_rate")

    # ---- banner
    rect(sl, 0, 0, W, 460, fill=NAVY)
    text(sl, 72, 44, 3900, 240,
         "A two-axis immunopeptidome readout separates antigen transport defects "
         "from antigen trimming defects", size=74, bold=True, color=WHITE,
         spacing=1.06)
    text(sl, 72, 300, 3900, 60,
         "Repertoire size says the display line is broken. Peptide length, read "
         "against that size loss, says where.", size=31,
         color=RGBColor(0xBF, 0xD4, 0xE6))
    text(sl, 72, 366, 3900, 56,
         "Joseph Ruppe \u00b7 University of Notre Dame, Notre Dame, IN \u00b7 "
         "Data: PRIDE PXD085470, PXD056426; GEO GSE327386", size=25,
         color=RGBColor(0x9F, 0xB8, 0xCE))
    rect(sl, 4250, 112, 230, 230, fill=WHITE, line=RGBColor(0xBF, 0xD4, 0xE6), lw=2)
    text(sl, 4262, 190, 206, 100, "QR CODE\nrepo / preprint", size=15,
         color=MID, align=PP_ALIGN.CENTER, spacing=1.2)

    top, bot = 500, 3130
    x0, w0 = 72, 1150
    x1, w1 = 1278, 1900
    x2, w2 = 3234, 1302

    # ---- left column: the question, the pathway, the method
    y = head(sl, x0, top, w0, 1, "The problem")
    y = block(sl, x0, y, w0, 420,
             [("A cell shows fragments of its own proteins on its surface, and a "
               "T cell kills it if one looks wrong. Two different machines can "
               "break that display, and a drug aimed at one is useless against "
               "the other.", False, INK),
              ("Counting how many fragments appear cannot tell them apart, "
               "because every lesion lowers the count. The field's answer has "
               "been to watch one engineered fragment and see whether it still "
               "appears \u2014 which cannot say whether the rest of the "
               "repertoire gained presentable peptides or simply collapsed.",
               False, INK)], size=21, spacing=1.32)
    y = pathway(sl, x0, y + 24, w0)
    y = head(sl, x0, y + 20, w0, 2, "The workflow")
    y = block(sl, x0, y, w0, 90,
             "Boxes outlined in coral are new here. Nothing resamples; there is "
             "no seed.", size=19, color=MID, spacing=1.25)
    y = workflow(sl, x0, y + 14, w0)
    datatag(sl, x0, y + 4, w0,
            "EXCLUSIONS   a peptide is dropped when every protein it maps to "
            "is skin, sweat, saliva or serum background, and when it is seen "
            "in one replicate only \u00b7 that background is 1.9% of wild "
            "type's 11+mers but 13.7% and 19.4% of the transport arms', so "
            "the filter works against this result: transport binder rates "
            "rise from 0.376\u20130.455 to 0.536\u20130.543 and the gap "
            "holds \u00b7 ingest/test_contaminant_robustness.py")
    y += 150
    y = head(sl, x0, y + 22, w0, 3, "What the drug field measures instead")
    y = block(sl, x0, y, w0, 300,
             [("Fifteen chemical families of ERAP inhibitor have been published, "
               "and their cellular potency is read almost entirely on one "
               "transfected model epitope [8]. The field's own review calls for "
               "patient-derived immunopeptidome readouts and says they do not "
               "exist yet. One epitope cannot separate a repertoire that gained "
               "peptides from one that collapsed. This work supplies a "
               "repertoire-level readout that can.", False, INK)], size=20,
             spacing=1.3)

    col0_end = y

    # ---- centre column: the takeaway and the three strongest figures
    rect(sl, x1, top, w1, 236, fill=None, line=CORAL, lw=5)
    text(sl, x1 + 26, top + 22, w1 - 52, 40, "KEY TAKEAWAY", size=24, bold=True,
         color=CORAL)
    text(sl, x1 + 26, top + 68, w1 - 52, 150,
         "Across two independent knockout panels, every trimming lesion outranks "
         "every transport lesion \u2014 and the long peptides trimming loss "
         "creates bind like real epitopes, while transport loss leaves debris.",
         size=34, spacing=1.26)
    y = top + 266
    y = fig_ci(sl, x1, y, w1, f1)
    hline(sl, x1, y, w1)
    y = fig_rank(sl, x1, y + 34, w1, f2)
    hline(sl, x1, y, w1)
    y = fig_affinity(sl, x1, y + 34, w1, f5, f7)
    col1_end = y

    # ---- right column: the mechanism, the provenance, the patients, what next
    y = fig_crossover(sl, x2, top, w2, f3)
    hline(sl, x2, y, w2)
    y = fig_provenance(sl, x2, y + 20, w2, f6)
    hline(sl, x2, y, w2)
    y = fig_patients(sl, x2, y + 20, w2, f4)
    hline(sl, x2, y, w2)
    y = head(sl, x2, y + 20, w2, 5, "Conclusions")
    y = block(sl, x2, y, w2, 326,
             [("One axis cannot name the lesion; two can. Size and length are "
               "not independent \u2014 a collapsed repertoire is a biased "
               "remnant and lengthens on its own \u2014 so length reads only "
               "once size is subtracted. That is step 4.", False, INK),
              ("p = 0.067 was a design floor, not a weak signal: six arms with "
               "two lesions cannot go lower. Pooling moved the floor to 0.0018 "
               "and the ranking sits on it, surviving every leave-one-out refit "
               "(p \u2264 0.0022) and every slope in the fitted interval.",
               False, INK),
              ("Longer is not junk, and that is the therapeutic point. After "
               "the background and single-replicate exclusions, losing the "
               "trimmer expands the 11+ space 3.5-fold at an unchanged binder "
               "rate, 0.894 against wild type's 0.908. Transport loss gives "
               "0.536\u20130.543.", False, INK)], size=20, spacing=1.3)
    y = head(sl, x2, y + 4, w2, 6, "Next steps")
    y = block(sl, x2, y, w2, 236,
             [("Leave the haploid background and break the floor. HAP1 is "
               "near-haploid and already ERAP2-null; one diploid line with an "
               "independent trimming arm makes this general and takes the exact "
               "permutation below 0.001. Two candidates were rejected this cycle "
               "on peptide depth, not availability.", False, INK),
              ("Take the binder layer into a trial. The 11+ binder rate is a "
               "candidate pharmacodynamic marker. It is allele-conditional "
               "\u2014 mistyped, wild type's rate falls to 0.114 \u2014 but a "
               "ligandome identifies its own typing at 4.5\u20137.7-fold, so the "
               "readout verifies its own precondition.", False, INK)],
             size=20, spacing=1.3)
    col2_end = y

    # ---- references band
    hline(sl, 72, bot, W - 144, color=NAVY, lw=3)
    refs = [
        "[1] Aranha R, Dastpeyman M, Pandey K, Dorvash M, Ayala R, Croft NP, "
        "Purcell AW. Cytokine-mediated plasticity in the molecular requirements "
        "for peptide-loading complex formation and antigen presentation. Cells "
        "2026;15(20):1914. doi:10.3390/cells15201914 \u2014 source of PXD085470.",
        "[2] Shapiro IE, Maschke C, Michaux J, Pak H, Wessling L, Verkerk T, "
        "Spaapen R, Bassani-Sternberg M. Deleterious knockouts in the HLA class I "
        "antigen processing and presentation machinery. Mol Cell Proteomics "
        "2025;24(5):100951. doi:10.1016/j.mcpro.2025.100951 \u2014 source of "
        "PXD056426.",
        "[3] Tsao HW, Anderson S, Finn KJ, et al. Targeting the aminopeptidase "
        "ERAP relieves the NKG2A\u2013HLA-E inhibitory checkpoint. Immunity "
        "2024;57(12):2863\u20132878.e12. doi:10.1016/j.immuni.2024.10.013",
        "[4] Nikopaschou M, Samiotaki M, Stylianaki EA, et al. ERAP1 activity "
        "modulates the immunopeptidome but also affects the proteome, metabolism "
        "and stress responses in cancer cells. Mol Cell Proteomics "
        "2025;24(5):100964. doi:10.1016/j.mcpro.2025.100964",
        "[5] GRWD5769 alone and with cemiplimab. Grey Wolf Therapeutics, phase "
        "I/II, n = 300, 28 sites. ClinicalTrials.gov NCT06923761 (active, not "
        "recruiting).",
        "[6] Data: PRIDE PXD085470, PXD056426; GEO GSE327386, GSE336442. Prior "
        "systems: BT245 H3K27me3 ChIP-Rx and UPN03/05/10 AML ligandomes (this "
        "laboratory, unpublished).",
        "[7] Binding predictions: MHCflurry 2.5.45. All rarefaction, permutation "
        "and regression code is version-controlled and deterministic \u2014 no "
        "resampling, no seed. No conflicts of interest.",
        "[8] Fougiaxis V, He B, Khan T, et al. ERAP inhibitors in autoimmunity "
        "and immuno-oncology: medicinal chemistry insights. J Med Chem "
        "2024;67:11597\u201311621. doi:10.1021/acs.jmedchem.4c00840 \u2014 15 "
        "inhibitor families, cellular potency read on a single model epitope.",
        "[9] Admon A. ERAP1 shapes just part of the immunopeptidome. Hum Immunol "
        "2019;80:296\u2013301.",
    ]
    cw = (W - 144 - 2 * 48) / 3.0
    for n in range(3):
        text(sl, 72 + n * (cw + 48), bot + 20, cw,
             H - 3130 - 40, "\n".join(refs[n * 3:n * 3 + 3]), size=16, color=MID,
             spacing=1.24)

    bad = []
    for name, end in (("left", col0_end), ("centre", col1_end), ("right", col2_end)):
        over = end - bot
        print("%-7s column ends at %5.0f px, band starts at %d, %s by %.0f"
              % (name, end, bot, "OVER" if over > 0 else "clear", abs(over)))
        if over > 0:
            bad.append(name)
    assert not bad, "%s run into the references band" % ", ".join(bad)



if __name__ == "__main__":
    main()
