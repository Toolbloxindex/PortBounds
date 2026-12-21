"""Generate the six-page research note from checked local study records."""

from pathlib import Path
import math
import cmath
import io
import sys
import argparse

import matplotlib
from pypdf import PdfReader
from reportlab.pdfgen import canvas
from reportlab.pdfbase import pdfmetrics as fm
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.lib.colors import HexColor

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
sys.path.insert(0, str(BASE / "disks"))
import near
import transfer_audit as review
import replay as ex


def load(rel):
    return ex.load_json(BASE / rel)


A = load("Reciprocal/certificates.json")
B = load("disks/receipts/margins.json")
T = load("disks/transfer/results.json")
review.audit(T)
for k, z in B.items():
    near.bracket(z)

fonts = Path(matplotlib.get_data_path()) / "fonts/ttf"
for a, b in {
    "sans": "DejaVuSans",
    "mono": "DejaVuSansMono",
    "bold": "DejaVuSans-Bold",
    "book": "STIXGeneral",
    "title": "STIXGeneralBol",
    "italic": "STIXGeneralItalic",
}.items():
    fm.registerFont(TTFont(a, str(fonts / (b + ".ttf"))))
W, H = 612, 792
L, R = 46, 566
ink = "#14353B"
light = "#476069"
brand = "#006958"
gold = "#9B491D"
blue = "#3B6688"
line = "#CEDCD7"
pale = "#E9F5EF"
sand = "#FCF2E9"
white = "#FFFFFF"
fog = "#F1F4F4"
graph = "#B9CAC4"
dest = io.BytesIO()
c = canvas.Canvas(dest, pagesize=(W, H), pageCompression=1, invariant=1, lang="en")
c.setAuthor("PortBounds")
c.setTitle("PortBounds | Can a model change the measured decision?")
c.setSubject(
    "A reproducible study of loaded reflection under passive reciprocal model error"
)
c.setCreator("PortBounds / note/build.py")
ISSUES = set()


def rect(x, y, w, h, color, roundness=0):
    c.setFillColor(HexColor(color))
    c.roundRect(x, H - y - h, w, h, roundness, stroke=0, fill=1)


def dot(x, y, r, color):
    c.setFillColor(HexColor(color))
    c.circle(x, H - y, r, fill=1, stroke=0)


def rule(x, y, u, v, col=line, s=0.6, dash=None):
    c.setLineWidth(s)
    c.setStrokeColor(HexColor(col))
    if dash:
        c.setDash(dash)
    c.line(x, H - y, u, H - v)
    if dash:
        c.setDash()


def path(coords, col, s=1.6):
    it = iter(coords)
    x, y = next(it)
    p = c.beginPath()
    p.moveTo(x, H - y)
    for x, y in it:
        p.lineTo(x, H - y)
    c.setLineWidth(s)
    c.setStrokeColor(HexColor(col))
    c.drawPath(p, fill=0, stroke=1)


def width(t, f, size):
    return sum(
        fm.stringWidth(ch, "sans" if f == "book" and ch in "₂⁻¹" else f, size)
        for ch in str(t)
    )


def at(x, y, t, size=10, f="sans", col=ink, anchor="left", limit=None):
    t = str(t)
    w = width(t, f, size)
    px = x - w * (1 if anchor == "right" else 0.5 if anchor == "center" else 0)
    if px < 12 or px + w > W - 12 or (limit and w > limit + 0.1):
        raise ValueError((t, round(w, 1), x, y, limit))
    if f == "book" and any(ch in t for ch in "₂⁻¹"):
        import re

        for seg in re.split("([₂⁻¹]+)", t):
            if seg:
                px += at(px, y, seg, size, "sans" if seg[0] in "₂⁻¹" else "book", col)
        return w
    for ch in t:
        if ord(ch) > 127 and ord(ch) not in fm.getFont(f).face.charWidths:
            ISSUES.add((f, ch))
    c.setFillColor(HexColor(col))
    c.setFont(f, size)
    c.drawString(px, H - y, t)
    return w


def para(x, y, t, w, sz=13.0, step=16.3, f="book", col=ink, bottom=738):
    acc = ""
    for v in t.split():
        trial = acc + " " + v if acc else v
        if acc and width(trial, f, sz) > w:
            at(x, y, acc, sz, f, col, limit=w)
            acc = v
            y += step
        else:
            acc = trial
    if acc:
        at(x, y, acc, sz, f, col, limit=w)
    if y > bottom:
        raise ValueError(("text extent", t[:22], y, bottom))
    return y


def caption(x, y, t, w=520, bottom=739):
    return para(x, y, t, w, 8.7, 12.4, "sans", light, bottom)


def tag(x, y, t, col=brand):
    at(x, y, t.upper(), 8, "bold", col)


def title(y, t, sz=28):
    at(L, y, t, sz, "title", limit=520)


def link(x, y, label, url, size=9):
    w = at(x, y, label, size, "sans", brand, limit=R - x)
    rule(x, y + 2, x + w, y + 2, brand, 0.45)
    c.linkURL(url, (x, H - y - 3, x + w, H - y + size), relative=0, thickness=0)


def start(n, topic):
    c.bookmarkPage(str(n))
    c.addOutlineEntry(topic, str(n))
    rect(L, 26, 10, 10, brand, 1)
    rect(L + 6, 30, 10, 10, "#6BC3A0", 1)
    at(L + 23, 37, "PortBounds", 11, "bold")
    at(R, 37, topic.upper(), 8.2, "mono", brand, "right")
    rule(L, 51, R, 51, ink, 1)
    rule(L, 750, R, 750)
    at(L, 766, "RF MEASUREMENT    /    RESEARCH NOTE     01", 8, "mono", light)
    at(R, 766, f"{n:02d}   /   06", 8.5, "mono", ink, "right")


def finish():
    c.showPage()


def head(y, t):
    at(L, y, t, 16, "title", ink, limit=520)


def axislabel(x, y, t, anchor="center"):
    at(x, y, t, 8, "mono", light, anchor)


def ratio(z, k):
    a, b, u, d = (complex(float(r), float(s)) for r, s in z[k])
    g = (z["load"] - 50) / (z["load"] + 50)
    return abs(a + g * b * u / (1 - g * d)) ** 2


def first():
    start(1, "The measurement")
    tag(L, 81, "01    /    A measured decision")
    title(124, "Can one measurement support", 33)
    title(160, "two opposite answers?", 33)
    para(
        L,
        192,
        "At 215.75 GHz, two passive reciprocal models fit the same through measurement within the same error budget. One clears a 10 dB return-loss requirement. The other falls short.",
        515,
        14.4,
        18,
        bottom=234,
    )
    rect(L, 247, 520, 200, fog, 9)
    tag(63, 272, "Reflected power   /   25 ohm load")
    a = A["cases"][0]
    p, q = 100 * ratio(a, "illustration"), 100 * ratio(a, "first")
    assert p < 10 < q
    x = lambda v: 71 + (v - 6) * 58
    y = 342
    rect(x(6), y - 13, x(10) - x(6), 26, "#CBE7D9", 1)
    rect(x(10), y - 13, x(14) - x(10), 26, "#F5DCCB", 1)
    rule(x(10), y - 38, x(10), y + 46, ink, 1.15)
    for i in range(6, 15, 2):
        rule(x(i), y + 14, x(i), y + 18, ink, 0.65)
        if i != 10:
            axislabel(x(i), y + 32, str(i) + "%")
    axislabel(x(10), y + 58, "10% limit")
    for v, u in [(p, brand), (q, gold)]:
        rule(x(v), y - 22, x(v), y, u, 1.3)
        dot(x(v), y, 6.6, white)
        dot(x(v), y, 4.7, u)
        at(x(v), y - 29, f"{v:.2f}%", 19, "title", u, "center")
        at(x(v), y + 58, f"{-10 * math.log10(v / 100):.3f} dB", 11, "bold", u, "center")
    at(
        63,
        430,
        "The two marks are attainable examples. They need not be the extremes.",
        9,
        "sans",
        light,
    )
    head(482, "The choice of model can decide the apparent outcome")
    para(
        L,
        503,
        "The instrument records a complex two-port scattering matrix. An engineer may enforce reciprocity and passivity before connecting a load. The key question is which labels are possible across the entire allowed set.",
        516,
        bottom=554,
    )
    head(581, "How much error would allow disagreement?")
    para(
        L,
        602,
        "At this load the transition lies between 0.029797911293 and 0.029797918332 in spectral norm. With a matched 50 ohm load, the same measurement needs a budget above 0.29 before both labels can occur. These are deterministic thresholds under the stated model.",
        516,
        bottom=659,
    )
    rule(L, 681, R, 681)
    caption(
        L,
        699,
        "Source  /  L. Ausden et al., calibrated through measurements [1]. For illustration, the diameter of ten port-1 repeat measurements supplies an error budget of 0.06757432 around a separate port-2 reading. It has no assigned coverage probability. Both ports use a real 50 ohm reference.",
    )
    finish()


def method():
    start(2, "The proof")
    tag(L, 81, "02    /    A check at one frequency")
    title(117, "Which side can a model reach?")
    para(
        L,
        145,
        "Let S be the measured matrix. Let X range over complex symmetric two-by-two matrices with largest singular value at most one. Require the largest singular value of X minus S to be at most a specified budget δ. Fix a load reflection g with magnitude less than one.",
        517,
        bottom=189,
    )
    rect(L, 207, 520, 87, pale, 6)
    tag(62, 228, "Loaded input reflection")
    at(62, 258, "Γ = X₁₁ + g X₁₂² / (1 − g X₂₂)", 16.4, "sans", brand, limit=303)
    at(62, 278, "A pass requires |Γ|² ≤ 0.1.", 9.5, "sans", ink)
    rule(376, 221, 376, 281, "#ABD1BF")
    at(392, 244, "Real load Z in ohms", 9.1, "bold", ink)
    at(392, 267, "g = (Z − 50) / (Z + 50)", 11.7, "sans", ink)
    head(328, "Turn a nonlinear response into a matrix entry")
    para(
        L,
        349,
        "With G = diag(0, g), change coordinates to Y = X(I − GX)⁻¹. The inverse is X = Y(I + GY)⁻¹. This preserves transpose symmetry and makes Γ equal to the first diagonal entry of Y. Both constraints become convex matrix inequalities when |1 − g S₂₂| ≥ δ |g|.",
        516,
        bottom=400,
    )
    para(
        L,
        415,
        "Weight those inequalities by positive semidefinite matrices, take traces and minimize over the nuisance entries of Y. The result is a disk containing every feasible Γ. A disk crossing the threshold proves nothing on its own. Several disks together can exclude the entire threshold circle.",
        516,
        bottom=475,
    )
    rule(L, 489, R, 489)
    for i, (label, note) in enumerate(
        [
            (
                "One side only",
                "An admissible model fixes the side. If the intersection of valid outer disks misses the threshold circle, continuity rules out the other side.",
            ),
            (
                "Both sides",
                "Two explicit matrices meet the same constraints and disagree. Direct substitution with rational arithmetic verifies their labels.",
            ),
            (
                "No model or open",
                "A separating bound can prove the budget too small. When neither exclusion nor witnesses settle a case, the answer stays open.",
            ),
        ]
    ):
        top = 514 + i * 57
        at(L, top, label, 10, "bold", brand, limit=145)
        para(203, top, note, 361, 11.4, 14.4, bottom=top + 31)
    rule(L, 681, R, 681)
    caption(
        L,
        699,
        "Implementation  /  The rational verifier intersects half-planes on a circle. A separate integer verifier checks polynomial signs on arcs. The finite strict-separation result concerns the stated convex setting. Boundary equality can require different evidence. See disks/RF_FEEDBACK.md. For related work on termination sensitivity, see [4].",
    )
    finish()


def transfer():
    start(3, "The measurements")
    tag(L, 81, "03    /    Locked transfer test")
    title(117, "The hard cases were rare")
    para(
        L,
        145,
        "The first numerical pass left 723 out of 246,816 decisions open. Exact proofs settled all 723. Among those, 200 stable answers went beyond the stronger scalar bounds. That is 0.081% of all sampled decisions.",
        517,
        bottom=187,
    )
    x = 46
    values = [
        (38559 + 149551, brand),
        (23198, blue),
        (34785, "#D4A058"),
        (723, "#913819"),
    ]
    assert sum(a for a, b in values) == 246816
    for v, color in values:
        w = 520 * v / 246816
        rect(x, 205, w, 18, color)
        x += w
    for u, label, v, col in zip(
        [46, 179, 311, 443],
        ["Already stable", "Opposite pair", "No fit in screen", "Still open"],
        values,
        [brand, blue, gold, "#913819"],
    ):
        at(u, 247, f"{v[0]:,}", 16, "title", col)
        at(u, 263, label, 8.5, "sans", light)
    cap = [46, 246, 308, 358, 403, 448, 493, 566]
    for i, t in enumerate(
        ("Source", "Files", "All", "Hard", "Pass", "Fail", "Both", "Extra")
    ):
        at(cap[i], 302, t, 9, "bold", ink, "right" if i else "left")
    rule(L, 311, R, 311, ink, 0.9)
    rows = []
    for group, name in [
        ("avx0", "Attenuator"),
        ("avx1", "Low-pass filters"),
        ("avx3", "Band-pass filters"),
        ("avx4", "Capacitors"),
        ("clay", "Saturated clays"),
        ("reference", "Through references"),
        ("device1", "Switch 1"),
        ("device2", "Switch 2"),
    ]:
        files = [
            f
            for f in T["design"]["files"]
            if f["status"] == "used" and f["subgroup"] == group
        ]
        cases = [v for v in T["hard"] if v["subgroup"] == group]
        counts = [
            len(files),
            sum(f["sampled"] for f in files) * 6,
            len(cases),
            *[sum(x["label"] == l for x in cases) for l in ("clear", "short", "both")],
            sum(x["new_stable"] for x in cases),
        ]
        rows.append((name, counts))
    total = [sum(k) for k in zip(*(v for name, v in rows))]
    assert total == [121, 246816, 723, 389, 26, 308, 200]
    rows.append(("All files", total))
    for j, (name, counts) in enumerate(rows):
        y = 328 + j * 22
        if j == 8:
            rect(L - 4, y - 15, 528, 22, pale)
        elif j % 2 == 1:
            rect(L - 4, y - 15, 528, 22, fog)
        at(L, y, name, 9.3, "bold" if j == 8 else "sans")
        for i, k in enumerate(counts, 1):
            at(
                cap[i],
                y,
                f"{k:,}",
                9.4,
                "bold" if j == 8 else "mono",
                brand if i == 7 else ink,
                "right",
            )
    caption(
        L,
        530,
        "Pass and Fail mean every admissible model gives that answer. Both means a verified pair disagrees. Extra counts stable cases beyond stronger scalar screens. Files and frequencies share hardware. Each row is tested at 25, 50 and 100 ohms with budgets of 0.01 and 0.05.",
        bottom=561,
    )
    head(591, "A useful check with a narrow scope")
    para(
        L,
        612,
        "The 200 extra answers span 51 files. Of these 200, 51 extend a sampled run with the same stable verdict. Neither clay nor band-pass data contained hard cases. The laboratory result rests on two switches and their references. The planned broader transfer test therefore failed.",
        516,
        bottom=663,
    )
    rule(L, 681, R, 681)
    caption(
        L,
        699,
        "Sources  /  KYOCERA AVX design archives [5], Schmidt et al. [2] and Lucci and Pessoa [3]. The 131 initial files included eight duplicate traces and two magnitude/angle files outside the frozen vendor reader. A separate replay of both excluded files added no stable answers beyond stronger bounds.",
    )
    finish()


def jump():
    start(4, "A limit on nearest fits")
    tag(L, 81, "04    /    Synthetic control")
    title(117, "Even the nearest fit can jump")
    para(
        L,
        145,
        "Here two measurement paths approach the same symmetric matrix. Each nonzero perturbation has a unique closest reciprocal contraction in spectral norm. Yet their fitted matrices stay exactly 0.2 apart and give opposite verdicts.",
        517,
        bottom=188,
    )
    rect(L, 205, 520, 191, fog, 7)
    tag(63, 228, "Distance in spectral norm")
    x = lambda k: 79 + (k - 2) * 37.5
    y = lambda d: 361 - (math.log10(d) + 14) * 8
    for v in (1, 1e-4, 1e-8, 1e-12):
        rule(78, y(v), 531, y(v), line, 0.6)
        axislabel(73, y(v) + 3, "1" if v == 1 else f"1e{int(math.log10(v))}", "right")
    for k in (2, 5, 8, 11, 14):
        axislabel(x(k), 377, f"1e-{k}")
    rule(x(2), y(0.2), x(14), y(0.2), brand, 1.9)
    rule(x(2), y(math.sqrt(2) * 0.01), x(14), y(math.sqrt(2) * 1e-14), gold, 1.9)
    for k in (2, 5, 8, 11, 14):
        dot(x(k), y(0.2), 2.5, brand)
        dot(x(k), y(math.sqrt(2) * 10 ** (-k)), 2.5, gold)
    at(524, 271, "Fitted matrices", 9.4, "bold", brand, "right")
    at(317, 298, "Input matrices", 9.4, "bold", gold)
    at(
        304,
        389,
        "Perturbation size ε, decreasing to the right",
        8.6,
        "sans",
        light,
        "center",
    )
    head(431, "A short proof")
    para(
        L,
        452,
        "Start with diagonal entries 1.1 and 0.45. Put εζ above the diagonal and its negative below, with ε positive and |ζ| = 1. The larger squared length of the first residual row and column is at least 0.1² + ε². Equality requires the first fitted entry to be 1 and both off-diagonal entries to vanish.",
        517,
        bottom=505,
    )
    para(
        L,
        530,
        "The first column then attains the norm bound, so the two residual columns are orthogonal. Their inner product fixes the second fitted entry at 0.45 − 0.1ζ². Substitution attains the bound. The directions 1 and −i give 0.35 and 0.55.",
        517,
        bottom=582,
    )
    head(611, "Turn that difference into a decision")
    para(
        L,
        632,
        "Apply the same unitary congruence with first row (1, i) / √2 to both problems. The matched-load reflection is 0.275 + 0.05ζ². The two reflected powers are exactly 169/1600 and 81/1600. Only the latter meets the 10% limit.",
        517,
        bottom=668,
    )
    rule(L, 681, R, 681)
    caption(
        L,
        699,
        "Scope  /  This example concerns a particular error norm and constraint set. Frobenius projection is continuous. The full set of approach limits is described in Reciprocal/LIMITS.md and the higher-dimensional matrix problem in RowProjection/THEOREMS.md.",
    )
    finish()


def wave(x, n):
    t = math.sqrt(3)
    z = (x + 1j * t) / (x - 1j * t)
    a = [0, (1 - 1j * t) / 8, (1 + 1j * t) / 7, 0, (1 - 1j * t) / 7, (1 + 1j * t) / 8]
    if n == 12:
        a = [v for j, w in enumerate(a) for v in (w, 0.5 if j in (1, 4) else 0)]

    def helper(k):
        q = z * cmath.exp(-2j * math.pi * k / n)
        return (sum(q**m for m in range(n)) / n) ** 2

    return abs(sum(u * helper(k) for k, u in enumerate(a))) ** 2


def between():
    start(5, "Limits between samples")
    tag(L, 81, "05    /    Continuous frequency")
    title(117, "One table permits two curves")
    para(
        L,
        145,
        "Consider six exact synthetic samples at zero, plus and minus one, plus and minus three and infinity. With a fixed 100 ohm load, both rational fits below are passive and reciprocal. They agree on the entire sample matrix at every node.",
        517,
        bottom=187,
    )
    x = lambda t: 86 + 448 * t / 4
    y = lambda p: 382 - p * 510
    rect(86, y(0.1), 448, 51, pale)
    for k in (0, 5, 10, 15, 20, 25):
        rule(86, y(k / 100), 534, y(k / 100), line, 0.65)
        axislabel(79, y(k / 100) + 3, f"{k}%", "right")
    rule(86, y(0.1), 534, y(0.1), ink, 1, [3, 3])
    at(535, y(0.1) - 6, "Limit", 8.5, "bold", light, "right")
    tag(L, 218, "Reflected power   /   Normalized angular frequency")
    for k in (0, 1, 2, 3, 4):
        axislabel(x(k), 400, str(k))
    edge = math.sqrt(3)
    assert abs(wave(edge, 12) - 0.25) < 1e-13 and abs(wave(edge, 6) - 1 / 3969) < 1e-13
    rule(x(edge), y(0), x(edge), y(0.25), light, 0.7, [2, 3])
    for n, color in ((12, gold), (6, brand)):
        path(((x(k / 200), y(wave(k / 200, n))) for k in range(801)), color, 2)
        dot(x(edge), y(wave(edge, n)), 3.2, color)
    for k in (0, 1, 3):
        v = wave(k, 6)
        assert abs(v - wave(k, 12)) < 1e-12
        dot(x(k), y(v), 4, white)
        dot(x(k), y(v), 2.7, ink)
    at(x(edge) + 10, y(0.25) + 2, "25%", 10, "bold", gold)
    at(x(edge) + 4, 360, "1 / 3969", 9, "bold", brand)
    at(x(edge), 400, "√3", 9, "sans", ink, "center")
    dot(90, 424, 3, ink)
    at(100, 427, "Sample nodes", 9, "sans")
    for col, u, label in (
        (brand, 218, "Fits the mask"),
        (gold, 354, "Violates between nodes"),
    ):
        rule(u, 424, u + 19, 424, col, 2)
        at(u + 26, 427, label, 9, "sans")
    head(467, "Existence is a different question")
    para(
        L,
        488,
        "With one terminated port and fixed observation ports, suppose each tabulated matrix can be chosen to meet every applicable constraint at its frequency. Under the assumptions below this suffices for some real-rational passive reciprocal fit that meets all the continuous upper limits. It can require high order or very slow decay.",
        516,
        bottom=547,
    )
    para(
        L,
        573,
        "For two terminated ports this implication can fail. A three-port example uses six diagonal loads. A weighted sum of their tight inequalities forces a zero derivative at a lossless contact. That contradicts the boundary behavior of a nonconstant passive response.",
        516,
        bottom=628,
    )
    at(
        L,
        659,
        "A passing interpolant cannot determine the physical response at an unsampled frequency.",
        12.4,
        "italic",
        brand,
        limit=520,
    )
    rule(L, 681, R, 681)
    caption(
        L,
        699,
        "Assumptions  /  Finitely many closed bands, strictly contractive constant loads, fixed port roles, positive constant upper masks and conjugate data for a real realization. See FieldFit/EXAMPLES.md for the two curves and ManyLoads/THEOREM.md for the general conditions.",
    )
    finish()


def close():
    start(6, "Reproduction and sources")
    tag(L, 81, "06    /    Audit trail")
    title(117, "How to check the evidence")
    para(
        L,
        145,
        "Open PortBounds.html locally to switch loads and budgets, inspect the two opposing models, export a certificate or filter the independent study. The browser checks the six measured examples using integer arithmetic. The scripts below reproduce the checks directly.",
        516,
        bottom=188,
    )
    rect(L, 208, 520, 110, fog, 7)
    tag(63, 230, "Offline    /    From the repository root")
    for j, t in enumerate(
        (
            "python -B -S disks/replay.py",
            "python -B -S disks/near.py",
            "python -B -S disks/transfer_audit.py",
            "python -B -S ManyLoads/check.py --check",
        )
    ):
        at(63, 249 + 17 * j, t, 9.3, "mono", ink)
    head(351, "What was checked independently")
    para(
        L,
        372,
        "All 723 hard decisions and 237 controls passed two proof verifiers. They also passed a second input conversion and a perturbation envelope of 10⁻¹¹. The general-purpose solver Clarabel produced the same labels. Its proposal step took 9.41 CPU seconds, compared with 11.66 for the custom search. The proof checker needs neither optimizer.",
        515,
        bottom=425,
    )
    para(
        L,
        455,
        "The census command checks counts and decision rules. For a full per-case replay, fetch the fixed sources and regenerate the evidence using the commands in disks/RESULTS.md. Vendor measurements and their numerical witness matrices stay on the local machine.",
        515,
        bottom=500,
    )
    head(532, "Sources and related work")
    cites = [
        (
            "[1] L. Ausden, N. Ridler, A. Rumiantsev, J. Martens and X. Shang. Through measurements.",
            "https://doi.org/10.5281/zenodo.22658069",
        ),
        (
            "[2] F. Schmidt et al. Broadband dielectric analysis of clays.",
            "https://doi.org/10.5281/zenodo.15473270",
        ),
        (
            "[3] L. Lucci and L. Pessoa. S-parameter measurements of memristors.",
            "https://doi.org/10.5281/zenodo.20186567",
        ),
        (
            "[4] Carlucci, Bradde and Grivet-Talocia. Termination sensitivity and passivity.",
            "https://doi.org/10.1109/TCPMT.2024.3407526",
        ),
        (
            "[5] KYOCERA AVX design archives. Pinned file URLs, sizes and checksums.",
            "https://github.com/Toolbloxindex/PortBounds/blob/main/disks/transfer/inputs.csv",
        ),
    ]
    for j, (label, url) in enumerate(cites):
        link(L, 554 + 21 * j, label, url)
    link(
        L,
        664,
        "Source code, mathematical proofs and detailed limitations",
        "https://github.com/Toolbloxindex/PortBounds",
    )
    rule(L, 681, R, 681)
    caption(
        L,
        699,
        "The examples transform selected readings from [1] into perturbation budgets, models and sensitivity bounds. This research note offers no device qualification, engineering warranty or priority claim.",
    )
    link(
        L,
        734,
        "Source [1] is licensed under Creative Commons Attribution 4.0 International.",
        "https://creativecommons.org/licenses/by/4.0/",
        8.5,
    )
    finish()


def build():
    if not __debug__:
        raise SystemExit("enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--check", action="store_true")
    args = cli.parse_args()
    for fn in (first, method, transfer, jump, between, close):
        fn()
    c.save()
    if ISSUES:
        raise RuntimeError(sorted(ISSUES))
    v = dest.getvalue()
    doc = PdfReader(io.BytesIO(v))
    assert len(doc.pages) == len(doc.outline) == 6
    pages = [page.extract_text() for page in doc.pages]
    for j, k in enumerate(
        ("10.971", "Which side", "246,816", "169/1600", "1 / 3969", "Clarabel")
    ):
        assert k in pages[j], (k, pages[j][:120])
    print("pages", list(map(len, pages)), "bytes", len(v))
    p = HERE / "PortBounds.pdf"
    if args.check:
        assert p.read_bytes() == v
    else:
        p.write_bytes(v)


if __name__ == "__main__":
    build()
