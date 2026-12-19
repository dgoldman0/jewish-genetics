"""A static comparison of rephasing, with the two orders visible."""
from pathlib import Path
import sys

from offline import OUT, read

PATH = Path(__file__).resolve().parent/"figures/rephasing.svg"


def draw():
    rows = read(OUT/"summary.tsv")
    labels = dict(control="Original rephasing", vector="One CPU pass per boundary",
                  radeon="Radeon at boundaries", twin="Paired CPU scans")
    ink, gray, teal, rust = "#162c42", "#465b70", "#007366", "#a24724"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1080" height="610" viewBox="0 0 1080 610"',
           ' role="img" aria-labelledby="title desc">',
           '<title id="title">Rephasing time for two regions on chromosome 22</title>',
           '<desc id="desc">The single CPU pass over the reference per boundary had the shortest mean '
           'rephasing time with either imputation method. Each row shows two trial orders.</desc>',
           '<rect width="1080" height="610" fill="#fafbf9"/>',
           '<g font-family="DejaVu Sans,sans-serif">']

    def label(x, y, t, size=16, color=ink, weight=400, anchor="start"):
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                   f'fill="{color}" text-anchor="{anchor}">{t}</text>')

    def line(x, y, xx, yy, color, width=1):
        svg.append(f'<line x1="{x}" y1="{y}" x2="{xx}" y2="{yy}" stroke="{color}" stroke-width="{width}"/>')

    def mark(x, y, color, solid):
        fill = color if solid else "#fafbf9"
        svg.append(f'<circle cx="{x}" cy="{y}" r="5.4" stroke="{color}" stroke-width="2.6" fill="{fill}"/>')

    def xval(sec):
        return round(315+1000*(float(sec)-1.6), 2)

    label(32, 43, "Rephasing time for two regions on chromosome 22", 28, weight=700)
    label(32, 76, "Seconds spent rephasing a single public sample in two successive jobs. Shorter times are to the left.", 17, gray)
    for i, mode in enumerate(("original", "shared")):
        y = 118+222*i
        label(32, y, ["CPU imputation", "CPU and Radeon imputation"][i], 18, weight=700)
        label(1043, y, "Mean", 16, gray, 700, "end")
        line(32, y+11, 1043, y+11, "#b8c8d3")
        for j in range(7):
            x = 315+j*100
            line(x, y+12, x, y+157, "#d6dfe4")
            label(x, y+177, f"{1.6+.1*j:.1f}", 14, gray, anchor="middle")
        for k, method in enumerate(labels):
            r, = [v for v in rows if (v["imputation"], v["method"]) == (mode, method)]
            a, b = (xval(r["rephase_"+s+"_s"]) for s in ("first", "reverse"))
            c = y+34+36*k
            color = dict(control=gray, vector=teal, radeon=rust, twin=ink)[method]
            label(32, c+6, labels[method], 16, color, 700 if method == "vector" else 400)
            offset = 7 if abs(a-b) < 13 else 0
            line(a, c-offset, b, c+offset, color, 2)
            mark(a, c-offset, color, True)
            mark(b, c+offset, color, False)
            label(1043, c+6, f'{float(r["rephase_s"]):.3f} s', 17, color, 700, "end")
    mark(39, 553, gray, True)
    mark(193, 553, gray, False)
    label(55, 559, "First order", 16, gray)
    label(209, 559, "Reverse order", 16, gray)
    label(32, 591, "Both orders ran on a shared workstation. The lines join observations from the same pair of regions.", 15, gray)
    return "\n".join(svg+["</g>", "</svg>", ""])


if __name__ == "__main__":
    if "--check" in sys.argv:
        if PATH.read_text() != draw():
            raise ValueError("outdated figure")
    else:
        PATH.parent.mkdir(exist_ok=True)
        PATH.write_text(draw())
