"""Render independent comparisons of the imputation schedule and the placement replay."""
from html import escape
import sys

from common import HERE, require
from summary import table, med

FIG = HERE/"figures/timing.svg"


def render():
    rows = table("batch_times")
    ref, gpu, mixed = table("reproduction")
    require(mixed["passed"] == "1" and ref["passed"] == "1", "completed replay")
    ink, green, gray, rust = "#183744", "#006b63", "#506573", "#95471b"
    out = ['<svg xmlns="http://www.w3.org/2000/svg" width="1010" height="594" viewBox="0 0 1010 594" role="img" aria-labelledby="title desc">',
           '<title id="title">Timing the two parts of the search</title>',
           '<desc id="desc">The first panel shows four ways to schedule the same chromosome work. The second panel compares two ways to reproduce all 33 tables of the medieval replay.</desc>',
           '<rect width="1010" height="594" fill="#fcfbf7"/>',
           '<g font-family="DejaVu Sans, sans-serif">']

    def text(x, y, s, size=16, color=ink, bold=False):
        weight = "bold" if bold else "normal"
        out.append(f'<text x="{x}" y="{y}" fill="{color}" font-size="{size}" font-weight="{weight}">{escape(s)}</text>')

    def line(x, y, width, height, color):
        out.append(f'<rect x="{x}" y="{y}" width="{width:.2f}" height="{height}" fill="{color}"/>')

    def bar(y, label, s, scale, color):
        text(28, y, label, 17)
        line(392, y-14, scale*s, 16, color)
        text(403+scale*s, y, f"{s:.1f} s", 16, color, True)

    text(28, 40, "Reconstructing chromosome 22 on the CPU", 24, ink, True)
    text(28, 73, "Four technical inputs from one alignment, 12 regions per input and 12 CPU threads.", 17, gray)
    for j, (size, threads, label) in enumerate(((1, 2, "Separate files"), (1, 1, "Separate files"),
                                               (4, 2, "Four files together"), (4, 1, "Four files together"))):
        group = [r for r in rows if int(r["threads"]) == threads and int(r["batch"]) == size]
        require(len(group) == 2, "replicates")
        bar(125+43*j, f"{label}  ·  {12//threads} regions at once", med(group, "wall_s"), 15, green if size == 1 else rust)
    text(28, 301, "Times include indexing. Both separate-file schedules gave the same calls.", 16, gray)
    text(28, 325, "Processing files together changed some calls and their confidence estimates.", 16, rust)
    line(28, 352, 953, 1, "#bacbc7")
    text(28, 398, "Replaying the complete medieval search", 24, ink, True)
    text(28, 430, "A separate test using all 22 autosomes and the same four CPU workers.", 17, gray)
    bar(478, "Original CPU computation", float(ref["elapsed_s"]), 6.9, gray)
    bar(521, "GPU counts and CPU weighting", float(mixed["elapsed_s"]), 6.9, green)
    text(28, 565, "Both runs reproduced all 33 archived tables byte for byte. Each ran once.", 16, gray)
    return "\n".join(out+["</g>", "</svg>"])+"\n"


if __name__ == "__main__":
    if "--check" in sys.argv:
        require(FIG.read_text() == render(), "timing figure")
        print("PASS timing figure")
    else:
        FIG.parent.mkdir(exist_ok=True)
        FIG.write_text(render())
