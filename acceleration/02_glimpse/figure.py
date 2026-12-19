"""Static comparison at the scale of three serial regions, including launch and output."""
from html import escape
import sys

from report import HERE, require, table

FILE = HERE/"figures/regional.svg"


def draw():
    groups = {r["method"]: r for r in table("summary")
              if r["regions"] == "0,6,14" and r["schedule"] == "serial"}
    profile = {r["method"]: r for r in table("profile")}
    ink, muted, teal, orange, pale = "#183744", "#526876", "#006B63", "#A64B17", "#FCFBF7"
    result = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1000 528" width="1000" height="528" '
        'role="img" aria-labelledby="title desc">',
        '<title id="title">Where the reconstruction saved time</title>',
        '<desc id="desc">Elapsed seconds across three separate regions for the same Hvar sample. '
        'Below, a breakdown of where the rebuilt CPU version and the mixed version spent their time.</desc>',
        f'<rect width="1000" height="528" fill="{pale}"/>',
        '<g font-family="DejaVu Sans, sans-serif">']

    def label(x, y, value, size=16, fill=ink, bold=False, anchor="start"):
        weight = "bold" if bold else "normal"
        result.append(f'<text x="{x:.2f}" y="{y}" font-size="{size}" font-weight="{weight}" '
                      f'fill="{fill}" text-anchor="{anchor}">{escape(value)}</text>')

    def rect(x, y, w, h, color):
        result.append(f'<rect x="{x:.2f}" y="{y}" width="{w:.2f}" height="{h}" fill="{color}"/>')

    label(28, 40, "Reconstructing three regions of chromosome 22", 25, bold=True)
    label(28, 72, "One public alignment, one region at a time. Both rounds include startup and writing the results.", 17, muted)
    methods = [("installed", "Installed CPU"), ("packed", "CPU with faster reference packing"),
               ("combined", "CPU and GPU with copied checkpoints"),
               ("direct", "CPU and GPU with shared checkpoints")]
    scale = 472/max(float(r["median_s"]) for r in groups.values())
    for j, (key, name) in enumerate(methods):
        s = float(groups[key]["median_s"])
        y, color = 122 + j*40, teal if j > 1 else muted
        label(28, y, name, 17)
        rect(389, y-15, s*scale, 18, color)
        label(400+s*scale, y, f"{s:.2f} s", 17, color, True)
    rect(28, 275, 944, 1, "#bacbc7")
    label(28, 318, "Time inside the rebuilt program", 23, bold=True)
    label(28, 348, "Mean seconds across the same two rounds. The CPU control here includes the timing code.", 16, muted)
    for j, (key, name) in enumerate([("cpu", "CPU control"), ("direct", "Shared checkpoints")]):
        p = profile[key]
        y = 399 + 44*j
        label(28, y, name, 17)
        x = 225
        for h, (k, color) in enumerate([("reference_s", orange), ("posterior_s", teal),
                                         ("rephase_s", ink), ("remaining", muted)]):
            seconds = float(p[k]) if h < 3 else float(p["other_person_s"])+float(p["outside_s"])
            w = 720/float(profile["cpu"]["elapsed_s"])*seconds
            rect(x, y-21, w, 29, color)
            label(x+w/2, y, f"{seconds:.2f}", 14, "#ffffff", True, "middle")
            x += w
    for x, color, name in [(28, orange, "Prepare references"), (273, teal, "Infer probabilities"),
                           (530, ink, "Rephase"), (700, muted, "All remaining work")]:
        rect(x, 484, 14, 14, color)
        label(x+23, 497, name, 16)
    return "\n".join(result+["</g>", "</svg>"])+"\n"


if __name__ == "__main__":
    if "--check" in sys.argv:
        require(FILE.read_text() == draw(), "time comparison figure")
    else:
        FILE.parent.mkdir(exist_ok=True)
        FILE.write_text(draw())
