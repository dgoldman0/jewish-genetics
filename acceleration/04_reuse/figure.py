"""Plot complete replays with measured external load."""
from pathlib import Path
import sys

from tabulate_results import table

PATH = Path(__file__).resolve().parent/"figures/replay.svg"


def draw():
    data = {r["method"]: r for r in table("summary")}
    ink, gray = "#192e40", "#43586c"
    palette = ("#13786a", "#4274aa", "#c0ced5")
    lines = ['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="540" viewBox="0 0 1060 540"',
             ' role="img" aria-labelledby="title description">',
             '<title id="title">Fresh and incremental medieval search times</title>',
             '<desc id="description">A compact cache of 1,989 direct measurements and 43 panel rows '
             'reduced a complete search to under seven seconds when adding 78 requests.</desc>',
             '<rect width="1060" height="540" fill="#fbfbf8"/>',
             '<g font-family="DejaVu Sans,sans-serif">']

    def text(x, y, t, size=16, color=ink, weight=400, anchor="start"):
        lines.append(f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
                     f'fill="{color}" text-anchor="{anchor}">{t}</text>')

    def rect(x, y, w, h, color):
        lines.append(f'<rect x="{x:.3f}" y="{y}" width="{w:.3f}" height="{h}" fill="{color}"/>')

    text(32, 41, "What changed the time to rerun the search?", 27, weight=700)
    text(32, 73, "Other work averaged 12.1 logical CPUs in use, except during the Radeon run (9.2).", 17, gray)
    for i, (x, name) in enumerate(((32, "Calibration"), (218, "Scoring pairs"), (420, "Input preparation, checks and all other work"))):
        rect(x, 98, 22, 15, palette[i])
        text(x+32, 112, name, 16)
    base = 270
    text(32, 154, "Fresh calculation of 2,067 comparisons", 18, weight=700)
    text(32, 335, "Reusing the compact cache", 18, weight=700)
    text(1025, 154, "Elapsed time", 15, gray, 600, "end")
    for t in range(0, 121, 20):
        x = base+5.35*t
        for y, h in ((169, 124), (350, 84)):
            rect(x, y, 1, h, "#dae1e3")
        text(x, 459, str(t), 14, gray, anchor="middle")
    for key, label, y in (("cpu_busy", "CPU", 189), ("npu", "CPU and NPU", 233),
                          ("radeon", "CPU and Radeon", 277), ("compact", "78 new comparisons", 370),
                          ("compact_repeat", "No new comparisons", 414)):
        r = data[key]
        text(32, y+6, label, 17)
        x = base
        for color, metric in zip(palette, ("calibration_s", "pairs_s", "remaining_s")):
            width = 5.35*float(r[metric])
            rect(x, y-12, width, 24, color)
            x += width
        text(1025, y+6, f'{float(r["elapsed_s"]):.2f} s', 17, ink, 600, "end")
    cost = float(table("compact")[0]["elapsed_s"])
    text(32, 498, f"Cache construction took {cost:.2f} seconds separately. The panel and the marker split stayed fixed.", 16, ink)
    text(32, 523, "All five runs reproduced the same 33 tables. Each timing comes from one two-worker replay.", 15, gray)
    return "\n".join(lines+["</g>", "</svg>", ""])


if __name__ == "__main__":
    if "--check" in sys.argv:
        if PATH.read_text() != draw():
            raise ValueError("outdated figure")
    else:
        PATH.parent.mkdir(exist_ok=True)
        PATH.write_text(draw())
