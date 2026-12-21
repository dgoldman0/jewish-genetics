"""Show the search order and the three archived chromosome 10 intervals."""
from html import escape
import sys
from study import HERE, OUT, key, read, require

FIG = HERE/"figures"/"trio.svg"


def render():
    rows = read(OUT/"trios.tsv")
    require(len(rows) == 3 and len({r["trio"] for r in rows}) == 1, "one common trio")
    path, = [r for r in read(OUT/"paths.tsv") if r["retained"] == "100" and r["model"] == "expand"
             and r["including_endpoints"] == "1"]
    a, b, c = [path[k] for k in ("root", "via", "target")]
    segments = {(r["a"], r["b"]): r for r in rows}
    first = rows[0]
    ch = first["chrom"]
    lo, hi = float(first["shared_start"]), float(first["shared_end"])
    calls = {(r["origin"], r["target"]): r for r in read(OUT/"audit_log.tsv")
             if r["root"] == a and r["retained"] == "100" and r["model"] == "expand"}
    require((a, c) not in calls and (a, b) in calls and (b, c) in calls, "route")

    def rank(x, y):
        r = segments[key(x, y)]
        return r["rank_from_a" if x == r["a"] else "rank_from_b"]

    name = {k: k.split(".")[0] for k in (a, b, c)}
    ink, teal, brown, muted = "#163643", "#00685f", "#934424", "#455f68"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="582" viewBox="0 0 1060 582" role="img" aria-labelledby="title desc">',
           '<title id="title">How the search reached a second person in Erfurt</title>',
           f'<desc id="desc">{name[c]} ranked {rank(a,c)} from {name[a]} and {rank(b,c)} from {name[b]}. '
           f'The three pairs overlap for {hi-lo:.1f} centimorgans on chromosome {ch}.</desc>',
           '<rect width="1060" height="582" fill="#fcfbf7"/>',
           '<g font-family="DejaVu Sans, sans-serif">']

    def text(x, y, msg, size=16, color=ink, bold=False, anchor="start"):
        weight = "bold" if bold else "normal"
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" '
                   f'text-anchor="{anchor}">{escape(str(msg))}</text>')

    def line(x1, y1, x2, y2, color, width=1):
        svg.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{color}" stroke-width="{width}"/>')

    def arrow(x, y, color):
        svg.append(f'<path d="M{x} {y} l-11 -6 v12 z" fill="{color}"/>')

    text(32, 44, "How the search reached a second person in Erfurt", 27, ink, True)
    for i, k in enumerate((a, b, c)):
        x = 106 + 424*i
        text(x, 100, name[k], 23, ink, True, "middle")
        text(x, 126, "Tàrrega" if k.startswith("ROQ") else "Erfurt", 17, muted, False, "middle")
    for i, pair in enumerate(((a, b), (b, c))):
        x = 318+424*i
        text(x, 90, f'Round {calls[pair]["cycle"]}  ·  rank {rank(*pair)}', 17, teal, True, "middle")
        line(x-130, 107, x+120, 107, teal, 3)
        arrow(x+130, 107, teal)
    svg.append(f'<path d="M106 144 V174 H954 V144" fill="none" stroke="{brown}" stroke-dasharray="6 5" stroke-width="2"/>')
    text(530, 164, f'Rank {rank(a, c)} from {name[a]}  ·  direct comparison checked after the search', 17, brown, True, "middle")
    line(32, 210, 1028, 210, "#c4cfcb")
    text(32, 251, f"Chromosome {ch}", 22, ink, True)
    text(32, 279, "Each bar shows an archived segment that passed both checks for that pair.", 17, muted)

    def pos(v):
        return round(265+(float(v)-100)*33.5, 3)

    svg.append(f'<rect x="{pos(lo)}" y="341" width="{pos(hi)-pos(lo):.3f}" height="145" fill="#d9ebe3"/>')
    for tick in range(100, 123, 2):
        x = pos(tick)
        text(x, 327, tick, 14, muted, False, "middle")
        line(x, 341, x, 486, "#c0ceca")
    text(32, 327, "Map in centimorgans", 15, muted)
    for i, (u, v) in enumerate(((a, b), (b, c), (a, c))):
        y = 364 + 50*i
        r = segments[key(u, v)]
        color = brown if i == 2 else teal
        text(32, y+6, f"{name[u]}  /  {name[v]}", 17, color, True)
        require(100 <= float(r["start_cm"]) < float(r["end_cm"]) <= 122, "axis")
        line(pos(r["start_cm"]), y, pos(r["end_cm"]), y, color, 13)
    for x in (pos(lo), pos(hi)):
        line(x, 341, x, 506, ink, 1.6)
    line(pos(lo), 505, pos(hi), 505, ink, 1.6)
    text((pos(lo)+pos(hi))/2, 535, f"All three pairs overlap for {hi-lo:.1f} centimorgans", 18, ink, True, "middle")
    svg.extend(["</g>", "</svg>"])
    return "\n".join(svg)+"\n"


if __name__ == "__main__":
    figure = render()
    if "--check" in sys.argv:
        require(FIG.read_text() == figure, "trio figure differs")
        print("PASS chromosome 10 figure")
    else:
        FIG.parent.mkdir(exist_ok=True)
        FIG.write_text(figure)
