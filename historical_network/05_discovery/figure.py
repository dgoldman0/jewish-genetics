"""Plot the two predictions using the same scale and equal weight per starting person."""
from html import escape
import sys
from records import HERE, OUT, read, require

FIG = HERE/"figures/predictions.svg"
LABELS = {
    "I33886.TW": "Hvar",
    "HNJ015.AG": "Hajdúnánás",
    "KFJ043.AG": "Kunszállás",
    "LEO098.AG": "Leobersdorf",
    "MGS001.AG": "Mödling",
    "MGS292.AG": "Mödling",
}


def render():
    data = {(r["group"], r["target"]): float(r["gain"])*100
            for r in read(HERE/"comparison/outputs/subsets.tsv")
            if r["group"] in LABELS and r["gain"] != "NA"}
    for r in read(OUT/"transfer.tsv"):
        if r["omit_partner_site"] == "none":
            data["mean", r["target"]] = float(r["gain"])*100
    require(len(data) == 14 and min(data.values()) > -6 and max(data.values()) < 4, "plot bounds")
    ink, teal, ochre, gray = "#1a343f", "#006c64", "#984516", "#526671"
    svg = ['<svg xmlns="http://www.w3.org/2000/svg" width="1060" height="545" viewBox="0 0 1060 545" role="img" aria-labelledby="title desc">',
           '<title id="title">Whose DNA does a new partner predict?</title>',
           '<desc id="desc">Mismatch falls for all six starting people. At gaps in their DNA, mismatch to the opposite burial rises for five of six starts.</desc>',
           '<rect width="1060" height="545" fill="#fcfbf7"/>',
           '<g font-family="DejaVu Sans, sans-serif">']

    def text(x, y, s, size=16, color=ink, bold=False, align="start"):
        weight = "bold" if bold else "normal"
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{align}">{escape(str(s))}</text>')

    def line(x, y, u, v, color, width=1):
        svg.append(f'<line x1="{x}" y1="{y}" x2="{u}" y2="{v}" stroke="{color}" stroke-width="{width}"/>')

    text(26, 41, "Whose DNA does a new partner predict?", 26, ink, True)
    text(26, 73, "Reduction in mismatch relative to peers at the partner’s site, in percentage points", 17)
    svg.append('<rect x="18" y="413" width="1024" height="49" fill="#eef1eb"/>')
    text(26, 117, "Starting person", 16, ink, True)
    for x, label in [(471, "Starting person’s own DNA"), (851, "Other burial on the path")]:
        text(x, 117, label, 16, ink, True, "middle")
        for tick in range(-6, 5, 2):
            offset = x+27*(tick+1)
            text(offset, 146, str(tick).replace("-", "−"), 14, gray, False, "middle")
            line(offset, 155, offset, 452, "#819499" if not tick else "#d7ddda", 1.6 if not tick else 1)
    for i, name in enumerate([*LABELS, "mean"]):
        avg = name == "mean"
        y = 176+42*i+(9 if avg else 0)
        text(26, y+5, "Equal-weight mean" if avg else LABELS[name], 16, ink, avg)
        if not avg:
            text(161, y+5, name.split(".")[0], 15, gray)
        for origin, target in [(498, "start"), (878, "opposite")]:
            d = data[name, target]
            color = teal if d > 0 else ochre
            end = round(origin+d*27, 3)
            line(origin, y, end, y, color, 5 if avg else 3)
            svg.append(f'<circle cx="{end}" cy="{y}" r="5.5" fill="{color}"/>')
            text(end+(12 if d > 0 else -12), y+5, f"{d:+.2f}".replace("-", "−"),
                 15, color, avg, "start" if d > 0 else "end")
    text(26, 493, "Positive values indicate better prediction. Both tests use a chromosome withheld from discovery.", 16)
    text(26, 521, "The right panel uses only positions missing in the starting person. The six starts came from four intervals.", 16)
    return "\n".join(svg+["</g></svg>", ""])


if __name__ == "__main__":
    if "--check" in sys.argv:
        require(FIG.read_text() == render(), "figure")
    else:
        FIG.parent.mkdir(exist_ok=True)
        FIG.write_text(render())
