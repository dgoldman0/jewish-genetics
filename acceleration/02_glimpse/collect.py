"""Add the extra field audit and record resource use for the completed comparison commands."""

from report import HERE, OUT, table
from common import require, source, write

rows = []
for tag in ("single", "parallel", "fields", "workload", "schedule"):
    if tag == "schedule" and not (OUT/"schedule.tsv").exists():
        continue
    if tag == "workload" and not (OUT/"batch_timing.tsv").exists():
        continue
    if tag == "parallel" and not (OUT/"parallel.tsv").exists():
        continue
    path = HERE/"work"/(tag+".time")
    lines = [v.strip() for v in path.read_text().splitlines()]
    def field(key):
        return next(v.rsplit(": ", 1)[1] for v in lines if v.startswith(key))
    minutes, seconds = field("Elapsed").split(":")
    rows.append(dict(step=tag, wall_s=round(60*int(minutes)+float(seconds), 2),
                     max_rss_kib=int(field("Maximum resident")), exit_status=int(field("Exit status"))))
    require(rows[-1]["exit_status"] == 0, tag)
write("resources", rows, OUT)
inputs = [r for r in table("inputs") if r["source"] != "acceleration/02_glimpse/fields.py"]
inputs.append(source(HERE/"fields.py", "GLIMPSE2 follow-up field audit", "repo"))
write("inputs", inputs, OUT)

# External controls have wall times only. Make unavailable fields explicit.
times = table("timing")
for row in times:
    if row["method"] == "installed":
        for k, v in row.items():
            if v == "" and k.endswith("_s") and k != "elapsed_s":
                row[k] = "NA"
write("timing", times, OUT)
