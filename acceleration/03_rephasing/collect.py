"""Keep only the compact process resource record from the serial comparison."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"01_pilot"))
from common import require, write


def collect():
    lines = (HERE/"work/check.time").read_text().splitlines()

    def field(prefix):
        value, = [s.split(": ")[-1].strip() for s in lines if s.strip().startswith(prefix)]
        return value

    elapsed = 0.
    for part in field("Elapsed (wall clock)").split(":"):
        elapsed = elapsed*60+float(part)
    require(field("Exit status") == "0" and elapsed > 0, "comparison incomplete")
    row = dict(command="bench.py", wall_s=round(elapsed, 2), user_s=field("User time"),
               system_s=field("System time"), peak_kib=field("Maximum resident set size"),
               exit_status=0)
    write("resources", [row], HERE/"outputs")
    print(row)


if __name__ == "__main__":
    collect()
