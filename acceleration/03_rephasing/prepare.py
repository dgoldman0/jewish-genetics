"""Verify and extract the public single-file slice into this study only."""
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
WORK, OUT = HERE/"work", HERE/"outputs"
BASE = HERE.parent/"02_glimpse"
sys.path.insert(0, str(BASE))
import pilot
from common import digest, read, require, write, source
from regions import BCF, PHASE

BINARY = WORK/"build/phase/bin/GLIMPSE2_phase"
LIST = WORK/"one.txt"
CONTROL = {int(r["region"]): r for r in read(pilot.PILOT/"outputs/chunks.tsv") if r["trial"] == "1"}


def prepare():
    # Reuse the previous input checks, filters and provenance writer verbatim.
    WORK.mkdir(exist_ok=True)
    pilot.WORK, pilot.LIST = WORK, LIST
    pilot.setup()
    old = {r["source"]:r for r in read(BASE/"outputs/inputs.tsv")}
    rows = read(WORK/"data.tsv")
    for row in rows:
        require(row == old[row["source"]], row["source"])
    require(LIST.read_text() == f"{WORK/'chr22.bam'}\t{pilot.HVAR}\n", "single target")
    print("Verified prior single-file input and public slice")


if __name__ == "__main__":
    prepare()
