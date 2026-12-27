"""Run the established Beagle wrapper on the two isolated partner panels."""
from concurrent.futures import ThreadPoolExecutor

from panel import WORK, OUT, CASES, SEEDS, REPS, read, save, JAR, digest
import phase


def main():
    # The earlier wrapper checks each phased genotype against the input.
    # Only its output directory and the reported cohort size differ here.
    phase.WORK = WORK
    inventory = {r["input"]: r["sha256"] for r in read(OUT/"inputs.tsv")}
    assert digest(JAR) == inventory[JAR.name]
    sizes = {int(r["chrom"]): int(r["background"])+REPS+1 for r in read(OUT/"panels.tsv")}
    jobs = [(ch, side, seed) for ch in CASES for side in range(2) for seed in SEEDS[side]]
    with ThreadPoolExecutor(4) as pool:
        runs = list(pool.map(phase.phase, jobs))
    for r in runs:
        r["subjects"] = sizes[r["chrom"]]
    save(OUT/"phasing.tsv", runs)


if __name__ == "__main__":
    main()
