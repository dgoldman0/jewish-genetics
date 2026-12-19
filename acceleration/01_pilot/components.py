"""Summarize reported GLIMPSE2 stage seconds from pilot logs only."""
import re

from common import OUT, WORK, read, require, write


def main():
    records = []
    for r in read(OUT/"chunks.tsv"):
        log = WORK / f'run{r["trial"]}_{int(r["region"]):02d}.log'
        txt = log.read_text().splitlines()
        values = {}
        for k, prefix, count in (("hmm", "HMM imputation", 21),
                                 ("selection", "sparsePBWT selection", 20),
                                 ("parse", "Binary reference panel parsing", 1),
                                 ("bam", "Reading BAM files done", 1),
                                 ("write", "BCF writing", 1)):
            matches = [m for line in txt if line.strip().startswith("* "+prefix)
                       if (m := re.search(r"\(([0-9.]+)s\)", line))]
            require(len(matches) == count, (log.name, k, len(matches)))
            values[k+"_s"] = round(sum(float(m[1]) for m in matches), 2)
        records.append(dict(trial=r["trial"], region=r["region"], **values))
    write("components", records)


if __name__ == "__main__":
    main()
