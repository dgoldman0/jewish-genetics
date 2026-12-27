"""Retrieve the frozen public archive and materialize only the chromosome 6 slice."""
import subprocess
import pysam

from locus import WORK, BIO, SRA, SAM, SRC, RAW, source, check_sra, save, record, verify_prior, chunk


def retrieve():
    if not SRA.is_file():
        tmp = SRA.with_suffix(".sra.part")
        subprocess.run([BIO/"aria2c", "-x", "4", "-s", "4", "-k", "10M", "--file-allocation=none",
                        "--max-tries=15", "--retry-wait=10", "--timeout=120", "--connect-timeout=30",
                        "--lowest-speed-limit=1K", "--continue=true", "--auto-file-renaming=false",
                        "--summary-interval=120", "--console-log-level=warn", "--show-console-readout=false",
                        "-d", WORK, "-o", tmp.name, source()["url"]], check=True)
        assert not tmp.with_name(tmp.name+".aria2").exists()
        check_sra(tmp)
        tmp.rename(SRA)
    check_sra(SRA)
    save(WORK/"sra.tsv", [record(SRA, SRA.name, SRC+" SRA Normalized")])
    print("Verified original public archive", SRA.stat().st_size, "bytes")


def extract():
    # The buffered 1000 Genomes chunk lies wholly inside this slice.
    chunk()
    cmd = [SAM, "--header", "--aligned-region", "6:99000000-103600000", SRA]
    with subprocess.Popen(cmd, stdout=subprocess.PIPE) as sam:
        subprocess.run([BIO/"samtools", "sort", "-@", "1", "-o", RAW, "-"], stdin=sam.stdout, check=True)
        assert sam.wait() == 0
    pysam.index(str(RAW))
    with pysam.AlignmentFile(RAW) as bam:
        assert bam.get_reference_length("1") == 249250621 and bam.header["HD"]["SO"] == "coordinate"
        assert bam.get_reference_length("6") == 171115067 and bam.mapped > 0
        print("GRCh37 records in slice", bam.mapped)


if __name__ == "__main__":
    verify_prior()
    retrieve()
    extract()
