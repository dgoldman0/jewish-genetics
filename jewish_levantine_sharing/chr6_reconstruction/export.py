"""Export one conditional haplotype, leaving every all-heterozygote site missing."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
VCF = HERE/"work/chr6_conditional.vcf"


def render():
    yield "##fileformat=VCFv4.2"
    yield "##reference=GRCh37"
    yield "##contig=<ID=6,length=171115067>"
    yield '##FILTER=<ID=Conditional,Description="Assumes an unchanged copy shared by four people">'
    yield '##FILTER=<ID=Unresolved,Description="All four people are heterozygous">'
    yield '##INFO=<ID=BASIS,Number=1,Type=String,Description="Pair fixing the possible shared base">'
    yield '##FORMAT=<ID=GT,Number=1,Type=String,Description="Conditional haploid allele">'
    yield "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tCONDITIONAL_CHR6"
    with (HERE/"outputs/sequence.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            gt = {r["ref"]: "0", r["alt"]: "1", ".": "."}[r["conditional_base"]]
            label = "Unresolved" if gt == "." else "Conditional"
            yield "\t".join([r["chrom"], r["bp"], r["rsid"], r["ref"], r["alt"], ".", label,
                             "BASIS="+r["decides"], "GT", gt])


if __name__ == "__main__":
    VCF.parent.mkdir(exist_ok=True)
    VCF.write_text("\n".join(render())+"\n")
    print(VCF.name)
