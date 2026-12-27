"""Run the seeded survey implementation of GEVA on independent modern chromosomes."""
import subprocess
from study import (old, np, WORK, OUT, MAP, KG, PANEL, FIRST, LAST, HG, modern_panel,
                   read, save, table, digest)


def target_genotypes(rows):
    evidence = []
    with np.load(PANEL) as d:
        for row in rows:
            p = int(row["bp"])
            i, = np.flatnonzero(d["hbp"] == p)
            j, = np.flatnonzero(d["bp"] == p)
            ab = row["ref"]+row["alt"]
            assert d["hab"][i] == d["ab"][j] == ab[::-1]
            def genotype(n):
                assert n in (0, 1, 2)
                return (ab[0]*2, ab, ab[1]*2)[n]
            def direct(n):
                assert n in (0, 2, 3)
                return "." if n == 3 else ab[n//2]
            x, reverse = old.ExactLiftover(old.CHAIN_FILE).lift_37_to_38("6", p)
            assert not reverse
            with old.pysam.VariantFile(HG) as f:
                rec, = [v for v in f.fetch("chr6", x-1, x) if v.ref+v.alts[0] == ab]
                evidence.append(dict(bp=p, rsid=row["rsid"], bp38=x, hgdp_id=rec.id,
                    aa_kg=row["aa"], aa_chimp=rec.info.get("AA_chimp", "."),
                    aa_ensembl=rec.info.get("AA_ensembl", "."),
                    R3359=genotype(d["hist"][0, i]), ROQ4=genotype(d["hist"][1, i]),
                    R3359_gp=f'{d["gp"][0, i]:.6f}', ROQ4_gp=f'{d["gp"][1, i]:.6f}',
                    R3359_raw=direct(d["raw"][0, i]), ROQ4_raw=direct(d["raw"][1, i]),
                    B0418=genotype(d["modern"][0, j]), B0462=genotype(d["modern"][1, j])))
    save("evidence", evidence)


def reference():
    lo, hi = FIRST-2000000, LAST+2000000
    ids = modern_panel()
    (WORK/"panel.txt").write_text("\n".join(ids)+"\n")
    bp, cm = np.loadtxt(MAP, skiprows=1, usecols=[0, 2], unpack=True)
    sl = slice(np.searchsorted(bp, lo)-1, np.searchsorted(bp, hi)+2)
    x, y = bp[sl], cm[sl]
    rate = np.diff(y)*1e6/np.maximum(1, np.diff(x))
    m = WORK/"kg.map"
    np.savetxt(m, np.column_stack([np.full(len(x), 6), x, np.r_[rate, rate[-1]], y]),
               fmt=["chr%i", "%i", "%.9f", "%.9f"], comments="",
               header="Chromosome Position(bp) Rate(cM/Mb) Map(cM)")
    vcf = WORK/"kg.vcf"
    cmd = [old.BCFTOOLS, "query", "-S", WORK/"panel.txt", "-r", f"6:{lo}-{hi}",
           "-f", "%POS\t%ID\t%REF\t%ALT[\t%GT]\n", KG]
    last = n = 0
    with vcf.open("w") as out, subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True) as proc:
        old.write_vcf_header(out, "6", ids)
        for line in proc.stdout:
            p, rs, ref, alt, gts = line.rstrip().split("\t", 4)
            assert gts.count("|") == 200 and "." not in gts
            if int(p) <= last or gts.count("1") in (0, 400):
                continue
            last = int(p)
            print("6", p, rs, ref, alt, ".", "PASS", ".", "GT", gts, sep="\t", file=out)
            n += 1
        assert proc.wait() == 0
    save("geva_inputs", [dict(file=p.name, sha256=digest(p), n_markers=n, people=len(ids))
                         for p in (vcf, m, WORK/"panel.txt")])
    return vcf, m


def main():
    assert not any(int(r["two_people"]) for r in read(OUT/"branch_gate.tsv"))
    positions = sorted({int(r["bp"]) for r in read(OUT/"selected.tsv") if r["bp"] != "."})
    hits = [r for r in read(OUT/"alleles.tsv") if int(r["bp"]) in positions]
    assert hits and len(hits) == len(positions)
    target_genotypes(hits)
    print("Replaying known-age mutations")
    control, check = old.run_msprime_controls(WORK/"controls")
    expected = table("stage2_geva_controls")
    assert [{k: str(v) for k, v in row.items()} for row in control] == expected
    save("controls", control)
    print("Reproduced", len(control), "control rows. Preparing reference genomes.")
    vcf, genetic_map = reference()
    # Keep the binary cache separate for each distinct input.
    tag = "markers_"+digest(vcf)[:12]+"_"+digest(genetic_map)[:12]
    ages, rep = old.run_geva_binary(WORK, tag, vcf.name, ["--map", genetic_map.name],
                                     positions, [5000, 10000, 20000])
    by_pos = {int(r["bp"]): r for r in hits}
    assert len(ages) == 18*len(positions)
    for r in ages:
        assert int(by_pos[r["pos_bp"]]["alt_400"]) == r["ac_geva"]
        if r["clock"] == "J":
            print(r["pos_bp"], r["ne"], r["filtered"], r["median_gen"], "generations")
    save("ages", ages)
    save("repeats", [dict(panel="controls" if "cluster_id" in r else "markers",
                           **{k: v for k, v in r.items() if k not in ("cluster_id", "panel")})
                     for r in check+rep])


if __name__ == "__main__":
    main()
