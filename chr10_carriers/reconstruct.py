"""Build templates from the named trainers and align unphased survey calls."""
import hashlib

import h5py
import numpy as np

from registry import TRIO, EARLIER, master, read, check, write

START, END = 79_258_451, 92_472_343
ALLOWED = {"AC", "CA", "TG", "GT", "AG", "GA", "TC", "CT"}
TV = {"AC", "CA", "TG", "GT", "AT", "TA", "CG", "GC"}


class Region:
    def __init__(self, h5, snp, panel, people, digest):
        with h5py.File(h5) as h:
            ids = h["samples"][:].astype(str).tolist()
            pos = h["variants/POS"][:]
            take = (pos >= START) & (pos <= END)
            self.pos = pos[take]
            self.cm = h["variants/MAP"][:][take].astype(float) * 100
            self.freq = h["variants/AF_ALL"][:][take].astype(float)
            ref = h["variants/REF"][:][take].astype(str)
            alt = h["variants/ALT"][:][take].astype(str)
            gp = h["calldata/GP"][:][take]
        check(len(ids) == 32 and np.all(np.diff(self.pos) > 0) and
              np.all(np.diff(self.cm) >= 0) and np.all(np.isfinite(gp)), "diploid grid")
        self.ids = ids
        self.gp = gp
        self.ref, self.alt = ref, alt
        self.tv = np.array([r + a in TV for r, a in zip(ref, alt)])
        self.dosage = gp.argmax(axis=2)
        self.sure = gp.max(axis=2) >= 0.99
        self.quarter = np.searchsorted(np.linspace(102.03, 118.43, 5)[1:-1], self.cm, side="right")
        self.raw = self.align(snp, panel, people, digest, ref, alt)

    def align(self, snp, panel, people, digest, ref, alt):
        positions, duplicate = {}, set()
        with snp.open() as f:
            for j, line in enumerate(f):
                _, chrom, _, pos, a, b = line.split()
                if chrom != "10" or not START <= int(pos) <= END:
                    continue
                p = int(pos)
                if p in positions:
                    duplicate.add(p)
                positions[p] = j, a, b
        check(j + 1 == 1243531, "survey marker count")
        projection = []
        for k, p in enumerate(self.pos):
            if p in duplicate or p not in positions:
                continue
            col, a, b = positions[p]
            if a+b in ALLOWED and {a, b} == {ref[k], alt[k]}:
                # In this packed grid code 2 is A1, code 0 is A2.
                projection.append((k, col, 2 if a == alt[k] else 0))
        k, col, alt_code = np.array(projection).T
        self.projected = np.zeros(self.pos.size, bool)
        self.projected[k] = True
        with np.load(panel, allow_pickle=False) as z:
            check(str(z["snp_sha256"]) == digest and
                  z["genetic_id"].astype(str).tolist() == [p["genetic_id"] for p in people],
                  "matrix order and map")
            packed = z["packed_mat"]
            check(packed.shape == (len(people), (1243531+3)//4), "packed matrix")
            code = (packed[:, col//4] >> (6-2*(col % 4)).astype(np.uint8)) & 3
        self.heterozygous = int((code == 1).sum())
        raw = np.full((len(people), self.pos.size), -1, dtype=np.int8)
        raw[:, k] = np.where((code == 0) | (code == 2), code == alt_code, -1)
        return raw

    def reconstruct(self, trainers, require=1):
        # Neither missingness nor imputed genotypes of a left-out person enter this selection.
        cols = [self.ids.index(t) for t in trainers]
        calls = self.dosage[:, cols]
        use = (self.freq >= .05) & (self.freq <= .95) & self.sure[:, cols].all(axis=1)
        ref = (calls == 0).sum(axis=1)
        alt = (calls == 2).sum(axis=1)
        conflict = (ref > 0) & (alt > 0)
        fixed = use & ~conflict & ((ref + alt) >= require)
        allele = (alt > 0).astype(np.int8)
        projection = fixed & self.projected
        content = "".join(f"{p}\t{a}\n" for p, a in zip(self.pos[fixed], allele[fixed]))
        record = dict(trainers=",".join(trainers), required_homozygotes=require,
                      confident=use.sum(), conflicts=(use & conflict).sum(), fixed=fixed.sum(),
                      fixed_tv=(fixed & self.tv).sum(), projected=projection.sum(),
                      projected_tv=(projection & self.tv).sum(),
                      allele_sha256=hashlib.sha256(content.encode()).hexdigest())
        return fixed, allele, record

    def diploid(self, target, fixed, allele):
        j = self.ids.index(target)
        confident = fixed & self.sure[:, j]
        opposite = confident & (self.dosage[:, j] == 2*(1-allele))
        return dict(target=target, n=confident.sum(), incompatible=opposite.sum(),
                    tv=(confident & self.tv).sum(), tv_incompatible=(opposite & self.tv).sum())

    def audit(self, repo, out, people):
        old = {row["genetic_id"]: row for row in read(repo / EARLIER)}
        fixed, allele, rec = self.reconstruct(TRIO)
        check((rec["confident"], rec["conflicts"], rec["fixed"]) == (4242, 0, 3740),
              "original reconstruction")
        raw_ids = [p["master_id"] for p in people]
        audits = []
        for j, name in enumerate(self.ids):
            dip = self.diploid(name, fixed, allele)
            check(dip["n"] == int(old[name]["n_gp99_pinned"]) and
                  dip["incompatible"] == int(old[name]["n_incomp_hstar"]), name)
            i = raw_ids.index(master(name))
            raw = self.raw[i]
            hom = self.sure[:, j] & (self.dosage[:, j] != 1) & (raw >= 0)
            same = hom & (raw * 2 == self.dosage[:, j])
            check(same.sum() > 0.90 * hom.sum(), f"allele alignment {name}")
            audits.append(dict(**dip, survey_id=people[i]["genetic_id"],
                               homozygous=hom.sum(), concordant=same.sum(),
                               tv_homozygous=(hom & self.tv).sum(),
                               tv_concordant=(same & self.tv).sum()))
        write(out, "diploid", audits)
        write(out, "grid", [dict(start=START, end=END, sites=len(self.pos),
                                 first_cm=f"{self.cm.min():.6f}", last_cm=f"{self.cm.max():.6f}",
                                 aligned=self.projected.sum(), heterozygous_calls=self.heterozygous)])
        print("Reproduced 32 diploid comparisons.", rec)
        print("Raw versus confident homozygotes, minimum concordance",
              min(r["concordant"]/r["homozygous"] for r in audits))
