"""Panel identities, five-centimorgan blocks and common table format."""
from pathlib import Path
import csv
import numpy as np

HERE = Path(__file__).resolve().parent
OUT, WORK = HERE / "outputs", HERE / "work"
DONORS = ["Poland", "Ukraine", "OldRus", "Ivanovo", "Czechia", "Hungary", "Estonia", "Russian"]
ANCIENT = {
    "Ukraine": ("Ukraine_EarlyMedieval", "Shotgun"),
    "OldRus": ("Russia_EarlyMedieval_Viking_OldRus", "Shotgun"),
    "Ivanovo": ("Russia_Ivanovo_EarlyMedieval Russia_Ivanovo_Medieval", "1240k"),
    "Czechia": ("Czechia_EarlyMedieval_EarlySlav Czechia_Medieval", "1240k"),
    "Hungary": ("Hungary_Medieval", "Shotgun"),
    "Estonia": ("Estonia_Medieval", "Shotgun"),
    "Tuscany": ("Italy_Tuscany_EarlyMedieval", "1240k"),
    "Levant": ("Israel_MLBA", "1240k"),
    "Sargatka": ("Russia_EIA_IA_Sargatka", "1240k"),
    "Kazakhstan": ("Kazakhstan_Medieval_Nomad", "Shotgun"),
    "Mongolia": ("Mongolia_Arkhangai_EarlyMedieval", "1240k"),
    "Kola": ("Russia_BolshoyOleniyOstrov_MBA", "1240k"),
    "Jinan": ("China_Jinan_LiuJiaZhuang_Shang", "1240k"),
}
PROXIES = list(ANCIENT)[-5:]
FIT = ["French","Sardinian","BedouinB","Adygei","Kalash"]
CHECK = ["Orcadian","Palestinian","English"]
EAST = ["Han","Yakut","Oroqen","Dai","Finnish","Hazara","Karitiana","Papuan"]
TEST = ["Han_Mbuti","Han_Yoruba","Han_Karitiana","Han_Papuan"]
MED = ["Erfurt_EU","Erfurt_ME","Norwich","Tarrega_West","Tarrega_Iberian"]
ORIG = dict(Knaan_ErfEU=MED[0], Ashkenaz_ErfME=MED[1], Poland_EarlySlav_SG="Poland")
BASE = dict(modern=["TSI","Druze","Poland"], ancient=["Tuscany","Levant","Hungary"])
CONTROL = ["IBS","CEU","GBR","Spanish"]
KH = {"FranceJewF":"France_J","ItalyJew":"Italy_J","Morocco_Jews":"Morocco_J","Iraq_Jews":"Iraq_J",
      "IranJew":"Iran_J","Iranian_Jews":"Iran_J","Georgia_Jews":"Georgia_J","Azerbaijan_Jews":"Azerbaijan_J",
      "Uzbekistan_Jews":"Uzbekistan_J","Yemen_Jews":"Yemen_J","Iranians":"Iran","Georgians":"Georgia",
      "azerB":"Azerbaijan","azerE":"Azerbaijan","azerF":"Azerbaijan","azerb":"Azerbaijan",
      "Uzbeks":"Uzbekistan","uzbek":"Uzbekistan",
      "Sicily":"Sicily","Cypriots":"Cyprus","Lebanese":"Lebanon","Moroccans":"Morocco",
      "French":"FR_control","Han":"CN_control","Yemenese":"Yemen","Turks":"Turkey","Spaniards":"Spain",
      "ItalyAbruzzo":"Abruzzo","Syrians":"Syria","Lithuanians":"Lithuania","Ukrainian":"Ukraine_array"}
AJ = ["Ashkenazi_E","Ashkenazi_W"]
JEWS = AJ + ["Turkey_J"] + sorted({x for x in KH.values() if x.endswith("_J")})
REGION = ["Georgia","Azerbaijan","Uzbekistan","Iran","Yemen","Turkey","Morocco"]
NEIGHBORS = ["Sicily","Cyprus","Lebanon","Spain","Abruzzo","Syria","Lithuania","Ukraine_array"] + REGION
PAIRS = [("I13869","I14904"),("I14850","I14853")]


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def save(name, rows):
    OUT.mkdir(exist_ok=True)
    with (OUT / (name+".tsv")).open("w") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: f"{v:.12g}" if isinstance(v, (float, np.floating)) else v for k,v in row.items()})


def freq(g):
    n = (g < 3).sum(axis=0, dtype=np.int32)
    s = g.sum(axis=0, dtype=np.int32) - 3*(len(g)-n)
    return np.divide(s, 2*n, out=np.full(len(n), np.nan), where=n>0)


class Panel:
    def __init__(self, array=False):
        self.kind = "array" if array else "full"
        self.groups = {}
        a = np.load(WORK/"grid.npz")
        self.sel = a["array"] if array else slice(None)
        self.block, self.tv = a["block"][self.sel], a["tv"][self.sel]
        self.ids = {}
        self.data = {}
        for name in (["aadr","tarrega","modern"] if array else ["aadr","tarrega"]):
            g = np.load(WORK/(name+".npy"), mmap_mode="r")
            for j,r in enumerate(read(OUT/(name+".tsv"))):
                k = r["id"]
                assert k not in self.data
                self.data[k] = g[j] if name=="modern" else g[j][self.sel]
                self.ids.setdefault(r["group"],[]).append(k)
        for group, ids in self.ids.items():
            self.groups[group] = self.mean(ids)

    def mean(self, ids):
        return freq(np.stack([self.data[i] for i in ids]))
