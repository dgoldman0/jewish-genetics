"""Make a searchable offline report for the verified review release."""
from collections import Counter
import csv
import io
import json
from zipfile import ZipFile, ZIP_DEFLATED

from verify import AFTER, PARENT, HERE, rows, Layer, Panel, FILES, require


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter="\t"))


def render():
    release=PARENT/"genetic-networks/releases"/AFTER
    data=release/"context/jewish/review"
    out=HERE.parent/"work"
    out.mkdir(exist_ok=True)
    layer=Layer(Panel.read(release/FILES[0]),rows(release/FILES[2]),validation=release/FILES[3])
    tables={}
    def add(title, caption, records, names=None):
        fields=names.split() if names else list(records[0])
        headers=[k.replace("_"," ").capitalize() for k in fields]
        tables[title]=[caption,headers,[[str(r[k]) for k in fields] for r in records]]

    dec=read(data/"decisions.tsv")
    for d in dec:
        r=layer.validation.pairs[d["a"],d["b"]]
        d.update(tier=r["tier"] or r["status"],reason=r["review"]["reason"])
    dec.sort(key=lambda d:(d["tier"]!="review",d["tier"]=="V1",d["a"],d["b"]))
    require(Counter(d["tier"] for d in dec)=={"V1":94,"V0":3,"review":1},"tier counts")
    add("Pair decisions","Each row is one comparison. Accepted and strict count primary intervals before and after the additional region and density filters.",
        dec,"a b tier accepted strict reason")
    add("Search coverage","The earlier release is a3e4119d. Each search allows two intermediate people. The first count covers the full collection. The remaining columns cover the 32 starting people.",
        read(HERE/"outputs/thresholds.tsv"))
    prior=[dict(a=x["a"],b=x["b"],test=x["test"],outcome=x["outcome"],file=x["source"][0],row=x["source"][1])
           for tests in layer.validation.priors.values() for x in tests if x["test"].startswith("jewish-")]
    require(len(prior)==1305,"prior results")
    add("Prior results","These 1,305 records concern 834 distinct pairs. A failed window applies only to the stated comparison. The test names identify the different studies.",prior)
    add("Erfurt rechecks","The primary decision requires both partitions. The capture and shotgun assays of I14847 share a library identifier.",
        read(data/"erfurt.tsv"),"first second chrom span assay partition result start_bp end_bp in_n in_tv in_diff in_diff_tv out_n out_tv out_diff out_diff_tv")
    add("Regional results","The table retains all 326 selected tests, including nine Tell el-Hesi target windows and 20 rows without exact matching profiles. Only the other 297 spans enter the candidate file.",
        read(data/"regional.tsv"),"test a b chrom start_bp end_bp start_cm end_cm interpretation markers ratio tv_ratio ref")
    add("Chromosome 6","Five screen records overlap positions 103,486,590–106,350,725. They represent three pairs and include alternative settings for the same data. Their overlap does not establish one shared copy.",
        read(HERE/"outputs/chr6.tsv"))
    add("Identity controls","Rates are mismatch fractions on sites observed in all three samples. The three grave comparisons use separate assays of the same person. A transversion repeat is marked tv.",
        read(data/"identity.tsv"))
    for title,caption,name in [
        ("Marker tests","Check and audit are the two primary partitions. The strict column records the optional density and region filter.","reserved"),
        ("Read checks","Inside and outside rates use trimmed autosomal reads. TV identifies the transversion repeat.","reads"),
        ("Rejected windows","One assay, I8369.TW, has no exact counterpart in the current network. All 24 windows remain available here.","rejected"),
        ("Cross-panel tests","The 876 comparisons cover 572 pairs. The studies share 304 pairs.","cross_panel"),
        ("Norwich entries","One modern pair and one burial. Strong support is more restrictive than a positive all-marker log likelihood contrast.","entries"),
        ("Four-person tests","One modern pair compared with a medieval pair. Both positive and strong support are separate criteria.","quartets"),
        ("Backward search","Two of 237 comparisons passed without already meeting the earlier threshold. They lacked adequate peers for calibration.","backward")]:
        add(title,caption,read(data/(name+".tsv")))
    add("Eastern proposals","Pending and retired proposals remain outside the graph.",read(data.parent/"reviews.tsv"))
    document=(HERE/"template.html").read_text()
    payload=json.dumps(tables,ensure_ascii=False).replace("<","\\u003c")
    page=out/"network-review.html"
    page.write_text(document.replace("__TABLES__",payload))
    bundle=out/"network-review.zip"
    with ZipFile(bundle,"w",compression=ZIP_DEFLATED) as archive:
        archive.write(page,page.name)
        for folder,tag in [(data,"outputs"),(HERE/"outputs","search/outputs")]:
            for path in sorted(folder.glob("*.tsv")):
                archive.write(path,tag+"/"+path.name)
        archive.write(data.parent/"reviews.tsv","eastern_reviews.tsv")
        archive.write(release/"context/merged/jewish_screens.jsonl","jewish_screens.jsonl")
        note=(HERE.parent/"README.md").read_text()
        note=note.replace("../norwich_release/outputs/family/reviews.tsv","eastern_reviews.tsv")
        note=note.replace("../../jewish_levantine_sharing/chr6_nested/README.md","outputs/regional.tsv")
        note=note.replace("[earlier enrollment](../../medieval_jewish_diaspora/11_east_eurasian_affinities/README.md)",
                          "earlier East Eurasian study enrollment")
        archive.writestr("README.md",note)
        archive.write(HERE.parent/"DESIGN.md","DESIGN.md")
        archive.write(HERE/"README.md","search/README.md")
        for title in ("Pair decisions","Prior results"):
            buf=io.StringIO()
            writer=csv.writer(buf,delimiter="\t",lineterminator="\n")
            _,header,values=tables[title]
            writer.writerows([header]+values)
            archive.writestr(title.lower().replace(" ","_")+".tsv",buf.getvalue())
    with ZipFile(bundle) as archive:
        require(archive.testzip() is None and archive.read(page.name)==page.read_bytes(),"report archive")
    print(len(tables),"tables",sum(len(v[2]) for v in tables.values()),"rows",out)


if __name__=="__main__":
    render()
