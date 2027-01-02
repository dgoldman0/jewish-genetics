"""Reproduce the pinned upstream sweep inputs in study scratch space if absent."""

import os
import sys
from pathlib import Path

from common import DER, JG, SE, WORK, digest, versions

SCRIPTS = JG / "akbari_jewish_sweep/scripts"


def recover():
    versions()
    stage2 = SCRIPTS / "02_prepare_bundles_and_anchors.py"
    assert digest(stage2) == "ada0251be8bfbfa1af8b57dfbaa4a58978d31ad6004722d4b9179cec9fae7959"
    # Keep the upstream preparation unchanged through both panel saves.
    # Its subsequent outgroup extraction is irrelevant to the kinship comparisons.
    prefix, suffix = stage2.read_text().split("    # 5. Build reference allele frequencies")
    assert "del full_active" in prefix and "anno_pop" in suffix
    scope = {"__name__": "prepare", "__file__": str(stage2)}
    exec(compile(prefix, stage2.name, "exec"), scope)
    intake = Path(os.environ["AKBARI"])
    sys.argv = [
        stage2.name,
        "--capture-panel",
        str(intake / "work/full/capture_panel"),
        "--capture-tsv",
        str(intake / "outputs/capture.tsv"),
        "--identity-audit-tsv",
        str(intake / "outputs/identity_audit.tsv"),
        "--wave1-tsv",
        str(SE / "Akbari-SE-2075BP-ENA.tsv"),
        "--ref-bundle",
        os.environ["BUNDLE_DIR"],
        "--roquetes-npz",
        str(JG / "shared_public/aadr_cache/roquetes_11_called.npz"),
        "--norwich-npz",
        str(DER / "norwich_prjeb55223/norwich_3_clean_2m.npz"),
        "--aadr-geno-zst",
        "unused",
        "--aadr-ind",
        "unused",
        "--aadr-anno",
        "unused",
        "--work-dir",
        str(WORK / "sweep"),
    ]
    scope["main"]()
    for p, h in [
        ("panel.npz", "90bc8c5af03e252cb08b89a8d60e219a1a4b51dd6fddcc250d4b8363e91c2578"),
        ("panel.tsv", "28a50b469f9f674857e64d6c286794303a5c1227fa73757e6af21fe7b7401d9f"),
        ("markers.snp", "d7a3c7c2217ae8a4e1a4fa7c9d0c6bc83e713c67867c976da6d9cb6474c126db"),
    ]:
        assert digest(WORK / "sweep/bundle_full_mj" / p) == h, p


def fit():
    versions()
    stage3 = SCRIPTS / "03_sweep_kinship_and_stage2.py"
    assert digest(stage3) == "8ff9a5bbc678ffdc994e2a22cf3165b450a4d024104702e5c6d9d24aecfc52fe"
    scope = {"__name__": "fit", "__file__": str(stage3)}
    exec(compile(stage3.read_text(), stage3.name, "exec"), scope)
    scope["run_oof_fit"](
        WORK / "sweep/bundle_full_mj", WORK / "sweep/fit_full_mj", "sweep1_full_akbari", rank=25
    )


if __name__ == "__main__":
    if sys.argv[1] == "panel":
        recover()
    elif sys.argv[1] == "fit":
        fit()
