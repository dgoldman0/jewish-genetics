#!/usr/bin/env python3
"""
Thin wrapper invoking Study 14's read-only diploid_check.py on all dual-carrier
quartets from outputs/dual_carrier_trios.tsv, adding the shotgun-to-capture H5
aliases (I14738.SG -> I14738.AG, I14847.SG -> I14847.AG) present in te32 ancibd_h5.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
STUDY14_SCRIPT = REPO_ROOT / "modern_placement" / "14_dual_carrier_placement" / "diploid_check.py"


def main() -> None:
    script = STUDY14_SCRIPT
    if not script.is_file():
        # Allow sibling staging on compute host when only study dir is copied
        alt = HERE / "work" / "study14_diploid_check.py"
        if alt.is_file():
            script = alt
        else:
            raise FileNotFoundError(f"Cannot locate Study 14 diploid_check.py at {script} or {alt}")

    spec = importlib.util.spec_from_file_location("study14_diploid_check", script)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)

    mod.H5_ALIAS.update({
        "I14738.SG": "I14738.AG",
        "I14740.SG": "I14740.AG",
        "I14847.SG": "I14847.AG",
    })
    mod.main()


if __name__ == "__main__":
    main()
