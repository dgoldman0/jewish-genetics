"""Resumable batches of the registered two-stage historical calculation."""
from contextlib import ExitStack
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from unittest.mock import patch

from fileset import (BATCH, OUT, PRIOR, WORK, digest, log, now, read, require, sample, save)
from measurements import BASE, CACHE, IDENTITY, REGISTER, common, limits, locked
import historical_screen as screen
import extend


def context():
    import hashlib
    names = [IDENTITY, OUT/"historical_lock.tsv", Path(__file__), PRIOR/"extend.py",
             PRIOR/"historical_screen.py", PRIOR/"direct.cpp", PRIOR/"history.py"]
    return hashlib.sha256("".join(map(digest, names)).encode()).hexdigest()


def batches(rows):
    for i in range(0, len(rows), BATCH):
        yield f"block{i//BATCH:02}", rows[i:i+BATCH]


def validate(directory, token, rows):
    record, = read(directory/"done.tsv")
    require(record["version"] == token and int(record["starts"]) == len(rows)
            and rows[0]["seed"] == record["first"] and rows[-1]["seed"] == record["last"], directory)
    for tag in ("masks", "hits", "paths", "links"):
        require(record[tag] == digest(directory/(tag+".tsv")), tag)
    return record


def one(folder, tag, rows, token):
    target = folder/tag
    if target.exists():
        return validate(target, token, rows)
    with TemporaryDirectory(dir=folder) as tmp:
        out = Path(tmp)/"part"
        out.mkdir()

        def table(name):
            if name == "seeds":
                return rows
            if name in ("masks", "hits"):
                return read(out/(name+".tsv"))
            return common.table(name)

        def write(name, items, fields=None):
            if name != "power":
                save(out/(name+".tsv"), items, fields)

        with ExitStack() as stack:
            for module in (screen, extend):
                stack.enter_context(patch.object(module, "table", table))
                stack.enter_context(patch.object(module, "save", write))
            start = now()
            screen.screen(CACHE)
            t = now()
            extend.query(CACHE)
            finish = now()
        hashes = {name: digest(out/(name+".tsv")) for name in ("masks", "hits", "paths", "links")}
        record = dict(block=tag, first=rows[0]["seed"], last=rows[-1]["seed"], starts=len(rows),
                      direct_s=round(t-start, 6), older_s=round(finish-t, 6), version=token, **hashes)
        save(out/"done.tsv", [record])
        out.rename(target)
        print("Completed", tag, len(rows), record["direct_s"], record["older_s"], flush=True)
        return record


def run(mode):
    limits()
    start = sample()
    locked()
    for r in read(OUT/"historical_lock.tsv"):
        require(digest(BASE/r["file"]) == r["sha256"], r["file"])
    grid = screen.data(CACHE)
    arrays, fn = screen.modern_data(), screen.kernel()
    token = context()
    rows = read(REGISTER)
    folder = WORK/"scans"
    folder.mkdir(exist_ok=True)
    with (patch.object(screen, "data", lambda cache: grid),
          patch.object(extend, "data", lambda cache: grid),
          patch.object(screen, "modern_data", lambda: arrays),
          patch.object(screen, "kernel", lambda: fn)):
        if mode == "pilot":
            one(folder, mode, rows[::200], token)
        else:
            require(mode == "all", mode)
            trial = validate(folder/"pilot", token, rows[::200])
            seconds = (float(trial["direct_s"])+float(trial["older_s"]))*len(rows)/int(trial["starts"])
            print("Projected scan seconds", round(seconds, 1))
            records = [one(folder, tag, part, token) for tag, part in batches(rows)]
            save(OUT/"blocks.tsv", records)
    log(mode, start)


if __name__ == "__main__":
    run(sys.argv[1])
