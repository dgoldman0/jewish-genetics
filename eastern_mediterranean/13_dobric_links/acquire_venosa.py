"""Use the pinned restartable ENA routine with the submitted Venosa run report."""
import fcntl
import subprocess
from types import SimpleNamespace
import sys
from register import ROOT, OUT, WORK, SRC, rows, save, check, digest


def fetch():
    check(digest(SRC/"prepare.py")=="108890a2ff277a72f03518d9e517910a112bf8e15094069311d1b42192704255",
          "Transfer routine")
    sys.path.insert(0,str(SRC))
    import prepare
    prepare.WORK = WORK
    # After a stall, narrow the minimum split to distribute the final few
    # disjoint ranges. Keep the original 1 MiB aria2 pieces and connection cap.
    def resume(cmd,**kwargs):
        if (WORK/(cmd[cmd.index("-o")+1]+".aria2")).exists():
            cmd[cmd.index("-k")+1] = "1M"
        return subprocess.run(cmd,**kwargs)
    prepare.subprocess = SimpleNamespace(run=resume)
    records = rows(ROOT/"venosa_archive.tsv")
    check([r["run"] for r in records]==["ERR6437061"]*2 and
          sum(int(r["size_bytes"]) for r in records)==414069574,"ENA accession and sizes")
    result = [prepare.transfer(r) for r in records]
    check(result[0]["sha256"]=="2b6daffe5b2a54b8ab5634aa91f31549f9cc64eed579a7ec040d593e93898833",
          "Earlier Venosa digest")
    save(OUT/"venosa_files.tsv",result)


if __name__=="__main__":
    with (WORK/"transfer.lock").open("a") as fp:
        fcntl.flock(fp,fcntl.LOCK_EX|fcntl.LOCK_NB)
        fetch()
