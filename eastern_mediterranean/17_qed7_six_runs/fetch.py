"""Download exactly one named small run with the pilot's checkpoint-aware client."""
import argparse
from pathlib import Path
import shutil
import time
from shared import WORK, RUNS, transfer_record, save, rows, prepare, require


def receive(run):
    lane = WORK/run
    lane.mkdir(parents=True,exist_ok=True)
    require(not (lane/'complete.tsv').exists(),'Lane complete')
    prepare.WORK = lane
    started = time.monotonic()
    expected = transfer_record(run)
    try:
        r = prepare.transfer(expected)
    except ValueError as exc:
        # The transfer routine reaches its MD5 comparison only on a complete file
        # with no live control. Never touch an active or incomplete download.
        from blocks import check_file
        from repair import restore
        path = lane/Path(expected['url']).name
        part = lane/(path.name+'.part')
        if str(exc)!='ENA MD5 '+part.name or not part.exists() or (lane/(part.name+'.aria2')).exists():
            raise
        failed = lane/'attempt1'
        failed.mkdir()
        shutil.copyfile(lane/'fetch.log',failed/'fetch.log')
        part = part.rename(failed/part.name)
        save(failed/'corrupt.tsv',check_file(run,part))
        restore(run)
        (lane/'recovered.cram').rename(path)
        r = prepare.transfer(expected)
        require(all(t['recovered_sha256']==r['sha256'] for t in rows(lane/'recovery.tsv')),run)
    save(lane/'verified.tsv',[dict(**r,seconds=round(time.monotonic()-started,2))])
    print('Verified',run,r['size_bytes'],r['sha256'],flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('run',choices=RUNS)
    receive(parser.parse_args().run)
