"""Download exactly one named small run with the pilot's checkpoint-aware client."""
import argparse
import time
from shared import WORK, RUNS, transfer_record, save, prepare, require


def receive(run):
    lane = WORK/run
    lane.mkdir(parents=True,exist_ok=True)
    require(not (lane/'complete.tsv').exists(),'Lane complete')
    prepare.WORK = lane
    started = time.monotonic()
    r = prepare.transfer(transfer_record(run))
    save(lane/'verified.tsv',[dict(**r,seconds=round(time.monotonic()-started,2))])
    print('Verified',run,r['size_bytes'],r['sha256'],flush=True)


if __name__=='__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('run',choices=RUNS)
    receive(parser.parse_args().run)
