"""Replay compact studies one at a time and check the public file manifests."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
from public import ROOT,TRACK,read

def run():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--all-inputs',action='store_true',help='require staged array files and tools')
    args=parser.parse_args()
    folders=sorted(d for d in TRACK.glob('[01][0-9]_*') if d.is_dir())
    assert [p.name[:2] for p in folders]==[f'{i:02d}' for i in range(1,12)]
    unique={}
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    for directory in [TRACK]+folders:
        for doc in directory.glob('*.md'):
            for ref in re.findall(r'\]\(([^)]+)\)',doc.read_text()):
                if ref.startswith('https://'):
                    continue
                target=(directory/ref.split('#')[0]).resolve()
                assert target.is_relative_to(ROOT) and target.is_file(),(doc.name,ref)
        if directory==TRACK:
            continue
        for item in read(directory/'outputs/inputs.tsv'):
            path=ROOT/item['source']
            assert path.resolve()==path and path.is_relative_to(ROOT)
            assert unique.setdefault(path,item['sha256'])==item['sha256']
            if args.all_inputs:
                assert path.is_file(),path
        for ext in ('pdf','png'):
            assert (directory/'figures'/('comparison.'+ext)).stat().st_size>1000
        print(directory.name,flush=True)
        subprocess.run([sys.executable,'-B','verify.py'],cwd=directory,env=env,check=True)
    present=sum(p.is_file() for p in unique)
    print(f'All eleven compact analyses verified. {present}/{len(unique)} distinct inputs available here.')

if __name__=='__main__':
    run()
