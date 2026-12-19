"""Build GEVA so the command-line seed reaches all C++ translation units."""
from pathlib import Path
import subprocess
from study import WORK,digest

ARCHIVE=WORK/'geva.tgz'
HASH='99a0aad0aa3f068c57774f008bf05bb0c49d7c98663067ffcd2b93d7ddbb04c9'
BASE=WORK/'geva_seeded'

def build():
    assert digest(ARCHIVE)==HASH
    BASE.mkdir(exist_ok=True)
    subprocess.run(['tar','xzf',ARCHIVE,'--strip-components=1','-C',BASE],check=True)
    header=BASE/'src/util/Random.h'
    src=header.read_text()
    for decl in ('random_engine_t random_seed =','random_engine_f random_generator('):
        assert src.count('static '+decl)==1
        src=src.replace('static '+decl,'inline '+decl)
    header.write_text(src)
    flags='-std=c++17 -O2 -march=native -include cstdint -include limits -include algorithm -Wno-template-body'
    subprocess.run(['make','-B','-j4','CFLAGS='+flags],cwd=BASE,check=True)

if __name__=='__main__':
    build()
