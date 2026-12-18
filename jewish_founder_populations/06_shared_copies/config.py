"""Fixed public trios and their marker intervals."""
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from public import ROOT,BEHAR,SITES,AADR,TS,SHARED,read,Evidence,digest
from medieval import NETWORK
WORK=HERE/'work'
OUT=HERE/'outputs'
IMP=ROOT/'tarrega_erfurt_kinship/03_diploid_imputation_ancibd'
KG='1000 Genomes Project, 20130502, GRCh37'
REF=SHARED/'refs/1000g_phase3_b37'
JAR=WORK/'beagle.27Feb25.75f.jar'
CASES={5:('I13864.AG','ItalyJew3','ashkenazy7e',147188475,150955813,47),
       15:('I13865.AG','ItalyJew10','ashkenazy9w',79349337,87453736,12)}
REPS=150
SCENARIOS=['shared','italian_other','ashkenazi_other','triangle','unrelated','half']
SEEDS=((13091,14533,30919),(40973,29269,52811))
