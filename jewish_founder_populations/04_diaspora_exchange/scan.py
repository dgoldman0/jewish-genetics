from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from comparisons import JEWISH,scan

if __name__=='__main__':
    scan(HERE,JEWISH)
