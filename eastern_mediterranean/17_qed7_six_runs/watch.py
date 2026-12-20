"""Schedule status checks every minute with per-step and whole-job alerts."""
from datetime import datetime, timezone
from time import sleep, time
from shared import WORK

def watch():
    start = time()
    while not (WORK/'batch.rc').exists():
        step = WORK/'step'
        name = step.read_text().strip() if step.exists() else 'starting'
        age = time()-step.stat().st_mtime if step.exists() else time()-start
        elapsed = time()-start
        planned = 8*60 if name.endswith('download') else 13*60
        status = 'check' if (age>planned+600 or elapsed>105*60) else 'running'
        print(datetime.now(timezone.utc).isoformat(),name,status,'step_s',round(age),
              'elapsed_s',round(elapsed),flush=True)
        sleep(60)
    print('Batch exit', (WORK/'batch.rc').read_text().strip(),flush=True)

if __name__=='__main__':
    watch()
