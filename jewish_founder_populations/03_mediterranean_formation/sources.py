"""Published and archived Mediterranean comparisons, keeping Norwich corrections separate."""
import sys
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from public import Evidence,ROOT,AADR,SITES
KIN=ROOT/'tarrega_erfurt_kinship'
OUT=HERE/'outputs'
BACKGROUNDS=['Spain','Sicily','Abruzzo']
TARGETS=['Core','Iberian','Western']
AXES=['Druze-French','Palestinian-Sardinian','TSI-IBS','Yoruba-Druze','Adygei-English',
      'Guanche-Basque','Neolithic-Basque']

def archive(e):
    rows=[]
    for old in [True,False]:
        if old:
            tab=e.table(KIN/'04_medieval_jewish_strata','qpadm_models',AADR+', '+SITES)
        else:
            tab=e.table(KIN/'05_norwich_network_dates_diaspora','norwich_clean_qpwave_qpadm',AADR+', PRJEB55223')
        for r in tab:
            if old:
                if r['target'] not in ('Tarrega_Iberian','Tarrega_West','Erfurt_ME_core'):
                    continue
                name=r['model_name']
                mode='strict' if r['allsnps']=='False' else 'variable'
                if not name.startswith(('STRICT_','CANON_')):
                    continue
                model=name.split('_',1)[1]
            else:
                if r['tool']!='qpAdm' or r['target']!='Norwich_clean':
                    continue
                model=r['model']
                mode='corrected'
            if model not in ('3way_LevIbeGua','3way_LevItaGua','2way_LevIta','2way_LevIbe'):
                continue
            w=list(map(float,r['weights'].split(',')))
            rows.append(dict(target=r['target'],sites=mode,markers=r['snp_mode'],model=model,
                             sources=r['sources' if old else 'other_or_sources'],weights=r['weights'],ses=r['ses'],
                             feasible=all(0<=x<=1 for x in w),p=float(r['p_value']),
                             guanche=w[-1] if len(w)==3 else 'NA'))
    return rows
