"""Check program scale and self-consistency on a small subset."""
from time import monotonic
from model import simulate,EXPANDED
from panel import N

if __name__=='__main__':
    for sizes in (N,EXPANDED):
        start=monotonic()
        panels,fixed,labels,means=simulate(29817,128,sizes=sizes)
        print(sizes,len(labels),round(monotonic()-start,3),'seconds')
        assert (fixed.sum(1)==56).all()
        print('Observed and expected simulated totals',panels[:,:,:5].sum(),means.sum())
