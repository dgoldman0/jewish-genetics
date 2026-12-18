"""Batched interface to the archived two-state diploid segment finder."""
import ctypes
import subprocess
import numpy as np
from public import MED

class Search:
    def __init__(self,e):
        p=e.bind(MED/'scan.cpp','Diploid likelihood and transition probabilities',
                 'def4790688c5d3d219cdd1a17ba4fc1085e19f74e881d6f6e06784399ccecf48')
        e.work.mkdir(exist_ok=True)
        lib=e.work/'scan.so'
        subprocess.run(['g++','-std=c++17','-O3','-fopenmp','-shared','-fPIC',str(p),'-o',str(lib)],check=True)
        self.scan=ctypes.CDLL(str(lib)).scan
        i=ctypes.c_int
        def a(t):
            return np.ctypeslib.ndpointer(dtype=t,flags='C_CONTIGUOUS')
        self.scan.argtypes=[i,i,i,a(np.int32),a(np.float64),a(np.uint8),a(np.uint8),a(np.float64),
                            i,i,ctypes.c_uint32,i,i,a(np.int32)]
        self.scan.restype=i

    def calls(self,ch,cm,a,b,f):
        buf=np.empty((20000,5),np.int32)
        assert len(ch)==len(cm)==a.shape[1]==b.shape[1]==len(f) and a.ndim==b.ndim==2
        assert len(a)*len(b)*len(ch)<=50000000
        n=self.scan(len(ch),len(a),len(b),np.ascontiguousarray(ch,np.int32),
                    np.ascontiguousarray(cm,np.float64),np.ascontiguousarray(a),np.ascontiguousarray(b),
                    np.ascontiguousarray(f,np.float64),0,1,0,1,len(buf),buf)
        assert n>=0
        for _,i,j,l,r in buf[:n]:
            length=round(float(cm[r]-cm[l]),3)
            if length>=8:
                yield int(i),int(j),int(l),int(r),length
