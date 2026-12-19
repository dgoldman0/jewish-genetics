// Count signatures outside the two modern arrays after replacing a recent burial.
#include <cstdint>
#include <cmath>
#include <cstddef>
extern "C" void score(int n,int sites,int width,const uint8_t *matrix,const int *newer,
                      const int *older,const int *loc,const double *f,const uint8_t *tv,uint8_t *out){
    #pragma omp parallel for num_threads(4) schedule(static)
    for (int i=0;i<n;i++){
        const uint8_t *x=matrix+size_t(newer[i])*width,*y=matrix+size_t(older[i])*width;
        double s=0,v=0,t=0,u=0;
        int calls=0,trans=0;
        for (int j=0;j<sites;j++){
            int a=loc[j],shift=6-2*(a%4);
            int left=(x[a/4]>>shift)&3, right=(y[a/4]>>shift)&3;
            if(left==3||right==3)continue;
            double p=f[j],d=.5*left-p;
            double delta=d*(.5*right-p),var=d*d*p*(1.-p);
            calls++;s+=delta;v+=var;
            if(tv[j]){trans++;t+=delta;u+=var;}
        }
        out[i]=calls>=100 && trans>=20 ? 1+int(s>=3*sqrt(v)&&t>=2*sqrt(u)&&v>0&&u>0):0;
    }
}
