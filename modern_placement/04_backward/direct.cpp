// Two centered, coverage-aware contrasts on raw historical observations.
// Only the loci resolved by the two modern partners enter this calculation.
#include <algorithm>
#include <cmath>
#include <cstdint>
using U = uint8_t;
extern "C" void centers(int n,int width,int sites,int mid,const U* matrix,const int* rows,
        const int* loc,const double* q,const double* p,const U* x,const U* tv,double* out){
    #pragma omp parallel for num_threads(4) schedule(static)
    for(int i=0;i<n;i++){
        const U* row = matrix+size_t(rows[i])*width;
        for(int h=0;h<2;h++){
            double s=0,v=0,t=0,u=0,scale=0,zero=0,one=0;
            int total=0,trans=0;
            int end=h?sites:mid;
            for(int j=h?mid:0;j<end;j++){
                int a=loc[j];
                int call=(row[a/4]>>(6-2*(a%4)))&3;
                if(call==3)continue;
                double delta=x[j]-p[j];
                double y=call*.5;
                double z=delta*(y-q[j]);
                double var=delta*delta*q[j]*(1.-q[j]);
                s+=z; v+=var;
                scale+=p[j]+q[j]-2*p[j]*q[j];
                if(x[j])one+=z;else zero+=z;
                total++;
                if(tv[j]){trans++;t+=z;u+=var;}
            }
            double* r=out+(i*2+h)*7;
            r[0]=total; r[1]=trans;
            r[2]=s/sqrt(std::max(v,1.e-15));
            r[3]=t/sqrt(std::max(u,1.e-15));
            r[4]=1.-2*s/std::max(scale,1.e-15);
            r[5]=zero;r[6]=one;
        }
    }
}
