// Modern pair screen. Homozygotes and heterozygotes are bit packed by person.
#include <cstdint>
#include <algorithm>
using U = uint64_t;
inline int pc(U x) {return __builtin_popcountll(x);}
extern "C" void kin(int n, int m, int r, int w, const U* packed, float* estimate){
    // n x m pair block. r is the row offset for the second group.
    #pragma omp parallel for num_threads(4) schedule(dynamic,8)
    for(int i=0;i<n;i++)for(int j=(r?0:i+1);j<m;j++){
        const U *a=packed+3*w*i,*b=packed+3*w*(j+r);
        int het=0, opposite=0, both=0;
        for(int k=0;k<w;k++){
            U x=a[w+k],y=b[w+k];
            het+=pc(x&(b[k]|y|b[2*w+k]))+pc(y&(a[k]|x|a[2*w+k]));
            both+=pc(x&y);
            opposite+=pc((a[k]&b[2*w+k])|(a[2*w+k]&b[k]));
        }
        estimate[i*m+j]=double(both-2*opposite)/std::max(1,het);
    }
}


struct Hit {int i,j; double left,right;};
inline int conflicts(const U *a,const U *b,int w){
    int bad=0;
    for(int k=0;k<w;k++) bad+=pc((a[k]&b[w+k])|(b[k]&a[w+k]));
    return bad;
}
inline double test(const uint8_t* a, const uint8_t* b,
                   const double* lr, const uint8_t* tv, int length){
    int joint=0, trans=0, forced=0;
    double sum=0;
    for(int k=0;k<length;k++){
        int x=a[k], y=b[k];
        if(x==3||y==3) continue;
        joint++; trans+=tv[k];
        forced+= (x+y!=2);
        sum+=lr[9*k+3*x+y];
    }
    return (joint>=50 && 10*joint>=9*length && trans>=5 && forced>=32)?sum:-1e10;
}
// Permutations are applied only after the unpermuted left half passes.
// Trial zero is the observed combination. The others preserve whole halves.
extern "C" void scan(int n,int m,int r,int rows,int len,int mid,int w,int v,
                     const U* left,const U* right,const uint8_t* g,const double* lr,
                     const uint8_t* tv,const float* kinship,const int* perm,int* count,Hit* out){
    int totals[4]={};
    #pragma omp parallel for num_threads(4) schedule(static) reduction(+:totals[:4])
    for(int i=0;i<n;i++){
        for(int j=(r?0:i+1);j<m;j++){
            if(kinship[i*m+j]>=.0884)continue;
            int h=j+r;
            int bad=conflicts(left+2*w*i,left+2*w*h,w);
            if(bad>1)continue;
            double x=test(g+i*len,g+h*len,lr,tv,mid);
            if(x<6)continue;
            for(int t=0;t<4;t++){
                int a=perm[t*rows+i], b=perm[t*rows+h];
                if(bad+conflicts(right+2*v*a,right+2*v*b,v)>1) continue;
                double y=test(g+a*len+mid,g+b*len+mid,lr+9*mid,tv+mid,len-mid);
                if(y<6) continue;
                totals[t]++;
                if(!t){
                    int at;
                    #pragma omp atomic capture
                    at=count[4]++;
                    out[at]={i,h,x,y};
                }
            }
        }
    }
    std::copy(totals,totals+4,count);
}
