// Simulate the observed flanks conditional on a common, error-free core.
// Ages run backwards in generations. Distances are in centimorgans.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

struct Node {
    double age, end[2];
    int mask, parent, donor;
};

struct Site {
    double cm, dist;
    int side, which, marker;
    bool tv;
};

extern "C" int sample(int n, int N, int cap, int seed, int mode, int size, int donors,
                       double root, double ancient, const double *cm, const int8_t *tv,
                       const int8_t *old, const int8_t *truth, const int8_t *opposite,
                       const int8_t *pool, const double *lr, double *out, int *tried) {
    if ((n != 4 && n != 5) || root <= ancient || donors < 32) return -1;
    // mode 0 screen, 1 only core, 2 no survival tilt, 3 error stress
    std::mt19937_64 rng(seed);
    auto u = [&](){ return std::generate_canonical<double, 53>(rng); };
    auto integer = [&](int k){ return int(rng() % k); };
    std::vector<Site> discovery, left, right;
    int pairs = n*(n-1)/2;
    for (int i=0; i<size; ++i) {
        if (cm[i]<21.) continue;
        int side = cm[i]<33 ? 0 : cm[i]>=41 ? 1 : -1;
        double d = side==0 ? 33.-cm[i] : side==1 ? cm[i]-41. : 0.;
        int group = cm[i]<33 ? 0 : cm[i]<35 ? 1 : cm[i]<39 ? 2 : cm[i]<41 ? 3 : 4;
        Site s{cm[i],d,side,group,i,!!tv[i]};
        if (old[i] && cm[i]>=29 && cm[i]<45) discovery.push_back(s);
        if (side==0) left.push_back(s);
        if (side==1) right.push_back(s);
    }
    std::reverse(left.begin(),left.end());
    if (left.empty() || right.empty()) return -2;
    int count=0;
    Node tree[9];
    for (*tried=0; count<N && *tried<cap; ++*tried) {
        double times[4];
        // Total length = 2*root + sum(intermediate ages) - ancient.
        // Weighting by exp(-0.08 * total length) leaves iid truncated
        // exponentials before ordering, for any fixed sampling age.
        for (int i=0; i<n-2; ++i) {
            times[i] = mode==2 ? root*u() : -std::log1p(-u()*(1.-std::exp(-.08*root)))/.08;
        }
        for(int i=1;i<n-2;i++)
            for(int j=i;j>0 && times[j]<times[j-1];--j) std::swap(times[j],times[j-1]);
        times[n-2]=root;
        int active[5]={0,1,2,3,4}, alive=4, split=-1;
        bool joined=false;
        for(int i=0;i<n;++i) {
            tree[i].age = i==4 ? ancient : 0.;
            tree[i].mask = 1<<i;
        }
        for(int k=0;k<n-1;++k) {
            if(n==5 && !joined && times[k]>=ancient) { active[alive++]=4; joined=true; }
            if(alive<2) return -3;
            int i=integer(alive),a=active[i];
            active[i]=active[--alive];
            int j=integer(alive),b=active[j];
            int p=n+k;
            active[j]=p;
            tree[p].mask=tree[a].mask|tree[b].mask;
            tree[p].age=times[k];
            tree[p].parent=-1;
            int m=tree[p].mask&15;
            if(m==3 || m==12) split=0;
            if(m==5 || m==10) split=1;
            if(m==9 || m==6) split=2;
            for(int h : {a,b}) {
                tree[h].parent=p;
                double length=times[k]-tree[h].age;
                if(length<=0) return -4;
                for(int t=0;t<2;t++) tree[h].end[t]=-100.*std::log1p(-u())/length;
            }
        }
        if (split<0 || alive!=1 || tree[2*n-2].mask!=(1<<n)-1) return -5;
        for(int h=0;h<2*n-1;h++) {
            bool repeat;
            do {
                tree[h].donor=integer(donors);
                repeat=false;
                for(int j=0;j<h;j++) repeat |= tree[h].donor == tree[j].donor;
            } while(repeat);
        }
        int switch_tip=(mode==3 && u()<1./6.) ? integer(4) : -1;
        int switch_side=integer(2);
        double switch_at=u()*(switch_side==0?left.back().dist:right.back().dist);
        auto copy = [&](int tip, const Site &s) {
            int h=tip;
            while(tree[h].parent>=0 && s.dist < tree[h].end[s.side]) h=tree[h].parent;
            return int(pool[tree[h].donor*size+s.marker]);
        };
        // Selection uses the real genotype and call mask in the core.
        // Outside it the same unshared homolog accompanies a synthetic one.
        if(mode!=1) {
            int conflicts[3]={}, support[3][2]={};
            double score[3][2]={};
            bool ok=true;
            for(const auto &s : discovery) {
                int g[4];
                for(int h=0;h<4;h++) {
                    int x=truth[h*size+s.marker];
                    g[h]=(x==3 || s.side<0) ? x : opposite[h*size+s.marker]+copy(h,s);
                }
                for(int k=0;k<3;k++) {
                    if ((k<2 && s.which==4) || (k==2 && s.which==0)) continue;
                    int a=g[1],b=g[k==0 ? 0 : k+1];
                    if(a==3 || b==3) continue;
                    int part = k==2 ? s.which>=3 : s.which>=2;
                    if(std::abs(a-b)==2 && ++conflicts[k]>1) {ok=false; break;}
                    support[k][part]+=(a+b!=2);
                    score[k][part]+=lr[9*s.marker+3*a+b];
                }
                if(!ok) break;
            }
            for(int k=0;k<3;k++) for(int t=0;t<2;t++)
                ok &= support[k][t]>=32 && score[k][t]>=6.;
            if(!ok) continue;
        }
        auto row=out+count*(1+8*pairs);
        row[0]=split;
        for(int side=0;side<2;side++) {
            int k=0;
            for(int i=0;i<n;i++) for(int j=i+1;j<n;j++,k++) {
                double first=1e9;
                for(int h=0;h<2*n-2;h++) {
                    int mask=tree[h].mask;
                    if(((mask>>i)&1)!=((mask>>j)&1)) first=std::min(first,tree[h].end[side]);
                }
                row[1+side*pairs+k]=first;
            }
            // First discordance on the observed genotype/phase grids.
            // Default to last available marker distance for right censoring.
            bool found[3][10]={};
            int pending=3*pairs;
            double last[3][10]={};
            for(const Site &s: (side==0?left:right)) {
                int alleles[5]={},gt[5]={};
                for(int i=0;i<n;i++) {
                    int id=size*i+s.marker;
                    if(truth[id]==3) {alleles[i]=gt[i]=3;continue;}
                    int h=copy(i,s);
                    if(mode==3 && u()<(i==4?.005:.001)) h=1-h;
                    gt[i]=i==4?2*h:h+opposite[id];
                    alleles[i]=(i==switch_tip && side==switch_side && s.dist>=switch_at) ? opposite[id] : h;
                }
                int k=0;
                for(int i=0;i<n;i++) for(int j=i+1;j<n;j++,k++) {
                    if(alleles[i]==3 || alleles[j]==3) continue;
                    for(int mode_id=0;mode_id<3;mode_id++) {
                        if(found[mode_id][k] || (mode_id==1 && !s.tv)) continue;
                        bool fail=mode_id==2 ? std::abs(gt[i]-gt[j])==2 : alleles[i]!=alleles[j];
                        last[mode_id][k]=s.dist;
                        if(fail) {found[mode_id][k]=true; --pending;}
                    }
                }
                if(!pending) break;
            }
            for(int j=0;j<3;j++) for(int k=0;k<pairs;k++)
                row[1+((j+1)*2+side)*pairs+k]=last[j][k];
        }
        ++count;
    }
    return count;
}
