// Odds form of the two-state diploid model used in the archived search.
// Each trial permutes the modern individuals within their source population
// at block boundaries and uses that same donor map for every ancient person.
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <random>
#include <vector>

struct Hit { int trial, burial, person, left, right; };
struct Block { int left, right; };
using std::vector;

extern "C" int scan(int n, int ancient, int modern, const int* chr, const double* cm,
                    const uint8_t* med, const uint8_t* gen, const double* freq,
                    int width, int reps, uint32_t seed, int threads, int capacity, Hit* output) {
    vector<double> in(n),out(n);
    vector<Block> chrom,blocks;
    for (int l=0,r; l<n; l=r) {
        for (r=l+1; r<n && chr[r]==chr[l]; ++r) {
            double gap=std::max(1e-5,cm[r]-cm[r-1]);
            in[r]=std::clamp(1-std::exp(-.004*gap),1e-12,.49);
            out[r]=std::clamp(1-std::exp(-.08*gap),1e-12,.49);
        }
        chrom.push_back({l,r});
        if (width) {
            for (int j=l,k; j<r; j=k) {
                const auto bin=std::floor(cm[j]/width);
                for (k=j+1; k<r && std::floor(cm[k]/width)==bin; ++k) {}
                blocks.push_back({j,k});
            }
        }
    }
    vector<double> ratios(size_t(n)*ancient*modern);
    for (int a=0; a<ancient; ++a)
        for (int b=0; b<modern; ++b) {
            double* row=ratios.data()+(a*modern+b)*n;
            for (int j=0; j<n; ++j) {
                int x=med[a*n+j], y=gen[b*n+j];
                if (x==3 || y==3) { row[j]=1.; continue; }
                const double p=freq[j], q=1-p;
                double ratio=0;
                if (x+y==0) ratio=1/q;
                if (x+y==1) ratio=.5/q;
                if (x==1 && y==1) ratio=.25/(p*q);
                if (x+y==3) ratio=.5/p;
                if (x+y==4) ratio=1/p;
                row[j]=.008+.992*ratio;
            }
        }
    vector<vector<Hit>> result(reps);
    #pragma omp parallel for schedule(static) num_threads(threads)
    for (int trial=0; trial<reps; ++trial) {
        std::mt19937 rng(seed+trial);
        vector<int> order(modern), donor(blocks.size()*modern);
        for (size_t i=0; i<blocks.size(); ++i) {
            std::iota(order.begin(),order.end(),0);
            for (int t=modern; t>1; --t) {
                const uint32_t lower=(uint32_t(0)-uint32_t(t))%t;
                uint32_t v;
                do { v=rng(); } while (v<lower);
                std::swap(order[t-1],order[v%t]);
            }
            for (int b=0; b<modern; ++b) donor[b*blocks.size()+i]=order[b];
        }
        vector<double> forward(n), mosaic(n);
        for (int a=0; a<ancient; ++a) for (int b=0; b<modern; ++b) {
            const double* base=ratios.data()+a*modern*n;
            const double* lr=base+b*n;
            if (width) {
                for (size_t i=0; i<blocks.size(); ++i) {
                    int k=donor[b*blocks.size()+i];
                    auto [l,r]=blocks[i];
                    std::copy(base+k*n+l,base+k*n+r,mosaic.data()+l);
                }
                lr=mosaic.data();
            }
            for (const auto& [l,r]:chrom) {
                double alpha=forward[l]=(.015/.985)*lr[l];
                for (int j=l+1; j<r; ++j) {
                    alpha=lr[j]*(alpha*(1-out[j])+in[j])/(alpha*out[j]+(1-in[j]));
                    forward[j]=alpha;
                }
                double beta=1;
                int end=-1;
                for (int j=r-1; j>=l; --j) {
                    bool match=forward[j]*beta>=4.;
                    if (match && end<0) end=j;
                    if (end>=0 && (!match || j==l)) {
                        int start=j+int(!match);
                        // Leave the final three-decimal rounding to the Python caller.
                        if (cm[end]-cm[start]>=7.999)
                            result[trial].push_back({trial,a,b,start,end});
                        end=-1;
                    }
                    double next=beta*lr[j];
                    beta=((1-out[j])*next+out[j])/(in[j]*next+(1-in[j]));
                }
            }
        }
    }
    int total=0;
    for (auto& v:result) {
        if (total+int(v.size())>capacity) return -1;
        std::copy(v.begin(),v.end(),output+total);
        total+=int(v.size());
    }
    return total;
}
