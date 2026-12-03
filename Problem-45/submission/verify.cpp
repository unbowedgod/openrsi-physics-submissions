// Independent Rayleigh evaluator. Common (N-1)-spin-string joins enumerate
// mixed substitutions. Equal opposite-spin strings cover all other pairs.
// Phases follow explicit annihilation and creation on occupied spin strings.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <unordered_map>
#include <vector>
#include <omp.h>

namespace checker {
using Word=uint64_t;
constexpr int N=108;
struct String {
    Word bits[2];
    bool operator==(const String&) const = default;
    String without(int p) const {
        String t=*this; t.bits[p/64]&=~(Word(1)<<(p%64)); return t;
    }
    int toggle(int p) {
        int parity=std::popcount(bits[p/64]&((Word(1)<<(p%64))-1));
        if(p>=64) parity+=std::popcount(bits[0]);
        bits[p/64]^=Word(1)<<(p%64);
        return parity%2?-1:1;
    }
};
struct Row { String spin[2]; };
struct Hash {
    size_t operator()(String s) const {
        Word h=s.bits[0]+0x9e3779b97f4a7c15ULL*(s.bits[1]^std::rotl(s.bits[1],31));
        h^=h>>33; h*=0xff51afd7ed558ccdULL; return h^(h>>33);
    }
};
struct Change { int rem[2],add[2],number=0,sign=1; };
Change transition(String before,String after) {
    Change d; int na=0;
    for(int w=0;w<2;++w){
        Word del=before.bits[w]&~after.bits[w], ins=after.bits[w]&~before.bits[w];
        for(;del;del&=del-1) d.rem[d.number++]=64*w+std::countr_zero(del);
        for(;ins;ins&=ins-1) d.add[na++]=64*w+std::countr_zero(ins);
    }
    for(int k=0;k<d.number;++k) d.sign*=before.toggle(d.rem[k]);
    for(int k=na;k-->0;) d.sign*=before.toggle(d.add[k]);
    return d;
}
int dist(String l,String r){
    return std::popcount(l.bits[0]^r.bits[0])+std::popcount(l.bits[1]^r.bits[1]);
}
template<class F> void occupied(String s,F f){
    for(int w=0;w<2;++w){
        for(Word b=s.bits[w];b;b&=b-1) f(64*w+std::countr_zero(b));
    }
}
int pack(int p,int q){
    if(q>p) std::swap(p,q);
    return (p*(p+1))/2+q;
}
struct Orbit {
    String bits;
    std::vector<int> rows;
    std::array<int,15> parents;
};
struct SpinIndex {
    std::vector<Orbit> group;
    std::vector<int> id;
    std::vector<std::vector<int>> children;
    SpinIndex(const Row* d,int size,int spin){
        std::unordered_map<String,int,Hash> ids,holes;
        for(int k=0;k<size;++k){
            auto [it,fresh]=ids.emplace(d[k].spin[spin],int(group.size()));
            if(fresh) group.push_back({d[k].spin[spin],{},{}});
            id.push_back(it->second); group[it->second].rows.push_back(k);
        }
        for(int j=0;j<int(group.size());++j){
            int m=0;
            occupied(group[j].bits,[&](int p){
                auto [it,fresh]=holes.emplace(group[j].bits.without(p),int(children.size()));
                if(fresh) children.push_back({});
                children[it->second].push_back(j); group[j].parents[m++]=it->second;
            });
        }
    }
};
struct Hamiltonian {
    const double *h,*g;
    double core;
    double *gamma,*weights,*rho2;
    // Density mode uses a single worker so these exact derivative sums
    // need neither atomics nor per-thread replicas of the packed two-RDM.
    double two(int i,int j,int a,int b,double amplitude=0) const {
        int ix=pack(pack(i,j),pack(a,b));
        if(weights) weights[ix]+=amplitude;
        if(rho2){
            // Particle-pair bra (i,a), ket (j,b). Preserve the distinction
            // between direct and exchanged pair orientations. The fourfold
            // orbit sum includes particle interchange and Hermitian transpose.
            int crossed=(i!=a && j!=b && ((i<a)!=(j<b))) ? 1 : 0;
            int slot=2*pack(pack(i,a),pack(j,b))+crossed;
            rho2[slot]+=2*amplitude;
        }
        return g[ix];
    }
    double diagonal(const Row& d,double weight) const {
        double val=core;
        for(int s=0;s<2;++s) occupied(d.spin[s],[&](int i){
            val+=h[i*N+i];
            if(gamma) gamma[i*N+i]+=weight;
            for(int t=0;t<=s;++t) occupied(d.spin[t],[&](int j){
                if(t==s && j>=i) return;
                val+=two(i,i,j,j,weight);
                if(t==s) val-=two(i,j,j,i,-weight);
            });
        });
        return val;
    }
    double same(const Row& row,int s,Change x,double cc) const {
        int i=x.rem[0],a=x.add[0];
        double amp=2*x.sign*cc, val;
        if(x.number==2){
            int j=x.rem[1], b=x.add[1];
            val=two(a,i,b,j,amp)-two(a,j,b,i,-amp);
        } else {
            if(gamma){gamma[i*N+a]+=x.sign*cc; gamma[a*N+i]+=x.sign*cc;}
            val=h[i*N+a];
            for(int t=0;t<2;++t) occupied(row.spin[t],[&](int j){
                if(t==s && j==i) return;
                val+=two(i,a,j,j,amp);
                if(s==t) val-=two(i,j,j,a,-amp);
            });
        }
        return x.sign*val;
    }
};
} // namespace checker

#ifdef _WIN32
#define CHECK_EXPORT __declspec(dllexport)
#else
#define CHECK_EXPORT
#endif
extern "C" CHECK_EXPORT void verify(const checker::Row* d,const double* c,int n,
        const double* h,const double* g,double core,int threads,double* hc,
        double* one_density,double* two_density,double* pair_density){
    using namespace checker;
    if(one_density || two_density || pair_density) threads=1;
    omp_set_num_threads(threads);
    Hamiltonian ham{h,g,core,one_density,two_density,pair_density};
    SpinIndex alpha(d,n,0), beta(d,n,1);
    std::vector<std::vector<double>> local(threads,std::vector<double>(n));
    #pragma omp parallel
    {
        auto& y=local[omp_get_thread_num()];
        auto add=[&](int i,int j,double v){y[i]+=v*c[j];y[j]+=v*c[i];};
        #pragma omp for schedule(dynamic,256)
        for(int k=0;k<n;++k) y[k]+=ham.diagonal(d[k],c[k]*c[k])*c[k];
        for(int s=0;s<2;++s){
            auto& other=(s==0?beta:alpha);
            #pragma omp for schedule(dynamic,1)
            for(int a=0;a<int(other.group.size());++a){
                auto& rows=other.group[a].rows;
                for(size_t u=0;u<rows.size();++u) for(size_t v=0;v<u;++v){
                    int i=rows[u], j=rows[v];
                    if(dist(d[i].spin[s],d[j].spin[s])<=4){
                        Change x=transition(d[i].spin[s],d[j].spin[s]);
                        add(i,j,ham.same(d[i],s,x,c[i]*c[j]));
                    }
                }
            }
        }
        #pragma omp for schedule(dynamic,1)
        for(int a=0;a<int(alpha.group.size());++a){
            auto& A=alpha.group[a];
            std::unordered_map<int,std::vector<int>> matching_beta;
            if(A.rows.size()>45){
                for(int i:A.rows)
                    for(int hole:beta.group[beta.id[i]].parents) matching_beta[hole].push_back(i);
            }
            for(int parent:A.parents) for(int b:alpha.children[parent]){
                auto& B=alpha.group[b];
                if(B.rows.size()>A.rows.size() || (B.rows.size()==A.rows.size() && b>=a)) continue;
                Change x=transition(A.bits,B.bits);
                for(int j:B.rows){
                    auto mixed=[&](int i){
                        if(beta.id[i]==beta.id[j]) return;
                        Change z=transition(d[i].spin[1],d[j].spin[1]);
                        int sign=x.sign*z.sign;
                        double v=ham.two(x.rem[0],x.add[0],z.rem[0],z.add[0],2*sign*c[i]*c[j]);
                        add(i,j,sign*v);
                    };
                    if(A.rows.size()<=45){
                        for(int i:A.rows) if(dist(d[i].spin[1],d[j].spin[1])==2) mixed(i);
                    } else {
                        for(int hole:beta.group[beta.id[j]].parents){
                            auto it=matching_beta.find(hole);
                            if(it!=matching_beta.end()) for(int i:it->second) mixed(i);
                        }
                    }
                }
            }
        }
    }
    for(int k=0;k<n;++k){
        hc[k]=0;
        for(auto& y:local) hc[k]+=y[k];
    }
}
