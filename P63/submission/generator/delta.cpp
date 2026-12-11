// Exact Rayleigh difference of the forest polynomial for one marked edge pair.
// Input (stdin or file): n m, then m lines "u v" (0-based vertices), then e f (edge indices).
// Let k = m-2 unmarked edges, x_g their activities. With forests F of G-{e,f}:
//   A = sum_F x^F, B = sum_{F+e forest} x^F, C = sum_{F+f forest} x^F, D = sum_{F+e+f forest} x^F.
// Then Z = A + y_e B + y_f C + y_e y_f D and the covariance numerator is
//   Z*Z_ef - Z_e*Z_f = -y_e y_f (B*C - A*D)  (Z_e = y_e(B + y_f D) etc.),
// so cov(1_e,1_f) <= 0 for all positive activities iff Delta := B*C - A*D >= 0 on the open orthant.
// Note: y_e, y_f cancel exactly; Delta depends only on the k unmarked activities.
// Output: binary file of (uint64 code, int64 coef) for nonzero coefficients, code = sum exp_g 3^g.
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <unordered_map>
#include <algorithm>
using namespace std;
typedef unsigned long long u64;
int n, m, k, E, F;
vector<pair<int,int>> ed;     // unmarked edges
pair<int,int> me, mf;
int par[64], rnk[64];
vector<pair<int,int>> hist;
int fnd(int a){ while(par[a]!=a) a=par[a]; return a; }
bool unite(int a,int b){ a=fnd(a); b=fnd(b); if(a==b) return false; if(rnk[a]<rnk[b]) swap(a,b);
  hist.push_back({b,rnk[a]}); par[b]=a; if(rnk[a]==rnk[b]) rnk[a]++; return true; }
void rollback(size_t s){ while(hist.size()>s){ auto [b,r]=hist.back(); hist.pop_back(); int a=par[b]; rnk[a]=r; par[b]=b; } }
vector<u64> pw3;
vector<u64> A,B,C,D;
void rec(int i, u64 code){
  if(i==k){
    A.push_back(code);
    bool be = fnd(me.first)!=fnd(me.second);
    bool bf = fnd(mf.first)!=fnd(mf.second);
    if(be) B.push_back(code);
    if(bf) C.push_back(code);
    if(be){ size_t s=hist.size(); unite(me.first,me.second); if(fnd(mf.first)!=fnd(mf.second)) D.push_back(code); rollback(s); }
    return;
  }
  rec(i+1, code);
  size_t s=hist.size();
  if(unite(ed[i].first, ed[i].second)){ rec(i+1, code+pw3[i]); rollback(s); }
}
int main(int argc,char**argv){
  if(argc<3){ fprintf(stderr,"usage: delta graphfile outfile\n"); return 1; }
  FILE* in=fopen(argv[1],"r"); if(!in) return 1;
  if(fscanf(in,"%d %d",&n,&m)!=2) return 1;
  vector<pair<int,int>> all(m); for(auto& p:all) if(fscanf(in,"%d %d",&p.first,&p.second)!=2) return 1;
  if(fscanf(in,"%d %d",&E,&F)!=2) return 1; fclose(in);
  if(n>64||E==F) return 1;
  for(int i=0;i<m;i++) if(i!=E&&i!=F) ed.push_back(all[i]);
  me=all[E]; mf=all[F]; k=ed.size(); if(k>40) return 1;
  pw3.assign(k+1,1); for(int i=1;i<=k;i++) pw3[i]=pw3[i-1]*3;
  for(int i=0;i<n;i++){par[i]=i;rnk[i]=0;}
  rec(0,0);
  unordered_map<u64,long long> P; P.reserve((size_t)1<<22);
  for(u64 b:B) for(u64 c:C) P[b+c]++;
  for(u64 a:A) for(u64 d:D) P[a+d]--;
  vector<pair<u64,long long>> out; out.reserve(P.size());
  long long npos=0,nneg=0; for(auto& kv:P) if(kv.second){ out.push_back(kv); if(kv.second>0) npos++; else nneg++; }
  sort(out.begin(),out.end());
  FILE* o=fopen(argv[2],"wb"); u64 hdr[2]={(u64)k,(u64)out.size()}; fwrite(hdr,8,2,o);
  for(auto& kv:out){ fwrite(&kv.first,8,1,o); fwrite(&kv.second,8,1,o); } fclose(o);
  printf("k=%d forests A=%zu B=%zu C=%zu D=%zu terms=%zu pos=%lld neg=%lld\n",k,A.size(),B.size(),C.size(),D.size(),out.size(),npos,nneg);
  return 0;
}
