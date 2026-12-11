// Enumerate AM-GM midpoint candidates for each negative coefficient of Delta.
// For a negative monomial x^m, a candidate is an unordered pair {a,b} with a+b = 2m, a != b,
// and both coefficients positive. Then  t x^a + t x^b - 2t x^m >= 0 on the positive orthant.
// Exponents are in {0,1,2}; only coordinates with m_g = 1 may differ (a_g,b_g in {(0,2),(1,1),(2,0)}).
// usage: cand in.bin out.pairs CAP   (keep up to CAP candidates per negative, largest min(c_a,c_b) first)
// out: binary int64 triples (neg_index, a_index, b_index) into the sorted term list.
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <unordered_map>
using namespace std;
typedef unsigned long long u64;
int main(int argc,char**argv){
  if(argc<4) return 1;
  FILE* in=fopen(argv[1],"rb"); u64 hdr[2]; if(fread(hdr,8,2,in)!=2) return 1;
  int k=hdr[0]; size_t N=hdr[1];
  vector<u64> code(N); vector<long long> c(N);
  for(size_t i=0;i<N;i++){ if(fread(&code[i],8,1,in)!=1||fread(&c[i],8,1,in)!=1) return 1; }
  fclose(in);
  long long cap=atoll(argv[3]);
  unordered_map<u64,size_t> idx; idx.reserve(N*2); for(size_t i=0;i<N;i++) idx[code[i]]=i;
  vector<u64> pw3(k+1,1); for(int i=1;i<=k;i++) pw3[i]=pw3[i-1]*3;
  FILE* out=fopen(argv[2],"wb");
  long long total=0, nneg=0, uncovered=0, maxc=0;
  for(size_t i=0;i<N;i++) if(c[i]<0){
    nneg++;
    vector<int> odd; u64 x=code[i]; for(int g=0;g<k;g++){ if(x%3==1) odd.push_back(g); x/=3; }
    int o=odd.size();
    vector<pair<long long,pair<long long,long long>>> got;
    // enumerate d in {-1,0,1}^o with first nonzero = +1 ; a = m + d, b = m - d
    vector<int> d(o,0);
    long long lim=1; for(int j=0;j<o;j++) lim*=3;
    for(long long t=1;t<lim;t++){
      long long s=t; long long delta=0; int first=0;
      for(int j=0;j<o;j++){ int v=s%3; s/=3; int dv = v==0?0:(v==1?1:-1); if(dv&&!first) first=dv; if(dv==1) delta+= (long long)pw3[odd[j]]; else if(dv==-1) delta-= (long long)pw3[odd[j]]; }
      if(first!=1) continue;
      u64 a=code[i]+delta, b=code[i]-delta;
      auto ia=idx.find(a); if(ia==idx.end()||c[ia->second]<=0) continue;
      auto ib=idx.find(b); if(ib==idx.end()||c[ib->second]<=0) continue;
      got.push_back({min(c[ia->second],c[ib->second]),{(long long)ia->second,(long long)ib->second}});
    }
    if(got.empty()) uncovered++;
    sort(got.begin(),got.end(),[](auto&p,auto&q){return p.first>q.first;});
    if((long long)got.size()>cap) got.resize(cap);
    maxc=max(maxc,(long long)got.size());
    for(auto& g:got){ long long tr[3]={(long long)i,g.second.first,g.second.second}; fwrite(tr,8,3,out); total++; }
  }
  fclose(out);
  printf("negatives=%lld uncovered=%lld pairs=%lld maxper=%lld\n",nneg,uncovered,total,maxc);
  return uncovered?2:0;
}
