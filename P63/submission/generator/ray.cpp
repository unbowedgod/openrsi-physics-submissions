// Exact Delta(lambda) = B(l)C(l) - A(l)D(l) along the ray lambda*x, x integer weights (GMP).
// Input: n m; m lines "u v w" (w positive integer); then "e f". Prints coefficients high->low degree.
#include <gmpxx.h>
#include <cstdio>
#include <vector>
using namespace std;
int n,m,E,F,k; vector<int> U,V; vector<mpz_class> W; int eu,ev,fu,fv;
int par[64];
int fnd(int a){ while(par[a]!=a) a=par[a]; return a; }
vector<mpz_class> SA,SB,SC,SD; // by forest size
vector<int> ord;
void rec(int i,int sz,const mpz_class& w){
  if(i==k){
    SA[sz]+=w;
    int a=fnd(eu),b=fnd(ev),c=fnd(fu),d=fnd(fv);
    bool be=a!=b, bf=c!=d;
    if(be) SB[sz]+=w; if(bf) SC[sz]+=w;
    if(be&&bf){ auto mp=[&](int x){return x==b?a:x;}; if(mp(c)!=mp(d)) SD[sz]+=w; }
    return;
  }
  rec(i+1,sz,w);
  int g=ord[i]; int a=fnd(U[g]),b=fnd(V[g]);
  if(a!=b){ par[a]=b; rec(i+1,sz+1,w*W[g]); par[a]=a; }
}
int main(){
  if(scanf("%d %d",&n,&m)!=2) return 1;
  U.resize(m);V.resize(m);W.resize(m);
  for(int i=0;i<m;i++){ long long w; if(scanf("%d %d %lld",&U[i],&V[i],&w)!=3) return 1; W[i]=(long)w; }
  if(scanf("%d %d",&E,&F)!=2) return 1;
  eu=U[E];ev=V[E];fu=U[F];fv=V[F];
  for(int i=0;i<m;i++) if(i!=E&&i!=F) ord.push_back(i);
  k=ord.size();
  SA.assign(n+1,0);SB=SA;SC=SA;SD=SA;
  for(int i=0;i<n;i++) par[i]=i;
  rec(0,0,mpz_class(1));
  int L=2*n+2; vector<mpz_class> P(L,0);
  for(int i=0;i<=n;i++) for(int j=0;j<=n;j++){ P[i+j]+=SB[i]*SC[j]; P[i+j]-=SA[i]*SD[j]; }
  int top=L-1; while(top>0&&P[top]==0) top--;
  printf("top_degree %d (2n-4=%d)\n",top,2*n-4);
  for(int d=top; d>=0 && d>=top-6; d--) gmp_printf("c[%d] = %Zd\n",d,P[d].get_mpz_t());
  int neg=0; for(int d=0;d<=top;d++) if(P[d]<0) neg++;
  printf("negative_coeffs %d\n",neg);
  return 0;
}
