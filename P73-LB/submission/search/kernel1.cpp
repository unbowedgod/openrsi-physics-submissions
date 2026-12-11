// Adapted from D. Titov, physics-commons-research (commit 5bd8ae1, problem-73-rydberg/kernel.cpp),
// Apache License 2.0 (LICENSE-APACHE-2.0.txt). Modified for this work: see NOTICE.
// single-threaded variant of Titov's Schur kernel that accumulates directly into H (no per-thread n*n buffer)
#include <vector>
using namespace std;
extern "C" void schur1(int n, int blocks, int*bs, int*start, int*ptr, int*idx, double*data, double*W,double*H) {
    vector<double> row(n,0.);
    vector<int> inds(n),mark(n,0);
    for(int num=0;num<blocks;++num){
        int r=bs[num], s=start[num];
        double* w=W+2*s;
        int cnt=0;
        for(int q=ptr[s];q<ptr[s+r*(r+1)/2];++q)if(mark[idx[q]]!=num+1){mark[idx[q]]=num+1;inds[cnt++]=idx[q];}
        for(int i=0,p=s;i<r;++i)for(int j=0;j<=i;++j,++p){
            double* u=w+r*i,*v=w+r*j;
            int b=s;
            for(int k=0;k<=i;++k){
                double x=u[k],y=v[k];
                int end=k==i?j:k;
                for(int l=0;l<=end;++l,++b){
                    double a=(x*v[l]+y*u[l])*(k==l?0.5:1.);
                    if(p==b)a*=0.5;
                    for(int q=ptr[b];q<ptr[b+1];++q)row[idx[q]]+=a*data[q];
                }
            }
            for(int z=ptr[p];z<ptr[p+1];++z){
                double* o=H+(long)idx[z]*n;
                double a=data[z]*(i==j?1.:2.);
                for(int h=0;h<cnt;++h){int k=inds[h];o[k]+=a*row[k];}
            }
            for(int h=0;h<cnt;++h)row[inds[h]]=0.;
        }
    }
}
