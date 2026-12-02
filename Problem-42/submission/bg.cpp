// Real Cartesian Feynman vertices with a circular-polarization transform at the root.
// Input phase space, SU(3) trace Gram matrix and numerical domain come from campaign.py.
#include <gmpxx.h>
#include <algorithm>
#include <array>
#include <iostream>
#include <map>
#include <string>
#include <vector>
using std::array; using std::vector; using std::string;
struct F {
    static constexpr long p=1000000007;
    long x;
    F(long a=0):x((a%p+p)%p){}
    F operator+(F y)const{return F(x+y.x);}
    F operator-(F y)const{return F(x-y.x);}
    F operator*(F y)const{return F(x*y.x);}
    F operator/(F y)const{
        if(!y.x)throw std::runtime_error("field pole");
        F r(1);
        for(long k=p-2;k;k/=2){if(k%2)r=r*y;y=y*y;}
        return (*this)*r;
    }
};
template<class R> using V=array<R,4>;
template<class R> R dot(const V<R>&a,const V<R>&b){
    return a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
}
template<class R> struct Block{V<R> p{};vector<V<R>> j;};
template<class R> struct BG{
    int n;
    std::map<string,Block<R>> blocks;
    Block<R>& block(string w){
        auto it=blocks.find(w);
        if(it!=blocks.end())return it->second;
        auto& out=blocks[w];
        int m=w.size();
        for(char c:w)for(int k=0;k<4;k++)out.p[k]=out.p[k]+blocks[string(1,c)].p[k];
        out.j.resize(1<<m);
        for(int l=1;l<m;l++){
            auto&a=block(w.substr(0,l));auto&b=block(w.substr(l));
            for(unsigned i=0;i<a.j.size();i++)for(unsigned j=0;j<b.j.size();j++){
                auto& u=a.j[i];auto& v=b.j[j];auto& y=out.j[i+(j<<l)];
                R uv=dot(u,v),uq=R(2)*dot(u,b.p),vp=R(2)*dot(v,a.p);
                for(int k=0;k<4;k++)y[k]=y[k]+uv*(a.p[k]-b.p[k])+uq*v[k]-vp*u[k];
            }
            for(int r=l+1;r<m;r++){
                auto&b=block(w.substr(l,r-l));auto&c=block(w.substr(r));
                for(unsigned i=0;i<a.j.size();i++)for(unsigned j=0;j<b.j.size();j++)for(unsigned t=0;t<c.j.size();t++){
                    auto&u=a.j[i];auto&v=b.j[j];auto&z=c.j[t];
                    R uz=R(2)*dot(u,z),uv=dot(u,v),vz=dot(v,z);
                    auto&y=out.j[i+(j<<l)+(t<<r)];
                    for(int k=0;k<4;k++)y[k]=y[k]+uz*v[k]-uv*z[k]-vz*u[k];
                }
            }
        }
        if(m<n-1){
            R inv=R(1)/dot(out.p,out.p);
            for(auto&v:out.j)for(auto&x:v)x=x*inv;
        }
        return out;
    }
};
template<class R> R readval(){string t;std::cin>>t;if constexpr(std::is_same_v<R,F>)return F(std::stol(t));else if constexpr(std::is_same_v<R,double>)return std::stod(t);else return mpf_class(t);}
template<class R> void process(int n,int count){
    int dim=1;for(int i=2;i<n;i++)dim*=i;
    vector<vector<R>> C(dim,vector<R>(dim));
    for(auto&r:C)for(auto&x:r)x=readval<R>();
    for(int point=0;point<count;point++){
        BG<R> bg;bg.n=n;
        int ward;std::cin>>ward;
        for(int i=0;i<n;i++){
            auto& b=bg.blocks[string(1,'0'+i)];
            for(auto&x:b.p)x=readval<R>();
            b.j.resize(2);for(auto&v:b.j)for(auto&x:v)x=readval<R>();
            if(i==ward)b.j[0]=b.j[1]=b.p;
        }
        // Rotate each trace to place root 0 last. Keep both orientations.
        string w;for(int i=1;i<n;i++)w+=char('0'+i);
        int nh=1<<n;
        vector<vector<R>> re(dim,vector<R>(nh)),im=re;
        int row=0;
        do{
            auto&j=bg.block(w).j;auto&root=bg.blocks["0"].j;
            for(int mask=0;mask<nh;mask++){
                int local=0;
                for(int i=0;i<n-1;i++)local|=((mask>>(w[i]-'0'))&1)<<i;
                R x=dot(root[mask&1],j[local]);
                int power=__builtin_popcount((unsigned)(mask & ~(ward<0?0:1<<ward)))%4;
                (power%2?im:re)[row][mask]=power<2?x:R(0)-x;
            }
            for(int bit=1;bit<nh;bit*=2)for(int i=0;i<nh;i++)if(!(i&bit)){
                for(auto*arr:{&re,&im}){
                    R a=(*arr)[row][i],b=(*arr)[row][i+bit];
                    (*arr)[row][i]=a+b;(*arr)[row][i+bit]=a-b;
                }
            }
            row++;
        }while(std::next_permutation(w.begin(),w.end()));
        R total=0;
        // Conjugate helicities have equal norm; explicitly include all here.
        for(int i=0;i<dim;i++)for(int j=0;j<=i;j++){
            R h=0;
            for(int k=0;k<nh;k++)h=h+re[i][k]*re[j][k]+im[i][k]*im[j][k];
            total=total+C[i][j]*R(i==j?1:2)*h;
        }
        total=total*R(4)/R(nh);
        // Relative Ward diagnostic uses the maximum amplitude before colour summation.
        R peak=0;
        if constexpr(!std::is_same_v<R,F>){
            for(auto*arr:{&re,&im})for(auto&r:*arr)for(auto&x:r)if(abs(x)>peak)peak=abs(x);
            std::cout.precision(60);std::cout<<total<<" "<<peak<<std::endl;
        }else{
            bool nonzero=false;for(auto*arr:{&re,&im})for(auto&r:*arr)for(auto&x:r)nonzero|=x.x!=0;
            std::cout<<total.x<<" "<<nonzero<<std::endl;
        }
    }
}
int main(){char mode;int n,ct;std::cin>>mode>>n>>ct;mpf_set_default_prec(224);
    if(mode=='f')process<F>(n,ct);else if(mode=='d')process<double>(n,ct);else process<mpf_class>(n,ct);
}

