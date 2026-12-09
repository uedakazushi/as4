// Fiberwise modular nonvanishing over cyclotomic integer rings.
// All symbolic parent minors arrive as small primitive integer coefficients.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
using u32 = uint32_t;
using u64 = uint64_t;
struct Field {
    u32 p;
    u64 reciprocal;
    explicit Field(u32 prime): p(prime), reciprocal(UINT64_MAX/prime) {}
    u32 add(u32 x,u32 y) const {u32 z=x+y; return z>=p?z-p:z;}
    u32 sub(u32 x,u32 y) const {return x>=y?x-y:x+p-y;}
    u32 mul(u32 x,u32 y) const {
        u64 z=u64(x)*y;
        u64 q=(__uint128_t(z)*reciprocal)>>64;
        u64 r=z-q*p;
        return r>=p?r-p:r;
    }
    u32 power(u32 x,u32 h) const {
        u32 v=1;
        while(h){if(h&1)v=mul(v,x);x=mul(x,x);h>>=1;}
        return v;
    }
};
using Poly = std::array<u32,7>;
int degree(const Poly& f,int bound) {
    while(bound>=0 && !f[bound])--bound;
    return bound;
}
u32 resultant(Poly f,Poly g,int m,int n,const Field& K) {
    int a=degree(f,m), b=degree(g,n);
    if(a<0||b<0||(a<m&&b<n))return 0;
    u32 acc=1;
    if(a<m) {
        acc=K.power(g[b],m-a);
        if(((m-a)*n)%2) acc=K.sub(0,acc);
    }
    if(b<n) acc=K.power(f[a],n-b);
    while(b>0){
        u32 lead=g[b],inv=K.power(lead,K.p-2);
        if((a*b)%2)acc=K.sub(0,acc);
        for(int i=a;i>=b;--i){
            u32 q=K.mul(f[i],inv);
            for(int j=0;j<b;++j)f[i-b+j]=K.sub(f[i-b+j],K.mul(q,g[j]));
            f[i]=0;
        }
        int r=degree(f,std::min(a,b-1));
        if(r<0)return 0;
        acc=K.mul(acc,K.power(lead,a-r));
        std::swap(f,g);a=b;b=r;
    }
    return K.mul(acc,K.power(g[0],a));
}
struct Term{int i,a,j,t,k,c;};
constexpr int N=202;
bool nonsingular(const std::vector<Term>& terms,u32 a,u32 k,const Field& K) {
    u32 coeff[3][7][17]={};
    u32 pow_a[9]={1};for(int i=1;i<9;++i)pow_a[i]=K.mul(pow_a[i-1],a);
    for(auto m:terms){
        int value=m.c % int(K.p);if(value<0)value+=K.p;
        u32 v=K.mul(value,pow_a[m.a]);
        if(m.k) v=K.mul(v,k);
        auto& c=coeff[m.i][m.t][m.j];c=K.add(c,v);
    }
    if(a==K.p-2)return false;
    std::array<u32,N> xdata,f,g;
    size_t row=0;
    for(u32 x=2;row<N;++x){
        if(x>=K.p)return false;
        if(!K.add(K.mul(x,K.add(a,x)),1))continue;
        Poly u[3]={};
        for(int e=0;e<3;++e)for(int t=0;t<=(e==2?6:5);++t){
            u32 val=0;
            for(int j=(e==2?16:13);j>=0;--j)val=K.add(K.mul(val,x),coeff[e][t][j]);
            u[e][t]=val;
        }
        xdata[row]=x; f[row]=resultant(u[0],u[1],5,5,K);
        g[row]=resultant(u[0],u[2],5,6,K);
        ++row;
    }
    // Column groups f times powers 0..h-1 and g times powers 0..b-1.
    // Pivot in the longer group, replace g by g-lambda*f and f by (x-x0)f.
    // Evaluation at distinct nodes loses exactly the pivot row and one column.
    auto *F=&f, *G=&g;
    int h=113,b=89;
    for(int i=0;i<N;++i){
        if(h<b){std::swap(h,b);std::swap(F,G);}
        int l=i;while(l<N&&!(*F)[l])++l;
        if(l==N)return false;
        std::swap(xdata[i],xdata[l]);std::swap((*F)[i],(*F)[l]);std::swap((*G)[i],(*G)[l]);
        u32 lambda=b?K.mul((*G)[i],K.power((*F)[i],K.p-2)):0;
        for(int j=i+1;j<N;++j){
            if(b)(*G)[j]=K.sub((*G)[j],K.mul(lambda,(*F)[j]));
            (*F)[j]=K.mul((*F)[j],K.sub(xdata[j],xdata[i]));
        }
        --h;
    }
    return true;
}
int main(){
    int length; if(!(std::cin>>length) || length<1 || length>3000)return 2;
    std::vector<Term> terms(length);
    for(auto& m:terms){
        if(!(std::cin>>m.i>>m.a>>m.j>>m.t>>m.k>>m.c))return 2;
        if(m.i<0||m.i>2||m.a<0||m.a>8||m.j<0||m.j>(m.i==2?16:13)
           ||m.t<0||m.t>(m.i==2?6:5)||m.k<0||m.k>1)return 2;
    }
    int d;u32 p,a,k;
    while(std::cin>>d>>p>>a>>k){
        if(p<211||p>=1000000000||a>=p||k>=p)return 2;
        std::cout<<d<<' '<<p<<' '<<a<<' '<<k<<' '<<nonsingular(terms,a,k,Field(p))<<'\n';
    }
}
