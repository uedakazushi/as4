// One-prime exact full-degree polynomial Cramer grid. New univariate
// algorithm; the old bivariate22-minor backend and its33-prime cap are unchanged.
#include <flint/flint.h>
#include <flint/fmpz_poly.h>
#include <flint/nmod_poly.h>
#include <flint/ulong_extras.h>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <vector>
#include <unistd.h>
using U=uint32_t;
static inline U mul(U a,U b,U p){return uint64_t(a)*b%p;}
static inline U plus(U a,U b,U p){U c=a+b;return c>=p?c-p:c;}
static inline U minus(U a,U b,U p){return a>=b?a-b:a+p-b;}
static bool cramer(std::vector<U>A,int n,U p,std::vector<U>&out){
 U det=1;std::vector<U>inv(n);
 for(int j=0;j<n;j++){
  int h=j;while(h<n&&!A[h*(n+1)+j])h++;
  if(h==n)return false;
  if(h!=j){for(int c=j;c<=n;c++)std::swap(A[h*(n+1)+c],A[j*(n+1)+c]);det=p-det;}
  U pivot=A[j*(n+1)+j];det=mul(det,pivot,p);inv[j]=n_invmod(pivot,p);
  for(int i=j+1;i<n;i++){
   U f=mul(A[i*(n+1)+j],inv[j],p);A[i*(n+1)+j]=0;
   for(int c=j+1;c<=n;c++)A[i*(n+1)+c]=minus(A[i*(n+1)+c],mul(f,A[j*(n+1)+c],p),p);
  }
 }
 std::vector<U>x(n);
 for(int i=n-1;i>=0;i--){U s=A[i*(n+1)+n];for(int j=i+1;j<n;j++)s=minus(s,mul(A[i*(n+1)+j],x[j],p),p);x[i]=mul(s,inv[i],p);}
 out.resize(n+1);out[0]=det;for(int i=0;i<n;i++)out[i+1]=mul(det,x[i],p);return true;
}
int main(int argc,char**argv){
 assert(argc==5);alarm(120);U p=std::stoul(argv[2]);int D=std::stoi(argv[3]);
 assert(p>1000000000U&&p<(1U<<30)&&n_is_prime(p)&&D>=0&&D<=2400);
 FILE*in=fopen(argv[1],"r");assert(in);long n;assert(fscanf(in,"%ld",&n)==1&&n>0&&n<=40);
 int N=D+1,count=n*n+n,limit=2*N-1;assert(limit<int(p));
 std::vector<std::vector<U>>coeff(count);fmpz_poly_t f;fmpz_poly_init(f);long total=0;
 for(auto&co:coeff){assert(fmpz_poly_fread(in,f));int d=fmpz_poly_degree(f);assert(d<=1024&&n*d<=D);total+=d+1;assert(total<=2000000);co.resize(std::max(0,d+1));for(int i=0;i<=d;i++){assert(fmpz_bits(f->coeffs+i)<=40000);co[i]=fmpz_fdiv_ui(f->coeffs+i,p);}}
 fclose(in);fmpz_poly_clear(f);
 // Consecutive-node forward differences use additions after the short
 // initial evaluations. They compute the actual entry polynomials exactly.
 std::vector<U>grid(size_t(limit)*count);
 for(int e=0;e<count;e++){
  auto&co=coeff[e];int d=int(co.size())-1;if(d<0)continue;
  std::vector<U>v(d+1),delta(d+1);
  for(int x=0;x<=d;x++){U y=0;for(int h=d;h>=0;h--)y=plus(mul(y,x,p),co[h],p);v[x]=y;}
  for(int h=0;h<=d;h++){delta[h]=v[0];for(int j=0;j<d-h;j++)v[j]=minus(v[j+1],v[j],p);}
  for(int x=0;x<limit;x++){grid[size_t(x)*count+e]=delta[0];for(int h=0;h<d;h++)delta[h]=plus(delta[h],delta[h+1],p);}
 }
 std::vector<ulong>xs;xs.reserve(N);std::vector<std::vector<ulong>>ys(n+1,std::vector<ulong>(N));
 std::vector<U>A(n*(n+1)),values;
 for(int x=0;x<limit&&int(xs.size())<N;x++){
  for(int i=0;i<n;i++){for(int j=0;j<n;j++)A[i*(n+1)+j]=grid[size_t(x)*count+i*n+j];A[i*(n+1)+n]=grid[size_t(x)*count+n*n+i];}
  if(!cramer(A,n,p,values))continue;
  int j=xs.size();xs.push_back(x);for(int h=0;h<=n;h++)ys[h][j]=values[h];
 }
 if(int(xs.size())!=N)return 20; // bad prime,not an accepted grid
 nmod_t mod;nmod_init(&mod,p);mp_ptr*tree=_nmod_poly_tree_alloc(N);_nmod_poly_tree_build(tree,xs.data(),N,mod);
 std::vector<ulong>w(N),co(N);_nmod_poly_interpolation_weights(w.data(),tree,N,mod);
 std::ofstream out(argv[4],std::ios::binary);U header[4]={U(n),U(D),p,U(N)};out.write((char*)header,sizeof(header));
 for(int h=0;h<=n;h++){
  _nmod_poly_interpolate_nmod_vec_fast_precomp(co.data(),ys[h].data(),tree,w.data(),N,mod);
  std::vector<U>packed(N);for(int j=0;j<N;j++)packed[j]=co[j];out.write((char*)packed.data(),N*sizeof(U));
 }
 _nmod_poly_tree_free(tree,N);assert(out);return 0;
}
