// Exact weak-Popov column reductions over Fp[k],including positive source traces.
// Bounded discovery. All210 original polynomial rows are multiplied before output.
#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/fmpz.h>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <memory>
#include <algorithm>
#include <cassert>
#include <chrono>
static std::vector<slong> shifts;
struct Column{
 std::vector<nmod_poly_struct>v,w;slong pos=-1,degree=-1;
 Column(slong r,slong n,ulong p):v(r),w(n){for(auto&a:v)nmod_poly_init(&a,p);for(auto&a:w)nmod_poly_init(&a,p);}
 ~Column(){for(auto&a:v)nmod_poly_clear(&a);for(auto&a:w)nmod_poly_clear(&a);}
 void leading(){pos=-1;degree=-100000;for(slong i=0;i<(slong)v.size();i++){slong d=nmod_poly_degree(&v[i]);if(d>=0&&(pos<0||d+shifts[i]>=degree)){degree=d+shifts[i];pos=i;}}}
};
int main(int argc,char**argv){
 assert(argc==4||argc==5);bool interleaved=argc==5&&std::string(argv[4])=="interleaved";bool shifted=argc==5&&std::string(argv[4])=="primitive_shifted";auto start=std::chrono::steady_clock::now();auto secs=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};std::ifstream in(argv[1]);slong nr,n,ne;in>>nr>>n>>ne;assert(nr==210&&n==315&&ne<=40000);ulong p=std::stoul(argv[3]);assert(p<2147483648UL);slong unused;for(int i=0;i<177;i++)in>>unused;
 nmod_poly_mat_t full;nmod_poly_mat_init(full,nr,n+1,p);fmpz_t z;fmpz_init(z);
 for(slong h=0;h<ne;h++){slong i,j,nnz;in>>i>>j>>nnz;assert(i>=0&&i<nr&&j>=0&&j<=n&&nnz<=65);for(slong b=0;b<nnz;b++){slong a;std::string c;in>>a>>c;assert(a>=0&&a<=64);assert(!fmpz_set_str(z,c.c_str(),10)&&fmpz_bits(z)<=512);nmod_poly_set_coeff_ui(nmod_poly_mat_entry(full,i,j),a,fmpz_fdiv_ui(z,p));}}
 shifts.assign(nr,0);if(shifted)for(slong i=0;i<nr;i++){slong m=0;for(slong j=0;j<n;j++)m=FLINT_MAX(m,nmod_poly_degree(nmod_poly_mat_entry(full,i,j)));shifts[i]=-m;}
 std::vector<std::unique_ptr<Column>>basis(nr);std::unique_ptr<Column>answer;slong reductions=0,rank=0; nmod_poly_t q,rem,tmp,check,g,den;nmod_poly_init(q,p);nmod_poly_init(rem,p);nmod_poly_init(tmp,p);nmod_poly_init(check,p);nmod_poly_init(g,p);nmod_poly_init(den,p);
 std::vector<slong>order;for(slong j=0;j<n;j++)order.push_back(j);if(interleaved)std::stable_sort(order.begin(),order.end(),[](slong a,slong b){return std::make_pair(a%45,a/45)<std::make_pair(b%45,b/45);});if(shifted){std::vector<slong>deg(n);for(slong j=0;j<n;j++){deg[j]=-100000;for(slong i=0;i<nr;i++)if(!nmod_poly_is_zero(nmod_poly_mat_entry(full,i,j)))deg[j]=FLINT_MAX(deg[j],nmod_poly_degree(nmod_poly_mat_entry(full,i,j))+shifts[i]);}std::stable_sort(order.begin(),order.end(),[&](slong a,slong b){return deg[a]<deg[b];});}order.push_back(n);
 for(slong j:order){
  auto a=std::make_unique<Column>(nr,n+1,p);for(slong i=0;i<nr;i++)nmod_poly_set(&a->v[i],nmod_poly_mat_entry(full,i,j));nmod_poly_one(&a->w[j]);a->leading();
  while(a->pos>=0){assert(secs()<240&&reductions<50000&&a->degree<=1024);slong pos=a->pos;if(!basis[pos]){basis[pos]=std::move(a);rank++;break;}auto&b=basis[pos];if(a->degree<b->degree)a.swap(b);
   nmod_poly_divrem(q,rem,&a->v[pos],&b->v[pos]);assert(!nmod_poly_is_zero(q));
   for(slong i=0;i<nr;i++){nmod_poly_mul(tmp,q,&b->v[i]);nmod_poly_sub(&a->v[i],&a->v[i],tmp);}
   for(slong i=0;i<=n;i++){nmod_poly_mul(tmp,q,&b->w[i]);nmod_poly_sub(&a->w[i],&a->w[i],tmp);assert(nmod_poly_degree(&a->w[i])<=2048);}
   a->leading();reductions++;if(reductions%1000==0)std::cout<<"H4_MODULE_REDUCTIONS "<<reductions<<" input "<<j<<" rank "<<rank<<" seconds "<<secs()<<std::endl;
  }
  if(a&&a->pos<0&&!nmod_poly_is_zero(&a->w[n])){answer=std::move(a);break;}
  if(j%30==0)std::cout<<"H4_MODULE_INPUT "<<j<<" rank "<<rank<<" reductions "<<reductions<<" seconds "<<secs()<<std::endl;
 }
 assert(answer);nmod_poly_set(g,&answer->w[n]);for(slong j=0;j<n;j++)nmod_poly_gcd(g,g,&answer->w[j]);
 for(slong j=0;j<=n;j++){nmod_poly_divrem(q,rem,&answer->w[j],g);assert(nmod_poly_is_zero(rem));nmod_poly_set(&answer->w[j],q);}
 nmod_poly_set(den,&answer->w[n]);ulong unit=n_invmod(nmod_poly_get_coeff_ui(den,nmod_poly_degree(den)),p);nmod_poly_scalar_mul_nmod(den,den,unit);
 for(slong j=0;j<n;j++)nmod_poly_scalar_mul_nmod(&answer->w[j],&answer->w[j],unit? p-unit:0);
 slong maxdeg=0;for(slong j=0;j<n;j++)maxdeg=FLINT_MAX(maxdeg,nmod_poly_degree(&answer->w[j]));
 for(slong i=0;i<nr;i++){nmod_poly_zero(check);for(slong j=0;j<n;j++){nmod_poly_mul(tmp,nmod_poly_mat_entry(full,i,j),&answer->w[j]);nmod_poly_add(check,check,tmp);}nmod_poly_mul(tmp,nmod_poly_mat_entry(full,i,n),den);nmod_poly_sub(check,check,tmp);assert(nmod_poly_is_zero(check));}
 assert(!nmod_poly_is_zero(den)&&secs()<300);std::ofstream out(argv[2]);auto write=[&](nmod_poly_t f){slong len=nmod_poly_length(f);out<<len;for(slong a=0;a<len;a++)out<<' '<<nmod_poly_get_coeff_ui(f,a);out<<'\n';};write(den);for(slong j=0;j<n;j++)write(&answer->w[j]);std::cout<<"PASS_MODULAR_MODULE_ALL210_POLYNOMIAL_ROWS "<<p<<" Ddegree "<<nmod_poly_degree(den)<<" Wdegree "<<maxdeg<<" reductions "<<reductions<<" seconds "<<secs()<<" DISCOVERY_ONLY"<<std::endl;
 answer.reset();basis.clear();nmod_poly_clear(q);nmod_poly_clear(rem);nmod_poly_clear(tmp);nmod_poly_clear(check);nmod_poly_clear(g);nmod_poly_clear(den);fmpz_clear(z);nmod_poly_mat_clear(full);flint_cleanup();
}
