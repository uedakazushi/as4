// Bounded two-parameter finite-field coefficient discovery, never char0 proof.
#include <flint/nmod_poly.h>
#include <flint/nmod_mat.h>
#include <flint/fmpz.h>
#include <chrono>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
using U=ulong;
static void req(bool b,const char*s){if(!b)throw std::runtime_error(s);}
struct Poly {size_t dk,dt;std::vector<uint32_t> c,v;};
int main(int argc,char**argv){try{
 req(argc==4,"usage: grid INPUT_DIRECTORY PRIME OUTPUT_DIRECTORY");std::string dir=argv[1],outdir=argv[3];U p=std::stoul(argv[2]);req(p<2000000000&&n_is_prime(p),"prime field gate");nmod_t mod;nmod_init(&mod,p);
 auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};auto gate=[&](){req(seconds()<120,"120-second grid-prime budget");};
 auto mul=[&](U a,U b){return nmod_mul(a,b,mod);};auto add=[&](U a,U b){return nmod_add(a,b,mod);};
 size_t n,m,nf,nk,nt,np;std::ifstream in(dir+"/grid_input.txt");in>>n>>m>>nf>>nk>>nt>>np;
 req(bool(in)&&n>0&&n<=33&&m>0&&m<=2&&nf==19&&nk<=76&&nt<=32&&np==n*(n+m)+nf+m,"finite grid shape gates");size_t count=nk*nt,nmatrix=n*(n+m);std::vector<Poly> polys;fmpz_t z;fmpz_init(z);size_t allterms=0;
 for(size_t i=0;i<np;++i){gate();size_t dk,dt,nnz;std::string den;in>>dk>>dt>>nnz>>den;req(bool(in)&&dk<=100&&dt<=64&&nnz<=(dk+1)*(dt+1),"parameter polynomial input gate");allterms+=nnz;req(allterms<=5000000,"five million parameter-term gate");
  req(fmpz_set_str(z,den.c_str(),10)==0&&fmpz_bits(z)<=4096,"constant denominator bit gate");U dd=fmpz_fdiv_ui(z,p);req(dd,"bad prime coefficient denominator");U inv=n_invmod(dd,p);Poly q;q.dk=dk;q.dt=dt;q.c.assign((dk+1)*(dt+1),0);
  for(size_t j=0;j<nnz;++j){size_t a,b;std::string c;in>>a>>b>>c;req(bool(in)&&a<=dk&&b<=dt&&fmpz_set_str(z,c.c_str(),10)==0&&fmpz_bits(z)<=4096,"parameter coefficient gate");req(!q.c[a*(dt+1)+b],"duplicate parameter term");q.c[a*(dt+1)+b]=mul(fmpz_fdiv_ui(z,p),inv);}
  polys.push_back(std::move(q));
 }
 std::vector<std::vector<int>> exponents(nmatrix,std::vector<int>(nf));std::vector<int> lo(nf,0),hi(nf,0);
 for(size_t i=0;i<nmatrix;++i)for(size_t f=0;f<nf;++f){int e;in>>e;req(bool(in)&&e>=-128&&e<=128,"signed valuation128 gate");exponents[i][f]=e;lo[f]=std::min(lo[f],e);hi[f]=std::max(hi[f],e);}
 std::vector<U> ks(nk),ts(nt);for(size_t i=0;i<nk;++i)ks[i]=10000+i;for(size_t i=0;i<nt;++i)ts[i]=2000000+i;
 auto evaluate=[&](const Poly&q,U k,U t){U v=0;for(size_t aa=q.dk+1;aa-->0;){U w=0;for(size_t bb=q.dt+1;bb-->0;)w=add(mul(w,t),q.c[aa*(q.dt+1)+bb]);v=add(mul(v,k),w);}return v;};
 for(size_t index=0;index<np;++index){gate();auto&q=polys[index];q.v.assign(count,0);std::vector<U> kt((q.dk+1)*nt);
  for(size_t a=0;a<=q.dk;++a)for(size_t j=0;j<nt;++j){U v=0;for(size_t b=q.dt+1;b-->0;)v=add(mul(v,ts[j]),q.c[a*(q.dt+1)+b]);kt[a*nt+j]=v;}
  for(size_t i=0;i<nk;++i)for(size_t j=0;j<nt;++j){U v=0;for(size_t a=q.dk+1;a-->0;)v=add(mul(v,ks[i]),kt[a*nt+j]);q.v[i*nt+j]=v;}
 }
 std::cout<<"GRID_EVALUATED "<<np<<" polynomials "<<count<<" points seconds "<<seconds()<<std::endl;
 nmod_mat_t A,B,X;nmod_mat_init(A,n,n,p);nmod_mat_init(B,n,m,p);nmod_mat_init(X,n,m,p);std::vector<std::vector<U>> values(n*m,std::vector<U>(count));
 auto solve=[&](size_t at,U k,U t,bool grid){
  std::vector<std::vector<U>> powers(nf);for(size_t f=0;f<nf;++f){U v=grid?polys[nmatrix+f].v[at]:evaluate(polys[nmatrix+f],k,t);req(v,"grid hit fixed factor zero");powers[f].assign(hi[f]-lo[f]+1,0);powers[f][-lo[f]]=1;U iv=n_invmod(v,p);for(int e=1;e<=hi[f];++e)powers[f][e-lo[f]]=mul(powers[f][e-1-lo[f]],v);for(int e=-1;e>=lo[f];--e)powers[f][e-lo[f]]=mul(powers[f][e+1-lo[f]],iv);}
  std::vector<U> ds(m);for(size_t j=0;j<m;++j)ds[j]=grid?polys[nmatrix+nf+j].v[at]:evaluate(polys[nmatrix+nf+j],k,t);
  for(size_t i=0;i<n;++i)for(size_t j=0;j<n+m;++j){size_t q=i*(n+m)+j;U v=grid?polys[q].v[at]:evaluate(polys[q],k,t);for(size_t f=0;f<nf;++f)if(exponents[q][f])v=mul(v,powers[f][exponents[q][f]-lo[f]]);if(j<n)nmod_mat_entry(A,i,j)=v;else nmod_mat_entry(B,i,j-n)=mul(v,ds[j-n]);}
  req(nmod_mat_solve(X,A,B),"grid hit singular selected matrix");
 };
 for(size_t at=0;at<count;++at){if(at%100==0)gate();solve(at,0,0,true);for(size_t i=0;i<n;++i)for(size_t j=0;j<m;++j)values[i*m+j][at]=nmod_mat_entry(X,i,j);}
 std::vector<std::vector<U>> coefficients(n*m,std::vector<U>(count));nmod_poly_t interpolant;nmod_poly_init(interpolant,p);
 for(size_t zidx=0;zidx<n*m;++zidx){gate();std::vector<U> tmp(count),ys(std::max(nk,nt));
  for(size_t i=0;i<nk;++i){for(size_t j=0;j<nt;++j)ys[j]=values[zidx][i*nt+j];nmod_poly_interpolate_nmod_vec(interpolant,ts.data(),ys.data(),nt);for(size_t b=0;b<nt;++b)tmp[i*nt+b]=nmod_poly_get_coeff_ui(interpolant,b);}
  for(size_t b=0;b<nt;++b){for(size_t i=0;i<nk;++i)ys[i]=tmp[i*nt+b];nmod_poly_interpolate_nmod_vec(interpolant,ks.data(),ys.data(),nk);for(size_t a=0;a<nk;++a)coefficients[zidx][a*nt+b]=nmod_poly_get_coeff_ui(interpolant,a);}
 }
 for(auto point:std::vector<std::pair<U,U>>{{12345,3456789},{54321,1234567}}){gate();solve(0,point.first,point.second,false);for(size_t i=0;i<n;++i)for(size_t j=0;j<m;++j){U v=0;auto&cs=coefficients[i*m+j];for(size_t a=nk;a-->0;){U w=0;for(size_t b=nt;b-->0;)w=add(mul(w,point.second),cs[a*nt+b]);v=add(mul(v,point.first),w);}req(v==nmod_mat_entry(X,i,j),"heldout point rejects numerator denominator ansatz");}}
 gate();std::ofstream out(outdir+"/grid_coefficients.txt");out<<n<<' '<<m<<' '<<nk<<' '<<nt<<' '<<p<<'\n';for(auto&cs:coefficients){for(auto v:cs)out<<v<<' ';out<<'\n';}
 std::cout<<"FINITE_GRID_TWO_HELDOUT_POINTS_PASS_DISCOVERY_ONLY seconds "<<seconds()<<std::endl;nmod_poly_clear(interpolant);nmod_mat_clear(A);nmod_mat_clear(B);nmod_mat_clear(X);fmpz_clear(z);return 0;
 }catch(const std::exception&e){std::cerr<<"NO_BIVARIATE_MEMBERSHIP: "<<e.what()<<std::endl;return 1;}}
