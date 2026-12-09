// Evaluation/interpolation discovery,with all210 polynomial rows as adoption gate.
// The characteristic-zero certificate still requires an independent QQ replay.
#include <flint/flint.h>
#include <flint/nmod_poly.h>
#include <flint/nmod_poly_mat.h>
#include <flint/nmod_mat.h>
#include <flint/fmpz.h>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
#include <cassert>
#include <chrono>
struct Entry {slong i,j;};
int main(int argc,char**argv){
 assert(argc==4);auto start=std::chrono::steady_clock::now();auto secs=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};std::ifstream in(argv[1]);slong nr,n,ne;in>>nr>>n>>ne;assert(nr==210&&n==177&&ne<=40000);ulong p=std::stoul(argv[3]);assert(p<2147483648UL);std::vector<slong>rows(n),index(nr,-1);for(slong i=0;i<n;i++){in>>rows[i];assert(rows[i]>=0&&rows[i]<nr&&index[rows[i]]<0);index[rows[i]]=i;}
 nmod_poly_mat_t full;nmod_poly_mat_init(full,nr,n+1,p);fmpz_t z;fmpz_init(z);std::vector<Entry>entries;
 for(slong h=0;h<ne;h++){slong i,j,nnz;in>>i>>j>>nnz;assert(i>=0&&i<nr&&j>=0&&j<=n&&nnz<=65);for(slong b=0;b<nnz;b++){slong a;std::string c;in>>a>>c;assert(a>=0&&a<=64);assert(!fmpz_set_str(z,c.c_str(),10)&&fmpz_bits(z)<=512);nmod_poly_set_coeff_ui(nmod_poly_mat_entry(full,i,j),a,fmpz_fdiv_ui(z,p));}if(index[i]>=0)entries.push_back({i,j});}
 nmod_mat_t A,B,X;nmod_mat_init(A,n,n,p);nmod_mat_init(B,n,1,p);nmod_mat_init(X,n,1,p);std::vector<ulong>xs;std::vector<std::vector<ulong>>ys(n);ulong trial=2;bool success=false;
 nmod_poly_t product,interp,r0,r1,b0,b1,quot,rem,tmp,next,common,g,den,check;nmod_poly_init(product,p);nmod_poly_init(interp,p);nmod_poly_init(r0,p);nmod_poly_init(r1,p);nmod_poly_init(b0,p);nmod_poly_init(b1,p);nmod_poly_init(quot,p);nmod_poly_init(rem,p);nmod_poly_init(tmp,p);nmod_poly_init(next,p);nmod_poly_init(common,p);nmod_poly_init(g,p);nmod_poly_init(den,p);nmod_poly_init(check,p);
 std::vector<nmod_poly_struct>numerators(n),denominators(n),weights(n);for(slong j=0;j<n;j++){nmod_poly_init(&numerators[j],p);nmod_poly_init(&denominators[j],p);nmod_poly_init(&weights[j],p);}
 for(slong N: {512L,1024L,2048L}){
  while((slong)xs.size()<N){assert(trial<8192&&secs()<240);nmod_mat_zero(A);nmod_mat_zero(B);for(auto e:entries){ulong v=nmod_poly_evaluate_nmod(nmod_poly_mat_entry(full,e.i,e.j),trial);if(e.j==n)nmod_mat_entry(B,index[e.i],0)=v;else nmod_mat_entry(A,index[e.i],e.j)=v;}if(nmod_mat_solve(X,A,B)){xs.push_back(trial);for(slong j=0;j<n;j++)ys[j].push_back(nmod_mat_entry(X,j,0));}trial++;if(xs.size()%128==0)std::cout<<"H4_EVAL_SAMPLES "<<xs.size()<<" seconds "<<secs()<<std::endl;}
  nmod_poly_product_roots_nmod_vec(product,xs.data(),N);bool reconstructed=true;nmod_poly_one(common);slong maxnum=0,maxden=0;
  for(slong j=0;j<n;j++){
   nmod_poly_interpolate_nmod_vec_fast(interp,xs.data(),ys[j].data(),N);
   if(nmod_poly_is_zero(interp)){nmod_poly_zero(&numerators[j]);nmod_poly_one(&denominators[j]);continue;}
   nmod_poly_set(r0,product);nmod_poly_set(r1,interp);nmod_poly_zero(b0);nmod_poly_one(b1);
   while(!nmod_poly_is_zero(r1)&&nmod_poly_degree(r1)>N/2+24){nmod_poly_divrem(quot,rem,r0,r1);nmod_poly_mul(tmp,quot,b1);nmod_poly_sub(next,b0,tmp);nmod_poly_swap(r0,r1);nmod_poly_swap(r1,rem);nmod_poly_swap(b0,b1);nmod_poly_swap(b1,next);}
   if(nmod_poly_is_zero(b1)||nmod_poly_degree(b1)>N/2-32){reconstructed=false;break;}
   nmod_poly_gcd(g,r1,b1);nmod_poly_divrem(quot,rem,r1,g);assert(nmod_poly_is_zero(rem));nmod_poly_set(&numerators[j],quot);nmod_poly_divrem(quot,rem,b1,g);assert(nmod_poly_is_zero(rem));nmod_poly_set(&denominators[j],quot);
   ulong lead=n_invmod(nmod_poly_get_coeff_ui(&denominators[j],nmod_poly_degree(&denominators[j])),p);nmod_poly_scalar_mul_nmod(&denominators[j],&denominators[j],lead);nmod_poly_scalar_mul_nmod(&numerators[j],&numerators[j],lead);
   nmod_poly_mul(tmp,interp,&denominators[j]);nmod_poly_sub(tmp,tmp,&numerators[j]);nmod_poly_rem(rem,tmp,product);assert(nmod_poly_is_zero(rem));
   maxnum=FLINT_MAX(maxnum,nmod_poly_degree(&numerators[j]));maxden=FLINT_MAX(maxden,nmod_poly_degree(&denominators[j]));nmod_poly_gcd(g,common,&denominators[j]);nmod_poly_divrem(quot,rem,&denominators[j],g);assert(nmod_poly_is_zero(rem));nmod_poly_mul(tmp,common,quot);nmod_poly_set(common,tmp);assert(nmod_poly_degree(common)<=4096);
  }
  if(!reconstructed){std::cout<<"H4_RATIONAL_INTERPOLATION_BOUND_EXHAUSTED "<<N<<" seconds "<<secs()<<std::endl;continue;}
  for(slong j=0;j<n;j++){nmod_poly_divrem(quot,rem,common,&denominators[j]);assert(nmod_poly_is_zero(rem));nmod_poly_mul(&weights[j],quot,&numerators[j]);assert(nmod_poly_degree(&weights[j])<=4096);}
  slong errors=0;for(slong i=0;i<nr;i++){nmod_poly_zero(check);for(slong j=0;j<n;j++){nmod_poly_mul(tmp,nmod_poly_mat_entry(full,i,j),&weights[j]);nmod_poly_add(check,check,tmp);}nmod_poly_mul(tmp,nmod_poly_mat_entry(full,i,n),common);nmod_poly_sub(check,check,tmp);errors+=!nmod_poly_is_zero(check);}
  std::cout<<"H4_MODULAR_ALL210_POLYNOMIAL_ROWS "<<errors<<" N "<<N<<" maxnum "<<maxnum<<" maxden "<<maxden<<" common "<<nmod_poly_degree(common)<<" seconds "<<secs()<<std::endl;
  if(errors)continue;success=true;break;
 }
 assert(success&&secs()<300);std::ofstream out(argv[2]);auto write=[&](nmod_poly_t f){slong len=nmod_poly_length(f);out<<len;for(slong a=0;a<len;a++)out<<' '<<nmod_poly_get_coeff_ui(f,a);out<<'\n';};write(common);for(slong j=0;j<n;j++)write(&weights[j]);std::cout<<"PASS_MODULAR_EVALUATION_ALL210_POLYNOMIAL_ROWS "<<p<<" seconds "<<secs()<<" DISCOVERY_ONLY"<<std::endl;
 for(slong j=0;j<n;j++){nmod_poly_clear(&numerators[j]);nmod_poly_clear(&denominators[j]);nmod_poly_clear(&weights[j]);}nmod_poly_clear(product);nmod_poly_clear(interp);nmod_poly_clear(r0);nmod_poly_clear(r1);nmod_poly_clear(b0);nmod_poly_clear(b1);nmod_poly_clear(quot);nmod_poly_clear(rem);nmod_poly_clear(tmp);nmod_poly_clear(next);nmod_poly_clear(common);nmod_poly_clear(g);nmod_poly_clear(den);nmod_poly_clear(check);fmpz_clear(z);nmod_poly_mat_clear(full);nmod_mat_clear(A);nmod_mat_clear(B);nmod_mat_clear(X);flint_cleanup();
}
