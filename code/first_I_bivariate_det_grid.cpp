// Exact determinant on a full tensor grid over one prime. No rank inference.
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/nmod_mat.h>
#include <flint/nmod_poly.h>
#include <cassert>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>
struct Term {int a,b; ulong c;};
int main(int argc,char**argv) {
  assert(argc==4);
  ulong p=std::stoul(argv[2]);
  assert(p>1000000000UL && p<(1UL<<30) && n_is_prime(p));
  std::ifstream in(argv[1]); int n,dk,dt; in>>n>>dk>>dt;
  assert(in && n>0 && n<=22 && dk>=0 && dk<=264 && dt>=0 && dt<=264);
  assert(p>std::max(dk,dt)+1UL);
  std::vector<std::vector<Term>> entries(n*n); size_t total=0;
  fmpz_t z; fmpz_init(z);
  for(auto &v:entries) {
    int count; in>>count; assert(in && count>=0 && count<=169);
    total+=count; assert(total<=100000);
    for(int h=0;h<count;h++) {
      int a,b; std::string c; in>>a>>b>>c;
      assert(in && a>=0 && a<=12 && b>=0 && b<=12);
      assert(fmpz_set_str(z,c.c_str(),10)==0 && fmpz_bits(z)<=512);
      v.push_back({a,b,fmpz_fdiv_ui(z,p)});
    }
  }
  fmpz_clear(z);
  std::vector<ulong> xp(dk+1),yp(dt+1);
  std::vector<std::vector<ulong>> tp(dt+1,std::vector<ulong>(13,1));
  for(int a=0;a<=dk;a++)xp[a]=a;
  for(int b=0;b<=dt;b++) {
    yp[b]=b;
    for(int h=1;h<=12;h++)tp[b][h]=tp[b][h-1]*b%p;
  }
  nmod_t mod; nmod_init(&mod,p);
  nmod_mat_t A; nmod_mat_init(A,n,n,p);
  nmod_poly_t poly; nmod_poly_init(poly,p);
  std::vector<std::vector<ulong>> taucoeff(dk+1,std::vector<ulong>(dt+1));
  std::vector<std::vector<ulong>> ev(n*n,std::vector<ulong>(13));
  std::vector<ulong> values(dt+1),kp(13);
  for(int a=0;a<=dk;a++) {
    kp[0]=1; for(int h=1;h<=12;h++)kp[h]=kp[h-1]*a%p;
    for(int e=0;e<n*n;e++) {
      std::fill(ev[e].begin(),ev[e].end(),0);
      for(auto t:entries[e]) ev[e][t.b]=nmod_add(ev[e][t.b],nmod_mul(t.c,kp[t.a],mod),mod);
    }
    for(int b=0;b<=dt;b++) {
      for(int e=0;e<n*n;e++) {
        // 13*(p-1)^2 < 2^64 for the enforced prime range.
        uint64_t sum=0; for(int h=0;h<=12;h++)sum+=uint64_t(ev[e][h])*tp[b][h];
        nmod_mat_entry(A,e/n,e%n)=sum%p;
      }
      values[b]=_nmod_mat_det(A);
    }
    nmod_poly_interpolate_nmod_vec(poly,yp.data(),values.data(),dt+1);
    for(int b=0;b<=dt;b++)taucoeff[a][b]=nmod_poly_get_coeff_ui(poly,b);
  }
  std::ofstream out(argv[3]); out<<dk<<" "<<dt<<" "<<p<<"\n";
  std::vector<std::vector<ulong>> result(dk+1,std::vector<ulong>(dt+1));
  values.resize(dk+1);
  for(int b=0;b<=dt;b++) {
    for(int a=0;a<=dk;a++)values[a]=taucoeff[a][b];
    nmod_poly_interpolate_nmod_vec(poly,xp.data(),values.data(),dk+1);
    for(int a=0;a<=dk;a++)result[a][b]=nmod_poly_get_coeff_ui(poly,a);
  }
  for(int a=0;a<=dk;a++)for(int b=0;b<=dt;b++)out<<result[a][b]<<"\n";
  assert(out); nmod_poly_clear(poly); nmod_mat_clear(A);
}
