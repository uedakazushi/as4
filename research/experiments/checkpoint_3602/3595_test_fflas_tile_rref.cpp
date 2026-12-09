#include <givaro/modular.h>
#include <fflas-ffpack/fflas-ffpack.h>
#include <flint/nmod_mat.h>
#include <random>
#include <vector>
#include <iostream>
#include <chrono>
int main(){std::mt19937_64 rng(3591);size_t checks=0;for(uint32_t p:{1009u,65521u,1048573u})for(size_t m:{7u,20u,47u})for(size_t n:{9u,22u,39u})for(int mode=0;mode<3;mode++){
 nmod_mat_t A;nmod_mat_init(A,m,n,p);std::vector<double>D(m*n,0);for(size_t i=0;i<m;i++)for(size_t j=0;j<n;j++){uint32_t v=rng()%p;if(mode==1&&(i%3==0||j%4==0))v=0;if(mode==2&&i>=m/2)v=nmod_mat_entry(A,i-m/2,j);nmod_mat_entry(A,i,j)=v;D[i*n+j]=v;}
 auto rr=nmod_mat_rref(A);Givaro::Modular<double>F(p);std::vector<size_t>P(m),Q(n);auto r=FFPACK::ReducedRowEchelonForm(F,m,n,D.data(),n,P.data(),Q.data(),false,FFPACK::FfpackTileRecursive);FFPACK::getReducedEchelonForm(F,FFLAS::FflasUpper,m,n,r,Q.data(),D.data(),n,FFPACK::FfpackTileRecursive);
 if(r!=size_t(rr)){std::cerr<<"RANK_MISMATCH "<<p<<" "<<m<<" "<<n<<" "<<mode<<" "<<r<<" "<<rr<<"\n";return 1;}for(size_t i=0;i<m;i++)for(size_t j=0;j<n;j++){long long v=llround(D[i*n+j]);v%=p;if(v<0)v+=p;if(v!=nmod_mat_entry(A,i,j)){std::cerr<<"ENTRY_MISMATCH "<<p<<" "<<m<<" "<<n<<" "<<mode<<" "<<i<<" "<<j<<" "<<v<<" "<<nmod_mat_entry(A,i,j)<<"\n";return 1;}checks++;}nmod_mat_clear(A);
 }std::cout<<"PASS_FFLAS_EXTRACTED_RREF_EQUALS_FLINT_81_TILE_RECTANGULAR_RANK_DEFICIENT_CASES "<<checks<<"_ENTRIES\n";
}
