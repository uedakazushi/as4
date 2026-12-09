#include <algorithm>
#include <fstream>
#include <iostream>
#include <chrono>
#include <NTL/lzz_pX.h>
#include <NTL/BasicThreadPool.h>
#include <NTL/mat_lzz_p.h>
#include "mat_lzz_pX_kernel.h"
#include "mat_lzz_pX_arith.h"
#include "mat_lzz_pX_multiply.h"
PML_CLIENT
#include "3376_kernel_popov.hpp"
int main(int argc,char**argv){
 if(argc!=4&&argc!=5){std::cerr<<"input output target_start\n";return 2;}
 auto start=std::chrono::steady_clock::now();std::ifstream in(argv[1]);long prime,m,n,entries;in>>prime>>m>>n>>entries;zz_p::UserFFTInit(prime);SetNumThreads(4);Mat<zz_pX>A;A.SetDims(m,n);
 for(long k=0;k<entries;k++){long i,j,len;in>>i>>j>>len;for(long e=0;e<len;e++){long c;in>>c;SetCoeff(A[i][j],e,c);}}if(!in){std::cerr<<"input failed\n";return 3;}
 std::cout<<"INPUT_READY "<<m<<" "<<n<<" "<<entries<<std::endl;VecLong shift(m,0);Mat<zz_pX>K;Mat<zz_pX>copy(A);std::cout<<"KERNEL_BEGIN seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
 kernel_basis_zls_via_interpolation(K,copy,shift);
 std::cout<<"RAW_KERNEL_READY "<<K.NumRows()<<" "<<K.NumCols()<<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
 {std::ofstream raw(std::string(argv[2])+".raw"); raw<<prime<<" "<<K.NumRows()<<" "<<m<<"\n";for(long i=0;i<K.NumRows();i++)for(long j=0;j<m;j++)if(!IsZero(K[i][j]))raw<<i<<" "<<j<<" "<<K[i][j]<<"\n";}
 canonical_kernel_popov(K);
 std::cout<<"CANONICAL_STAGE_END seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;std::cout<<"KERNEL_READY "<<K.NumRows()<<" "<<K.NumCols()<<std::endl;
 long target=std::stol(argv[3]);std::vector<long> keep;
 {std::ofstream all(std::string(argv[2])+".all");all<<prime<<" "<<K.NumRows()<<" "<<m<<"\n";long rr=0;for(long i=0;i<K.NumRows();i++){bool yes=false;for(long c=std::max<long>(0,target);c<m;c++)if(!IsZero(K[i][c]))yes=true;if(yes)rr++;for(long j=0;j<m;j++)if(!IsZero(K[i][j]))all<<i<<" "<<j<<" "<<K[i][j]<<"\n";}std::cout<<"EXPORTED_TARGET_KERNEL_CANDIDATES "<<rr<<std::endl;}

 if(target<0){for(long i=0;i<K.NumRows();i++)keep.push_back(i);}else{
  Mat<zz_p>T;T.SetDims(0,m-target);long rank=0;
  for(long i=0;i<K.NumRows()&&rank<m-target;i++){
   Mat<zz_p>trial;trial.SetDims(keep.size()+1,m-target);
   for(size_t j=0;j<keep.size();j++)for(long c=target;c<m;c++)trial[j][c-target]=eval(K[keep[j]][c],to_zz_p(3));
   for(long c=target;c<m;c++)trial[keep.size()][c-target]=eval(K[i][c],to_zz_p(3));
   long r=gauss(trial);if(r>rank){keep.push_back(i);rank=r;}
  }
 }
 std::cout<<"TARGET_RELATION_ROWS "<<keep.size()<<std::endl;
 if(argc==5){std::ifstream full(argv[4]);long pp,mm,nn,ee;full>>pp>>mm>>nn>>ee;if(pp!=prime||mm!=m)return 5;A.kill();A.SetDims(mm,nn);for(long k=0;k<ee;k++){long i,j,len;full>>i>>j>>len;for(long e=0;e<len;e++){long c;full>>c;SetCoeff(A[i][j],e,c);}}if(!full)return 6;std::cout<<"FULL_SOURCE_RESTORED "<<nn<<std::endl;}
 Mat<zz_pX>W;W.SetDims(keep.size(),m);for(size_t i=0;i<keep.size();i++)W[i]=K[keep[i]];Mat<zz_pX>check;multiply(check,W,A);if(!IsZero(check)){std::cerr<<"EXACT_KERNEL_IDENTITY_FAILURE\n";return 4;}
 std::ofstream out(argv[2]);out<<prime<<" "<<W.NumRows()<<" "<<m<<"\n";for(long i=0;i<W.NumRows();i++)for(long j=0;j<m;j++)if(!IsZero(W[i][j]))out<<i<<" "<<j<<" "<<W[i][j]<<"\n";
 std::cout<<"SELECTED_IDENTITIES_VERIFIED "<<W.NumRows()<<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
}
