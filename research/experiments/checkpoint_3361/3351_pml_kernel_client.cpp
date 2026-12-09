#include <fstream>
#include <iostream>
#include <chrono>
#include <NTL/lzz_pX.h>
#include <NTL/mat_lzz_p.h>
#include "mat_lzz_pX_kernel.h"
#include "mat_lzz_pX_arith.h"
#include "mat_lzz_pX_multiply.h"
PML_CLIENT
int main(int argc,char**argv){
 if(argc!=4){std::cerr<<"input output target_start\n";return 2;}
 auto start=std::chrono::steady_clock::now();std::ifstream in(argv[1]);long prime,m,n,entries;in>>prime>>m>>n>>entries;zz_p::UserFFTInit(prime);Mat<zz_pX>A;A.SetDims(m,n);
 for(long k=0;k<entries;k++){long i,j,len;in>>i>>j>>len;for(long e=0;e<len;e++){long c;in>>c;SetCoeff(A[i][j],e,c);}}if(!in){std::cerr<<"input failed\n";return 3;}
 std::cout<<"INPUT_READY "<<m<<" "<<n<<" "<<entries<<std::endl;VecLong shift(m,0);Mat<zz_pX>K;kernel_basis(K,A,shift);std::cout<<"KERNEL_READY "<<K.NumRows()<<" "<<K.NumCols()<<std::endl;
 long target=std::stol(argv[3]);std::vector<long> keep;for(long i=0;i<K.NumRows();i++){bool yes=target<0;for(long j=target;j>=0&&j<m;j++)if(!IsZero(K[i][j]))yes=true;if(yes)keep.push_back(i);}
 Mat<zz_pX>W;W.SetDims(keep.size(),m);for(size_t i=0;i<keep.size();i++)W[i]=K[keep[i]];Mat<zz_pX>check;multiply(check,W,A);if(!IsZero(check)){std::cerr<<"EXACT_KERNEL_IDENTITY_FAILURE\n";return 4;}
 std::ofstream out(argv[2]);out<<prime<<" "<<W.NumRows()<<" "<<m<<"\n";for(long i=0;i<W.NumRows();i++)for(long j=0;j<m;j++)if(!IsZero(W[i][j]))out<<i<<" "<<j<<" "<<W[i][j]<<"\n";
 std::cout<<"SELECTED_IDENTITIES_VERIFIED "<<W.NumRows()<<" seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
}
