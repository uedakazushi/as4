#include <flint/fmpz_poly_mat.h>
#include <flint/fmpz_poly.h>
#include <flint/fmpz.h>
#include <fstream>
#include <iostream>
#include <string>
#include <chrono>
#include <stdexcept>
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short input");return x;}
uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short input");return x;}
void writepoly(std::ostream&o,const fmpz_poly_t p){o<<"[";fmpz_t c;fmpz_init(c);for(slong k=0;k<fmpz_poly_length(p);k++){fmpz_poly_get_coeff_fmpz(c,p,k);char*s=fmpz_get_str(nullptr,10,c);o<<(k?",":"")<<"\""<<s<<"\"";flint_free(s);}fmpz_clear(c);o<<"]";}
int main(int argc,char**argv){try{if(argc!=3)return 2;auto st=std::chrono::steady_clock::now();auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-st).count();};std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x4153344b)throw std::runtime_error("bad magic");slong nr=r32(f),ns=r32(f),nt=r32(f);if(nr!=ns||ns>200||nt!=3)throw std::runtime_error("bad shape");fmpz_poly_mat_t A,B,X;fmpz_poly_mat_init(A,ns,ns);fmpz_poly_mat_init(B,ns,nt);fmpz_poly_mat_init(X,ns,nt);fmpz_t c;fmpz_init(c);for(slong j=0;j<ns+nt;j++){r32(f);slong n=r32(f);for(slong k=0;k<n;k++){slong row=r64(f),nn=r32(f);if(row<0||row>=nr)throw std::runtime_error("row range");auto entry=j<ns?fmpz_poly_mat_entry(A,row,j):fmpz_poly_mat_entry(B,row,j-ns);for(slong l=0;l<nn;l++){slong e=r32(f),ln=r32(f);std::string s(ln,0);f.read(s.data(),ln);if(!f||fmpz_set_str(c,s.c_str(),10))throw std::runtime_error("bad coefficient");fmpz_poly_set_coeff_fmpz(entry,e,c);}}}std::cout<<"POLYNOMIAL_SQUARE_READY "<<ns<<" "<<sec()<<std::endl;fmpz_poly_t den;fmpz_poly_init(den);if(!fmpz_poly_mat_solve_fflu(X,den,A,B)||fmpz_poly_is_zero(den))throw std::runtime_error("singular square");std::cout<<"EXACT_SOLVE_RETURNED den_degree "<<fmpz_poly_degree(den)<<" seconds "<<sec()<<std::endl;std::ofstream o(argv[2]);o<<"{\"status\":\"POLYNOMIAL_SQUARE_SOLUTION_FULL_ROWS_REPLAY_PENDING\",\"denominator\":";writepoly(o,den);o<<",\"numerators\":[";for(slong i=0;i<ns;i++){o<<(i?",":"")<<"[";for(slong j=0;j<nt;j++){if(j)o<<",";writepoly(o,fmpz_poly_mat_entry(X,i,j));}o<<"]";}o<<"],\"seconds\":"<<sec()<<"}\n";return 0;}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
