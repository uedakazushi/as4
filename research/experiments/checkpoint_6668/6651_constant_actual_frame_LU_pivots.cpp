#include <flint/nmod_mat.h>
#include <flint/fmpz.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>
uint32_t r32(std::istream&f){uint32_t x;f.read((char*)&x,4);if(!f)throw std::runtime_error("short input");return x;}
uint64_t r64(std::istream&f){uint64_t x;f.read((char*)&x,8);if(!f)throw std::runtime_error("short input");return x;}
int main(int argc,char**argv){try{
 if(argc!=3)return 2;std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x41533447)throw std::runtime_error("magic");uint32_t n=r32(f),nr=r32(f),nt=r32(f);std::vector<uint32_t>keys(n+nt);for(auto&x:keys)x=r32(f);std::vector<uint64_t>minor(n);std::unordered_map<uint64_t,uint32_t>row;
 for(uint32_t i=0;i<n;i++){minor[i]=r64(f);row[minor[i]]=i;}
 nmod_mat_t A;nmod_mat_init(A,n,n,1000000007);fmpz_t z;fmpz_init(z);
 for(uint32_t j=0;j<n+nt;j++){uint32_t count=r32(f);for(uint32_t r=0;r<count;r++){uint64_t w=r64(f);uint32_t terms=r32(f);if(terms!=1)throw std::runtime_error("not constant");uint32_t e=r32(f),nc=r32(f);std::string s(nc,0);f.read(s.data(),nc);if(!f||e||fmpz_set_str(z,s.c_str(),10))throw std::runtime_error("coefficient");if(j<n&&row.count(w))nmod_mat_entry(A,row.at(w),j)=fmpz_fdiv_ui(z,1000000007);}}
 if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("extra data");std::vector<slong>P(n);slong rank=nmod_mat_lu(P.data(),A,1);if(rank!=n)throw std::runtime_error("singular finite guide");std::ofstream out(argv[2]);out<<0<<" "<<n<<"\n";for(uint32_t i=0;i<n;i++)out<<keys[i]<<" "<<minor.at(P[i])<<"\n";std::cout<<"FINITE_LU_PRESCRIBED_GUIDE_ONLY_NOT_QQ_PROOF "<<rank<<" of "<<nr<<std::endl;fmpz_clear(z);nmod_mat_clear(A);return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
