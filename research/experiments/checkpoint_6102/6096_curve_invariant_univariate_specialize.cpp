#include <flint/fmpz.h>
#include <flint/fmpz_poly.h>
#include <fstream>
#include <iostream>
#include <vector>
#include <unordered_map>
#include <string>
#include <chrono>
#include <stdexcept>
#include <cstdint>
#include <limits>
struct Pol{fmpz_poly_t p;Pol(){fmpz_poly_init(p);}Pol(const Pol&a){fmpz_poly_init(p);fmpz_poly_set(p,a.p);}Pol(Pol&&a)noexcept{fmpz_poly_init(p);fmpz_poly_swap(p,a.p);}~Pol(){fmpz_poly_clear(p);}};
struct Term{uint32_t exponent;std::string coefficient;};struct Entry{uint64_t row;std::vector<Term> terms;};
uint32_t r32(std::istream&f){uint32_t v;f.read((char*)&v,4);if(!f)throw std::runtime_error("short32");return v;}uint64_t r64(std::istream&f){uint64_t v;f.read((char*)&v,8);if(!f)throw std::runtime_error("short64");return v;}
std::string str(const fmpz_t v){char*p=fmpz_get_str(nullptr,10,v);std::string s(p);flint_free(p);return s;}
int main(int argc,char**argv){try{
 if(argc<4){std::cerr<<"raw-invariant-matrix output-univariate-matrix metadata.json\n";return 2;}
 auto started=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-started).count();};std::ifstream in(argv[1],std::ios::binary);uint32_t magic=r32(in),n=r32(in),nr=r32(in),nt=r32(in);if(magic!=0x41533447||!n||nr!=494||nt!=2)throw std::runtime_error("header");std::vector<uint32_t>keys(n+nt);for(auto&k:keys)k=r32(in);std::vector<uint64_t>minor(n);for(auto&r:minor)r=r64(in);std::vector<std::vector<Entry>>cols(n+nt);unsigned M=0;uint64_t inputterms=0;
 for(unsigned j=0;j<n+nt;j++){unsigned count=r32(in);cols[j].reserve(count);for(unsigned i=0;i<count;i++){Entry e;e.row=r64(in);unsigned nn=r32(in);e.terms.reserve(nn);for(unsigned q=0;q<nn;q++){unsigned packed=r32(in),len=r32(in);if(packed>>24||len>1000000)throw std::runtime_error("inputterm");std::string s(len,0);in.read(s.data(),len);if(!in)throw std::runtime_error("coefficient");unsigned sum=(packed&255)+((packed>>8)&255)+((packed>>16)&255);M=std::max(M,sum);e.terms.push_back({packed,std::move(s)});inputterms++;}cols[j].push_back(std::move(e));}}
 if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing input");std::cout<<"UNIVARIATE_CURVE_INPUT_READY "<<n<<" "<<nr<<" terms "<<inputterms<<" common_k_power "<<M<<" seconds "<<seconds()<<std::endl;
 std::ofstream out(argv[2],std::ios::binary),meta(argv[3]);auto w32=[&](uint32_t v){out.write((char*)&v,4);};auto w64=[&](uint64_t v){out.write((char*)&v,8);};w32(magic);w32(n);w32(nr);w32(nt);for(auto k:keys)w32(k);for(auto r:minor)w64(r);meta<<"{\"status\":\"PASS_EXACT_UNIVARIATE_CURVE_SUBSTITUTION_ALL494_ROWS\",\"formula\":\"s=(k+2)(2k+1)/k,q=(k+2)^3/k,u=(k+1)^2/k\",\"common_k_clearer\":"<<M<<",\"columns\":[";
 Pol k,kp1,kp2,twok1,a0,a1,a2,tmp;fmpz_poly_set_coeff_si(k.p,1,1);fmpz_poly_add_si(kp1.p,k.p,1);fmpz_poly_add_si(kp2.p,k.p,2);fmpz_poly_scalar_mul_si(twok1.p,k.p,2);fmpz_poly_add_si(twok1.p,twok1.p,1);std::unordered_map<unsigned,Pol>cache;fmpz_t co,content;fmpz_init(co);fmpz_init(content);uint64_t outputterms=0;unsigned maxdegree=0;
 for(unsigned j=0;j<n+nt;j++){
  auto&col=cols[j];std::vector<Pol>v(col.size());
  for(unsigned i=0;i<col.size();i++)for(auto&t:col[i].terms){unsigned a=t.exponent&255,b=(t.exponent>>8)&255,c=(t.exponent>>16)&255;if(!cache.count(t.exponent)){Pol basis;fmpz_poly_pow(a0.p,kp2.p,a+3*b);fmpz_poly_pow(a1.p,twok1.p,a);fmpz_poly_mul(a2.p,a0.p,a1.p);fmpz_poly_pow(a0.p,kp1.p,2*c);fmpz_poly_mul(tmp.p,a2.p,a0.p);fmpz_poly_shift_left(basis.p,tmp.p,M-a-b-c);cache.emplace(t.exponent,std::move(basis));}if(fmpz_set_str(co,t.coefficient.c_str(),10))throw std::runtime_error("integercoefficient");fmpz_poly_scalar_addmul_fmpz(v[i].p,cache.at(t.exponent).p,co);}
  unsigned valuation=std::numeric_limits<unsigned>::max();fmpz_zero(content);
  for(auto&p:v){slong len=fmpz_poly_length(p.p);if(!len)continue;unsigned at=0;while(at<(unsigned)len&&fmpz_is_zero(p.p->coeffs+at))at++;valuation=std::min(valuation,at);if(!fmpz_is_one(content))for(slong a=0;a<len;a++){fmpz_gcd(content,content,p.p->coeffs+a);if(fmpz_is_one(content))break;}}
  if(valuation==std::numeric_limits<unsigned>::max()){valuation=0;fmpz_one(content);}if(fmpz_sgn(content)<0)fmpz_neg(content,content);if(fmpz_is_zero(content))throw std::runtime_error("zero content");
  w32(col.size());for(unsigned i=0;i<col.size();i++){fmpz_poly_shift_right(tmp.p,v[i].p,valuation);fmpz_poly_scalar_divexact_fmpz(a0.p,tmp.p,content);slong len=fmpz_poly_length(a0.p);if(len>256)throw std::runtime_error("packed exponent overflow");if(len)maxdegree=std::max(maxdegree,(unsigned)(len-1));unsigned nn=0;for(slong a=0;a<len;a++)if(!fmpz_is_zero(a0.p->coeffs+a))nn++;w64(col[i].row);w32(nn);for(slong a=0;a<len;a++)if(!fmpz_is_zero(a0.p->coeffs+a)){std::string ss=str(a0.p->coeffs+a);w32(a);w32(ss.size());out.write(ss.data(),ss.size());outputterms++;}}
  if(j)meta<<",";meta<<"{\"key\":"<<keys[j]<<",\"removed_k_power\":"<<valuation<<",\"integer_content\":\""<<str(content)<<"\"}";if(j%20==0)std::cout<<"UNIVARIATE_CURVE_COLUMN "<<j<<" outputterms "<<outputterms<<" seconds "<<seconds()<<std::endl;
 }
 out.close();if(!out)throw std::runtime_error("output");meta<<"],\"maximum_k_degree\":"<<maxdegree<<",\"input_terms\":"<<inputterms<<",\"output_terms\":"<<outputterms<<",\"seconds\":"<<seconds()<<"}\n";meta.close();std::cout<<"PASS_EXACT_UNIVARIATE_CURVE_SUBSTITUTION_ALL494_ROWS "<<n<<" maxdegree "<<maxdegree<<" outputterms "<<outputterms<<" seconds "<<seconds()<<std::endl;fmpz_clear(co);fmpz_clear(content);return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
