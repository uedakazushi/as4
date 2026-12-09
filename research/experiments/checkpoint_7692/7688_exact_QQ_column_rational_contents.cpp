#include "7191_fifteen_unit_stream_IO.hpp"
#include "7346_strict_hashed_gzip_input.hpp"
#include <flint/fmpz_poly.h>
#include <iostream>
#include <fstream>
struct AuditZ{fmpz_t z;AuditZ(){fmpz_init(z);}~AuditZ(){fmpz_clear(z);}};
struct AuditPoly{fmpz_poly_t p;AuditZ den;AuditPoly(){fmpz_poly_init(p);}~AuditPoly(){fmpz_poly_clear(p);}};
void read_integer(std::istream&in,fmpz_t z){auto s=text32(in);if(fmpz_set_str(z,s.c_str(),10))throw std::runtime_error("integer");}
void write_integer(std::ostream&out,const fmpz_t z){char*s=fmpz_get_str(nullptr,10,z);out<<'"'<<s<<'"';flint_free(s);}
int main(int argc,char**argv){try{
 if(argc!=4)return 2;As4StrictGzipInput gz(argv[1]);DigestInput in(gz);if(r32(in)!=0x41533455||r32(in)!=5||r64(in)!=5)throw std::runtime_error("QQ matrix v5");auto m=r32(in),ns=r32(in),nt=r32(in);for(size_t i=0;i<m;i++)r64(in);for(size_t i=0;i<12;i++)r64(in);std::ofstream out(argv[2]);out<<"{\"status\":\"EXACT_QQ_RATIONAL_COLUMN_CONTENTS_NO_MEMBERSHIP_CLAIM\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"columns\":[";slong largestbefore=0,largestafter=0;
 for(size_t j=0;j<ns+nt;j++){auto key=r32(in);std::array<int64_t,6>scales;in.read((char*)scales.data(),48);if(!in)throw std::runtime_error("scales");std::vector<std::unique_ptr<AuditPoly>>v;AuditZ G,D,z,q,zz,coprime;fmpz_one(D.z);slong before=0;
  for(size_t row=0;row<m;row++){auto a=std::make_unique<AuditPoly>();read_integer(in,a->den.z);if(fmpz_sgn(a->den.z)<=0)throw std::runtime_error("denominator");fmpz_lcm(D.z,D.z,a->den.z);auto n=r32(in);for(size_t k=0;k<n;k++){read_integer(in,z.z);fmpz_gcd(G.z,G.z,z.z);before=std::max(before,slong(fmpz_bits(z.z)));fmpz_poly_set_coeff_fmpz(a->p,k,z.z);}before=std::max(before,slong(fmpz_bits(a->den.z)));v.push_back(std::move(a));}
  slong after=0;if(fmpz_is_zero(G.z)){fmpz_one(G.z);fmpz_one(D.z);}fmpz_gcd(coprime.z,G.z,D.z);if(!fmpz_is_one(coprime.z))throw std::runtime_error("canonical global rational content");for(auto&a:v){fmpz_divexact(q.z,D.z,a->den.z);for(slong k=0;k<fmpz_poly_length(a->p);k++){fmpz_mul(zz.z,q.z,a->p->coeffs+k);if(!fmpz_divisible(zz.z,G.z))throw std::runtime_error("global primitive content");fmpz_divexact(zz.z,zz.z,G.z);after=std::max(after,slong(fmpz_bits(zz.z)));}}
  largestbefore=std::max(largestbefore,before);largestafter=std::max(largestafter,after);if(j)out<<",";out<<"{\"key\":"<<key<<",\"rational_content_numerator\":";write_integer(out,G.z);out<<",\"rational_content_denominator\":";write_integer(out,D.z);out<<",\"original_max_bits\":"<<before<<",\"primitive_max_bits\":"<<after<<"}";if((j+1)%100==0)std::cout<<"QQ_COLUMN_CONTENT "<<j+1<<std::endl;
 }
 if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("QQ EOFCRC");auto sha=in.finish();if(sha!=argv[3])throw std::runtime_error("QQ_RAW_SHA");out<<"],\"maximum_original_coefficient_bits\":"<<largestbefore<<",\"maximum_primitive_coefficient_bits\":"<<largestafter<<",\"matrix_raw_sha256\":\""<<sha<<"\",\"scope\":\"Each column rational content is gcd(all canonical polynomial numerator coefficients)/lcm(all positive polynomial denominators); its inverse is only a nonzero rational constant. No polynomial numerator is inverted, and no target membership is asserted.\"}\n";std::cout<<"QQ_RATIONAL_CONTENT_COMPLETE "<<largestbefore<<" "<<largestafter<<std::endl;return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
