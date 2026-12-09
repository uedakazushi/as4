// Independent all-entry verification: multiply original THIRTEEN specialized factors
// without exporter's constant folding, primitive-factor extraction, content, or min logic.
#include <flint/fmpz_poly.h>
#include <flint/fmpq.h>
#include <array>
#include <vector>
#include <map>
#include <fstream>
#include <iostream>
#include <chrono>
#include <stdexcept>
#include "6761_gzip_streams.hpp"
struct Z{fmpz_t z;Z(){fmpz_init(z);}~Z(){fmpz_clear(z);}};
struct P{fmpz_poly_t p;P(){fmpz_poly_init(p);}P(const P&a){fmpz_poly_init(p);fmpz_poly_set(p,a.p);}P(P&&a)noexcept{fmpz_poly_init(p);fmpz_poly_swap(p,a.p);}P&operator=(P&&a)noexcept{fmpz_poly_swap(p,a.p);return *this;}~P(){fmpz_poly_clear(p);}};
struct Q{fmpq_t q;Q(){fmpq_init(q);}~Q(){fmpq_clear(q);}};
uint32_t r32(std::istream&f){uint32_t n;f.read((char*)&n,4);if(!f)throw std::runtime_error("short32");return n;}uint64_t r64(std::istream&f){uint64_t n;f.read((char*)&n,8);if(!f)throw std::runtime_error("short64");return n;}
std::string str(std::istream&f){auto n=r32(f);std::string s(n,0);f.read(s.data(),n);if(!f)throw std::runtime_error("shortstr");return s;}
P readout(std::istream&f){P p;Z z;auto n=r32(f);for(uint32_t i=0;i<n;i++){auto e=r32(f);auto s=str(f);if(e>=256||fmpz_set_str(z.z,s.c_str(),10))throw std::runtime_error("bad output coefficient");fmpz_poly_set_coeff_fmpz(p.p,e,z.z);}return p;}
struct AB{P a,b;AB(){fmpz_poly_one(a.p);fmpz_poly_one(b.p);}};
void factor(AB&v,const P&f,int64_t e){if(!e)return;if(e>4096||e< -4096)throw std::runtime_error("power bound");P power;fmpz_poly_pow(power.p,f.p,e<0?-e:e);auto dest=e<0?v.b.p:v.a.p;fmpz_poly_mul(dest,dest,power.p);}
int main(int argc,char**argv){try{if(argc!=5)return 2;auto start=std::chrono::steady_clock::now();auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};As4GzipInput old(argv[1]),out(argv[2]);std::ifstream metadata(argv[3]);if(r32(old)!=0x41533456||r32(old)!=13||r32(out)!=0x4153344B||r32(out)!=0)throw std::runtime_error("header");auto ns=r32(old),nt=r32(old);if(r32(out)!=ns||r32(out)!=nt)throw std::runtime_error("column count");uint32_t mns,mnt;metadata>>mns>>mnt;if(mns!=ns||mnt!=nt)throw std::runtime_error("metadata count");
 std::array<P,13>F;const long a[13]={3,0,-2,-4,16,2,4,-12,12,1,5,-5,23},b[13]={0,1,1,1,-3,0,0,8,16,0,0,0,0};for(size_t i=0;i<13;i++){fmpz_poly_set_coeff_si(F[i].p,0,a[i]);fmpz_poly_set_coeff_si(F[i].p,1,b[i]);}std::array<P,6>G;const long ga[6]={0,-2,-4,-16,-3,3},gb[6]={1,1,1,3,2,4};for(size_t i=0;i<6;i++){fmpz_poly_set_coeff_si(G[i].p,0,ga[i]);fmpz_poly_set_coeff_si(G[i].p,1,gb[i]);}Z z,c,pow3,nfactor,dfactor;fmpz_t three;fmpz_init_set_ui(three,3);uint64_t entries=0,zeros=0,negative=0,output_entries=0;
 for(uint32_t j=0;j<ns+nt;j++){auto key=r32(old),nr=r32(old);if(r32(out)!=key)throw std::runtime_error("actual key mismatch");auto onr=r32(out);uint32_t mk;std::string gamma;std::array<int64_t,6>h;metadata>>mk>>gamma;for(auto&e:h)metadata>>e;if(!metadata||mk!=key)throw std::runtime_error("metadata key");Q gam;if(fmpq_set_str(gam.q,gamma.c_str(),10))throw std::runtime_error("gamma");fmpq_canonicalise(gam.q);std::map<uint64_t,P>outputs;for(uint32_t u=0;u<onr;u++){auto w=r64(out);if(!outputs.emplace(w,readout(out)).second)throw std::runtime_error("duplicate output row");}output_entries+=onr;std::map<std::array<int64_t,13>,AB>cache;
  for(uint32_t u=0;u<nr;u++){auto word=r64(old);auto qs=str(old);Q q;if(fmpq_set_str(q.q,qs.c_str(),10))throw std::runtime_error("original QQ");fmpq_canonicalise(q.q);std::array<int64_t,13>e;old.read((char*)e.data(),104);if(!old)throw std::runtime_error("original factor powers");auto nn=r32(old);P n;
   // Direct evaluate each original monomial; separate from native factor folding.
   for(uint32_t t=0;t<nn;t++){auto ex=r32(old);auto text=str(old);if(ex>>16||fmpz_set_str(z.z,text.c_str(),10))throw std::runtime_error("original coefficient");fmpz_pow_ui(pow3.z,three,ex&255);fmpz_mul(z.z,z.z,pow3.z);fmpz_poly_get_coeff_fmpz(c.z,n.p,ex>>8);fmpz_add(c.z,c.z,z.z);fmpz_poly_set_coeff_fmpz(n.p,ex>>8,c.z);}
   auto it=cache.find(e);if(it==cache.end()){AB ab;for(size_t i=0;i<13;i++)factor(ab,F[i],e[i]);for(size_t i=0;i<6;i++)factor(ab,G[i],h[i]);it=cache.emplace(e,std::move(ab)).first;}
   fmpz_mul(nfactor.z,fmpq_numref(q.q),fmpq_numref(gam.q));fmpz_mul(dfactor.z,fmpq_denref(q.q),fmpq_denref(gam.q));P lhs,rhs;auto op=outputs.find(word);if(op!=outputs.end())fmpz_poly_set(lhs.p,op->second.p);else zeros++;
   fmpz_poly_mul(lhs.p,lhs.p,it->second.b.p);fmpz_poly_scalar_mul_fmpz(lhs.p,lhs.p,dfactor.z);fmpz_poly_mul(rhs.p,n.p,it->second.a.p);fmpz_poly_scalar_mul_fmpz(rhs.p,rhs.p,nfactor.z);if(!fmpz_poly_equal(lhs.p,rhs.p))throw std::runtime_error("original thirteen-factor integer identity fails key="+std::to_string(key)+" row="+std::to_string(word));
   if(j>=ns&&!negative&&op!=outputs.end()){P changed;fmpz_poly_set(changed.p,op->second.p);fmpz_poly_get_coeff_fmpz(c.z,changed.p,0);fmpz_add_ui(c.z,c.z,1);fmpz_poly_set_coeff_fmpz(changed.p,0,c.z);fmpz_poly_mul(changed.p,changed.p,it->second.b.p);fmpz_poly_scalar_mul_fmpz(changed.p,changed.p,dfactor.z);if(fmpz_poly_equal(changed.p,rhs.p))throw std::runtime_error("actual target-only +1 negative not rejected");negative++;}
   if(op!=outputs.end())outputs.erase(op);entries++;
  }if(!outputs.empty())throw std::runtime_error("invented output rows");if((j+1)%100==0)std::cout<<"INDEPENDENT_ORIGINAL13_ZZ_ALL_ENTRIES "<<j+1<<" entries "<<entries<<" seconds "<<sec()<<std::endl;
 }if(old.peek()!=std::char_traits<char>::eof()||out.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing/CRC");metadata>>std::ws;if(metadata.peek()!=std::char_traits<char>::eof()||!negative)throw std::runtime_error("metadata/negative");std::ofstream report(argv[4]);report<<"{\"status\":\"PASS_ALL_ACTUAL_ORIGINAL13_SPECIALIZED_COEFFICIENTS_ZZ_IDENTITIES_AND_TARGET_ONLY_NEGATIVE\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"all_original_entries\":"<<entries<<",\"all_exported_entries\":"<<output_entries<<",\"specialized_zero_entries\":"<<zeros<<",\"actual_target_only_coefficient_plus_one_rejected\":true,\"all_source_target_keys_and_word_rows_checked\":true,\"input_and_output_full_EOF_CRC_checked\":true,\"uses_exporter_constant_folding_or_primitive_extraction_logic\":false,\"seconds\":"<<sec()<<"}\n";std::cout<<"PASS_ALL_ACTUAL_ORIGINAL13_KAPPA3_ZZ_IDENTITIES "<<entries<<" seconds "<<sec()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
