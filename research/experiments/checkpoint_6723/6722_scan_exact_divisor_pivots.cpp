#include "6709_factorized_known_unit_arithmetic.hpp"
#include <map>
struct RowContent{Pol gcd,best;uint32_t best_key=0;slong degree=std::numeric_limits<slong>::max();slong terms=std::numeric_limits<slong>::max();bool started=false,has_source=false;uint64_t entries=0;};
std::string pretty(const Pol&p){const char*names[3]={"k","tau","unused"};char*s=fmpz_mpoly_get_str_pretty(p.p,names,CTX);std::string r(s);flint_free(s);return r;}
int main(int argc,char**argv){try{
 if(argc!=3)return 2;auto start=std::chrono::steady_clock::now();auto seconds=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};initialize_known_unit_context();std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x41533455)throw std::runtime_error("need compact factorized input");r32(f);uint32_t ns=r32(f),nt=r32(f);std::map<uint64_t,RowContent>rows;fmpz_t z;fmpz_init(z);uint64_t coefficients=0;
 for(uint32_t j=0;j<ns+nt;j++){
  uint32_t key=r32(f),nr=r32(f);
  for(uint32_t rr=0;rr<nr;rr++){
   uint64_t word=r64(f);uint32_t qlen=r32(f);f.seekg(qlen+9*sizeof(int64_t),std::ios::cur);uint32_t nn=r32(f);auto&r=rows[word];r.entries++;bool take=!r.started||!one(r.gcd);Pol p;
   for(uint32_t h=0;h<nn;h++){uint32_t ex=r32(f),nc=r32(f);if(take){std::string text(nc,0);f.read(text.data(),nc);if(!f||ex>>16||fmpz_set_str(z,text.c_str(),10))throw std::runtime_error("compact coefficient");ulong e[3]={ex&255,(ex>>8)&255,0};fmpz_mpoly_set_coeff_fmpz_ui(p.p,z,e,CTX);}else f.seekg(nc,std::ios::cur);}
   coefficients++;if(!f)throw std::runtime_error("short compact input");if(!take)continue;if(!nz(p))throw std::runtime_error("zero compact entry");
   if(!r.started){r.gcd=p;r.started=true;}else r.gcd=gcdp(r.gcd,p);
   if(j<ns){slong degree=fmpz_mpoly_total_degree_si(p.p,CTX);if(!r.has_source||std::make_tuple(degree,nn,key)<std::make_tuple(r.degree,r.terms,r.best_key)){r.best=p;r.best_key=key;r.degree=degree;r.terms=nn;r.has_source=true;}}
  }
  if((j+1)%250==0)std::cout<<"EXACT_DIVISOR_ROW_SCAN "<<j+1<<" / "<<ns+nt<<" seconds "<<seconds()<<std::endl;
 }
 if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("extra compact data");uint32_t common=0,eligible=0;std::ofstream out(argv[2]);out<<"{\"status\":\"EXACT_COMMON_UNKNOWN_ROW_CONTENT_SCAN_ONLY_NOT_MEMBERSHIP_OR_GLOBAL_NECESSITY\",\"candidates\":[";
 for(auto&[word,r]:rows)if(!one(r.gcd)){common++;if(r.has_source&&fmpz_mpoly_equal(r.best.p,r.gcd.p,CTX)){if(eligible++)out<<",";out<<"{\"source_key\":"<<r.best_key<<",\"word_row\":"<<word<<",\"unknown_numerator\":\""<<pretty(r.gcd)<<"\",\"all_source_and_target_row_entries_checked\":"<<r.entries<<",\"unknown_degree\":"<<r.degree<<",\"unknown_terms\":"<<r.terms<<",\"exact_polynomial_division_of_every_numerator_possible\":true}";}}
 out<<"],\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"all_word_rows\":"<<rows.size()<<",\"coefficient_records\":"<<coefficients<<",\"rows_with_common_nonunit_unknown_content\":"<<common<<",\"eligible_exact_divisor_pivots\":"<<eligible<<",\"seconds\":"<<seconds()<<"}\n";std::cout<<"EXACT_ROW_COMMON_CONTENT_SCAN_COMPLETE rows "<<rows.size()<<" nonunit_content "<<common<<" eligible_exact_divisor_pivots "<<eligible<<" seconds "<<seconds()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
