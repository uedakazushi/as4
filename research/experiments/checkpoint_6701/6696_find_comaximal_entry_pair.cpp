// Exact two-entry column shear search. No coefficient-field inversion.
#define main old_unit_prefix_main_not_called
#include "6691_global_nine_known_AS_unit_prefix.cpp"
#undef main
#include <map>
#include <sstream>
struct Entry {uint32_t key;Pol original,unit,remainder;};
std::string pretty(const Pol&p){const char*names[3]={"k","tau","unused"};char*s=fmpz_mpoly_get_str_pretty(p.p,names,CTX);std::string out(s);flint_free(s);return out;}
int main(int argc,char**argv){try{
 if(argc!=4)return 2;auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);const char*names[3]={"k","tau","unused"};for(auto&text:SN){Pol p;if(fmpz_mpoly_set_str_pretty(p.p,text.c_str(),names,CTX))throw std::runtime_error("factor parse");SF.push_back(std::move(p));}
 std::ifstream input(argv[1],std::ios::binary);if(r32(input)!=0x4153344B)throw std::runtime_error("magic");r32(input);uint32_t ns=r32(input),nt=r32(input);fmpz_t integer,ca,cb;fmpz_init(integer);fmpz_init(ca);fmpz_init(cb);std::map<uint64_t,std::map<std::string,Entry>>byrow;uint64_t seen=0,small=0,two=0;bool found=false,complete=true;std::ofstream report(argv[2]);
 for(uint32_t j=0;j<ns+nt&&!found;j++){uint32_t key=r32(input),nr=r32(input);for(uint32_t rr=0;rr<nr&&!found;rr++){
  uint64_t row=r64(input);uint32_t nn=r32(input);bool take=j<ns&&nn<=64;Pol p;
  for(uint32_t h=0;h<nn;h++){uint32_t ex=r32(input),nc=r32(input);if(take){std::string text(nc,0);input.read(text.data(),nc);if(!input||ex>>16||fmpz_set_str(integer,text.c_str(),10))throw std::runtime_error("coefficient");ulong e[3]={ex&255,(ex>>8)&255,0};fmpz_mpoly_set_coeff_fmpz_ui(p.p,integer,e,CTX);}else{input.seekg(nc,std::ios::cur);if(!input)throw std::runtime_error("short skipped coefficient");}}
  seen++;if(!take||!nz(p))continue;small++;Pol u,rem;fmpz_mpoly_term_content(u.p,p.p,CTX);rem=divexact(p,u);
  for(size_t i=2;i<SF.size();i++){while(!fmpz_mpoly_is_fmpz(rem.p,CTX)){Pol q;if(!fmpz_mpoly_divides(q.p,rem.p,SF[i].p,CTX))break;rem=std::move(q);u=mul(u,SF[i]);}}
  if(fmpz_mpoly_length(rem.p,CTX)!=2)continue;two++;if(pretty(mul(u,rem))!=pretty(p)||!is_sunit(u))throw std::runtime_error("entry unit factorization");std::ostringstream sig;
  for(slong h=0;h<2;h++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,rem.p,h,CTX);sig<<e[0]<<","<<e[1]<<";";}
  auto&entries=byrow[row];auto it=entries.find(sig.str());
  if(it==entries.end()){Entry e;e.key=key;e.original=std::move(p);e.unit=std::move(u);e.remainder=std::move(rem);entries.emplace(sig.str(),std::move(e));}
  else{Entry&A=it->second;fmpz_mpoly_get_term_coeff_fmpz(ca,A.remainder.p,0,CTX);fmpz_mpoly_get_term_coeff_fmpz(cb,rem.p,0,CTX);Pol ra,rb,difference;fmpz_mpoly_scalar_mul_fmpz(ra.p,A.remainder.p,cb,CTX);fmpz_mpoly_scalar_mul_fmpz(rb.p,rem.p,ca,CTX);fmpz_mpoly_sub(difference.p,ra.p,rb.p,CTX);if(!nz(difference))continue;if(!is_sunit(difference))throw std::runtime_error("two-term cancellation not known unit");Pol alpha,beta;fmpz_mpoly_scalar_mul_fmpz(alpha.p,u.p,cb,CTX);fmpz_mpoly_scalar_mul_fmpz(beta.p,A.unit.p,ca,CTX);fmpz_mpoly_neg(beta.p,beta.p,CTX);if(!is_sunit(alpha)||!is_sunit(beta))throw std::runtime_error("shear multiplier not explicit unit");Pol aa=mul(alpha,A.original),bb=mul(beta,p),value;fmpz_mpoly_add(value.p,aa.p,bb.p,CTX);if(!is_sunit(value))throw std::runtime_error("new pivot not explicit unit");
   report<<"{\"status\":\"FOUND_EXACT_SUNIT_COLUMN_SHEAR_COMAXIMAL_PAIR_NOT_GLOBAL_NECESSITY\",\"source\":\""<<argv[1]<<"\",\"row\":"<<row<<",\"destination_key\":"<<A.key<<",\"other_key\":"<<key<<",\"alpha\":\""<<pretty(alpha)<<"\",\"beta\":\""<<pretty(beta)<<"\",\"original_destination_entry\":\""<<pretty(A.original)<<"\",\"original_other_entry\":\""<<pretty(p)<<"\",\"unit_new_entry\":\""<<pretty(value)<<"\",\"normalized_remainders\":[\""<<pretty(A.remainder)<<"\",\""<<pretty(rem)<<"\"],\"column_change_det_is_alpha_known_unit\":true,";found=true;
  }
  if(elapsed()>budget){complete=false;goto done;}
 }}
 done:
 if(!found)report<<"{\"status\":\"NO_COMAXIMAL_TWO_TERM_PAIR_FOUND_IN_BOUNDED_SCAN_NOT_NONEXISTENCE_PROOF\",";
 report<<"\"all_source_columns_scanned\":"<<((!found&&complete)?"true":"false")<<",\"coefficient_records_seen\":"<<seen<<",\"small_records_stripped\":"<<small<<",\"two_term_unknown_remainders\":"<<two<<",\"seconds\":"<<elapsed()<<"}\n";std::cout<<(found?"FOUND_EXACT_KNOWN_UNIT_SHEAR":"NO_PAIR_IN_BOUNDED_SCAN")<<" records "<<seen<<" two_term "<<two<<" seconds "<<elapsed()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
