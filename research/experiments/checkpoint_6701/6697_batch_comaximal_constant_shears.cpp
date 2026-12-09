// Discover disjoint QQ column shears; every reported new entry is exactly a unit.
#define main old_unit_prefix_main_not_called
#include "6691_global_nine_known_AS_unit_prefix.cpp"
#undef main
#include <map>
#include <sstream>
struct Entry {uint32_t key;Pol original,unit,remainder;};
std::string pretty(const Pol&p){const char*names[3]={"k","tau","unused"};char*s=fmpz_mpoly_get_str_pretty(p.p,names,CTX);std::string out(s);flint_free(s);return out;}
int main(int argc,char**argv){try{
 if(argc!=5)return 2;auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);uint32_t limit=std::stoul(argv[4]);fmpz_mpoly_ctx_init(CTX,3,ORD_LEX);const char*names[3]={"k","tau","unused"};for(auto&text:SN){Pol p;if(fmpz_mpoly_set_str_pretty(p.p,text.c_str(),names,CTX))throw std::runtime_error("factor parse");SF.push_back(std::move(p));}
 std::ifstream input(argv[1],std::ios::binary);if(r32(input)!=0x4153344B)throw std::runtime_error("magic");r32(input);uint32_t ns=r32(input),nt=r32(input);fmpz_t integer,ca,cb;fmpz_init(integer);fmpz_init(ca);fmpz_init(cb);std::map<uint64_t,std::map<std::string,Entry>>byrow;std::unordered_set<uint32_t>usedkeys;std::unordered_set<uint64_t>usedrows;uint64_t seen=0,small=0,two=0;uint32_t found=0;bool complete=true;std::ofstream report(argv[2]);report<<"{\"status\":\"EXACT_DISJOINT_CONSTANT_QQ_COLUMN_SHEAR_CANDIDATES_ONLY_NOT_GLOBAL_NECESSITY\",\"candidates\":[";
 for(uint32_t j=0;j<ns+nt&&found<limit;j++){uint32_t key=r32(input),nr=r32(input);for(uint32_t rr=0;rr<nr&&found<limit;rr++){
  if(elapsed()>budget){complete=false;goto done;}uint64_t row=r64(input);uint32_t nn=r32(input);bool take=j<ns&&nn<=64&&!usedkeys.count(key)&&!usedrows.count(row);Pol p;
  for(uint32_t h=0;h<nn;h++){uint32_t ex=r32(input),nc=r32(input);if(take){std::string text(nc,0);input.read(text.data(),nc);if(!input||ex>>16||fmpz_set_str(integer,text.c_str(),10))throw std::runtime_error("coefficient");ulong e[3]={ex&255,(ex>>8)&255,0};fmpz_mpoly_set_coeff_fmpz_ui(p.p,integer,e,CTX);}else{input.seekg(nc,std::ios::cur);if(!input)throw std::runtime_error("short skipped coefficient");}}
  seen++;if(!take||!nz(p))continue;small++;Pol u,rem;fmpz_mpoly_term_content(u.p,p.p,CTX);rem=divexact(p,u);
  for(size_t i=2;i<SF.size();i++){while(!fmpz_mpoly_is_fmpz(rem.p,CTX)){Pol q;if(!fmpz_mpoly_divides(q.p,rem.p,SF[i].p,CTX))break;rem=std::move(q);u=mul(u,SF[i]);}}
  if(fmpz_mpoly_length(rem.p,CTX)!=2)continue;two++;if(!is_sunit(u))throw std::runtime_error("entry unit factorization");Pol restored=mul(u,rem);if(!fmpz_mpoly_equal(restored.p,p.p,CTX))throw std::runtime_error("entry identity");std::ostringstream sig;
  for(slong h=0;h<2;h++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,rem.p,h,CTX);sig<<e[0]<<","<<e[1]<<";";}
  auto&entries=byrow[row];auto it=entries.find(sig.str());
  if(it==entries.end()||usedkeys.count(it->second.key)){
   Entry e;e.key=key;e.original=std::move(p);e.unit=std::move(u);e.remainder=std::move(rem);if(it==entries.end())entries.emplace(sig.str(),std::move(e));else it->second=std::move(e);continue;
  }
  Entry&A=it->second;fmpz_mpoly_get_term_coeff_fmpz(ca,A.remainder.p,0,CTX);fmpz_mpoly_get_term_coeff_fmpz(cb,rem.p,0,CTX);Pol ra,rb,difference;fmpz_mpoly_scalar_mul_fmpz(ra.p,A.remainder.p,cb,CTX);fmpz_mpoly_scalar_mul_fmpz(rb.p,rem.p,ca,CTX);fmpz_mpoly_sub(difference.p,ra.p,rb.p,CTX);if(!nz(difference))continue;if(!is_sunit(difference))throw std::runtime_error("two-term cancellation not known unit");Pol alpha,beta;fmpz_mpoly_scalar_mul_fmpz(alpha.p,u.p,cb,CTX);fmpz_mpoly_scalar_mul_fmpz(beta.p,A.unit.p,ca,CTX);fmpz_mpoly_neg(beta.p,beta.p,CTX);Pol common=gcdp(alpha,beta);if(!is_sunit(common))throw std::runtime_error("multiplier gcd not explicit unit");alpha=divexact(alpha,common);beta=divexact(beta,common);
  if(!fmpz_mpoly_is_fmpz(alpha.p,CTX)||!fmpz_mpoly_is_fmpz(beta.p,CTX))continue;if(!is_sunit(alpha)||!is_sunit(beta))throw std::runtime_error("zero shear scalar");Pol aa=mul(alpha,A.original),bb=mul(beta,p),value;fmpz_mpoly_add(value.p,aa.p,bb.p,CTX);if(!is_sunit(value))throw std::runtime_error("new pivot not explicit unit");
  if(found)report<<",";report<<"{\"row\":"<<row<<",\"destination_key\":"<<A.key<<",\"other_key\":"<<key<<",\"alpha\":\""<<pretty(alpha)<<"\",\"beta\":\""<<pretty(beta)<<"\",\"original_destination_entry\":\""<<pretty(A.original)<<"\",\"original_other_entry\":\""<<pretty(p)<<"\",\"unit_new_entry\":\""<<pretty(value)<<"\",\"normalized_remainders\":[\""<<pretty(A.remainder)<<"\",\""<<pretty(rem)<<"\"],\"column_change_det_is_nonzero_QQ_constant\":true}";found++;usedkeys.insert(A.key);usedkeys.insert(key);usedrows.insert(row);
 }}
 done:report<<"],\"count\":"<<found<<",\"all_source_columns_scanned\":"<<((found<limit&&complete)?"true":"false")<<",\"coefficient_records_seen\":"<<seen<<",\"small_records_stripped\":"<<small<<",\"two_term_unknown_remainders\":"<<two<<",\"seconds\":"<<elapsed()<<"}\n";std::cout<<"EXACT_CONSTANT_SHEAR_CANDIDATES "<<found<<" records "<<seen<<" two_term "<<two<<" seconds "<<elapsed()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
