#include "6725_exact_row_monomial_span.hpp"
struct Pool{bool source_unit=false;uint64_t entries=0,terms=0;std::vector<RowEntry> values;std::vector<uint32_t> monomials;};
int main(int argc,char**argv){try{
 if(argc!=5)return 2;auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};double budget=std::stod(argv[3]);size_t limit=std::stoul(argv[4]);initialize_known_unit_context();std::ifstream f(argv[1],std::ios::binary);if(r32(f)!=0x41533455)throw std::runtime_error("need compact factorized input");r32(f);uint32_t ns=r32(f),nt=r32(f);std::map<uint64_t,Pool>rows;std::map<uint32_t,uint64_t>column_weights;fmpz_t z;fmpz_init(z);
 for(uint32_t j=0;j<ns+nt;j++){
  uint32_t key=r32(f),nr=r32(f);
  for(uint32_t rr=0;rr<nr;rr++){
   uint64_t word=r64(f);uint32_t nq=r32(f);std::string qq(nq,0);f.read(qq.data(),nq);Powers ex;f.read((char*)ex.data(),9*sizeof(int64_t));uint32_t nn=r32(f);auto&r=rows[word];if(j<ns){r.entries++;r.terms+=nn;column_weights[key]+=nn;}
   bool take=j<ns&&!r.source_unit&&nn<=64;
   if(take&&r.values.size()>=limit){slong worst=0;for(auto&a:r.values)worst=std::max(worst,fmpz_mpoly_length(a.value.n.p,CTX));if(nn>=worst&&nn!=1)take=false;}
   RowEntry a;a.key=key;
   for(uint32_t h=0;h<nn;h++){uint32_t e=r32(f),nc=r32(f);if(take){std::string text(nc,0);f.read(text.data(),nc);if(!f||e>>16||fmpz_set_str(z,text.c_str(),10))throw std::runtime_error("compact numerator");ulong ep[3]={e&255,e>>8,0};fmpz_mpoly_set_coeff_fmpz_ui(a.value.n.p,z,ep,CTX);}else f.seekg(nc,std::ios::cur);}
   if(!f)throw std::runtime_error("short compact input");if(!take)continue;if(fmpq_set_str(a.value.q,qq.c_str(),10))throw std::runtime_error("compact QQ");fmpq_canonicalise(a.value.q);a.value.e=ex;
   if(known_unit(a.value)){r.source_unit=true;r.values.clear();continue;}bool duplicate=false;for(auto&b:r.values)if(fmpz_mpoly_equal(a.value.n.p,b.value.n.p,CTX)){duplicate=true;break;}if(duplicate)continue;
   r.values.push_back(std::move(a));std::sort(r.values.begin(),r.values.end(),[](const RowEntry&a,const RowEntry&b){return std::make_pair(fmpz_mpoly_length(a.value.n.p,CTX),a.key)<std::make_pair(fmpz_mpoly_length(b.value.n.p,CTX),b.key);});if(r.values.size()>limit)r.values.pop_back();
  }
  if((j+1)%250==0)std::cout<<"QQ_ROW_POOL_LOADED "<<j+1<<" / "<<ns+nt<<" seconds "<<elapsed()<<std::endl;
 }
 if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("extra compact input");double load=elapsed();size_t already_unit=0;std::vector<uint64_t>order;
 for(auto&[word,r]:rows){if(r.source_unit){already_unit++;continue;}if(r.values.size()<2)continue;r.monomials=numerator_monomials(r.values);order.push_back(word);}
 std::sort(order.begin(),order.end(),[&](uint64_t a,uint64_t b){auto&A=rows.at(a);auto&B=rows.at(b);return std::make_tuple(int64_t(A.monomials.size())-int64_t(A.values.size()),A.monomials.size(),A.terms,a)<std::make_tuple(int64_t(B.monomials.size())-int64_t(B.values.size()),B.monomials.size(),B.terms,b);});
 std::cout<<"QQ_ROW_MONOMIAL_SPAN_SEARCH rows "<<rows.size()<<" already_unit "<<already_unit<<" eligible_rows "<<order.size()<<" pool_limit "<<limit<<" load_seconds "<<load<<std::endl;
 std::ofstream out(argv[2]);out<<"{\"status\":\"EXACT_QQ_ROW_MONOMIAL_UNITIZATION_SCAN_ONLY_NOT_GLOBAL_NECESSITY\",\"candidates\":[";size_t tried=0,found=0;bool complete=true;
 for(uint64_t word:order){if(elapsed()>budget){complete=false;break;}auto&r=rows.at(word);if(r.monomials.size()>512)continue;auto w=exact_row_monomial_span(r.values);tried++;
  if(w.found){if(found)out<<",";out<<row_witness_json(word,r.values,w);found++;std::cout<<"FOUND_EXACT_QQ_ROW_MONOMIAL_UNITIZATION row "<<word<<" weights "<<w.nonzero_weights<<" monomial "<<w.monomial<<" seconds "<<elapsed()<<std::endl;if(found>=4)break;}
  if(tried%10==0)std::cout<<"QQ_ROW_MONOMIAL_ROWS_TRIED "<<tried<<" seconds "<<elapsed()<<std::endl;
 }
 out<<"],\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"all_word_rows\":"<<rows.size()<<",\"rows_already_have_source_unit\":"<<already_unit<<",\"eligible_rows\":"<<order.size()<<",\"pool_limit\":"<<limit<<",\"rows_tried\":"<<tried<<",\"candidates_found\":"<<found<<",\"all_eligible_rows_tested\":"<<((complete&&tried==order.size())?"true":"false")<<",\"load_seconds\":"<<load<<",\"seconds\":"<<elapsed()<<"}\n";
 std::cout<<"QQ_ROW_UNITIZATION_SCAN_COMPLETE tried "<<tried<<" found "<<found<<" seconds "<<elapsed()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
