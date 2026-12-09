#include "7235_fifteen_QQ_known_unit_row_span.hpp"
#include "7249_batch_hash_writer.hpp"
#include "7278_polynomial_source_shift_completion.hpp"
#include "7300_polynomial_division_source_completion.hpp"
#include <omp.h>
#include "6761_gzip_streams.hpp"
#include <set>
#include <filesystem>
using FCol=std::unordered_map<uint32_t,RatUnit>;
struct ExportScale{fmpq_t q;Powers e{};fmpz_t K,g;int sign=1;ExportScale(){fmpq_init(q);fmpq_one(q);fmpz_init(K);fmpz_one(K);fmpz_init(g);}~ExportScale(){fmpq_clear(q);fmpz_clear(K);fmpz_clear(g);}};
void export_scale(ExportScale&s,const FCol&c,const std::vector<uint64_t>&wordkeys){
 if(c.empty()){fmpz_one(s.g);return;}s.e=c.begin()->second.e;uint64_t first=std::numeric_limits<uint64_t>::max();const RatUnit*leading=nullptr;
 for(auto&[r,a]:c){for(size_t i=0;i<SF.size();i++)s.e[i]=std::min(s.e[i],a.e[i]);fmpz_lcm(s.K,s.K,fmpq_denref(a.q));if(wordkeys[r]<first){first=wordkeys[r];leading=&a;}}
 fmpz_t z;fmpz_init(z);for(auto&[r,a]:c){fmpz_divexact(z,s.K,fmpq_denref(a.q));fmpz_mul(z,z,fmpq_numref(a.q));fmpz_gcd(s.g,s.g,z);}s.sign=fmpq_sgn(leading->q);fmpz_set(z,s.K);if(s.sign<0)fmpz_neg(z,z);fmpq_set_fmpz_frac(s.q,z,s.g);for(auto&e:s.e)e=-e;fmpz_clear(z);
}
void write32(std::ostream&f,uint32_t x){f.write((char*)&x,4);}void write64(std::ostream&f,uint64_t x){f.write((char*)&x,8);}
void write_polynomial(std::ostream&f,const Pol&p){
 slong nn=fmpz_mpoly_length(p.p,CTX);write32(f,nn);fmpz_t z;fmpz_init(z);
 for(slong i=0;i<nn;i++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,p.p,i,CTX);if(e[0]>255||e[1]>255||e[2])throw std::runtime_error("exported numerator exponent overflow");fmpz_mpoly_get_term_coeff_fmpz(z,p.p,i,CTX);char*t=fmpz_get_str(nullptr,10,z);std::string text(t);flint_free(t);write32(f,e[0]|e[1]<<8);write32(f,text.size());f.write(text.data(),text.size());}fmpz_clear(z);
}
std::string qstring(const fmpq_t q){char*t=fmpq_get_str(nullptr,10,q);std::string s(t);flint_free(t);return s;}
bool independent_cleared_sum_is_zero(const std::vector<RatUnit>&terms){
 if(terms.empty())return true;Powers minimum=terms.front().e;fmpz_t K,z;fmpz_init(K);fmpz_one(K);fmpz_init(z);for(auto&a:terms)if(nonzero(a)){for(size_t i=0;i<SF.size();i++)minimum[i]=std::min(minimum[i],a.e[i]);fmpz_lcm(K,K,fmpq_denref(a.q));}Pol sum;
 for(auto&a:terms)if(nonzero(a)){Powers e;for(size_t i=0;i<SF.size();i++)e[i]=a.e[i]-minimum[i];Pol p=attach_nonnegative_powers(a.n,e);fmpz_divexact(z,K,fmpq_denref(a.q));fmpz_mul(z,z,fmpq_numref(a.q));fmpz_mpoly_scalar_mul_fmpz(p.p,p.p,z,CTX);fmpz_mpoly_add(sum.p,sum.p,p.p,CTX);}bool good=!nz(sum);fmpz_clear(K);fmpz_clear(z);return good;
}
int main(int argc,char**argv){try{
 if(argc<4){std::cerr<<"input outprefix seconds [prescribed_or_dash] [compact-only]\n";return 2;}auto start=std::chrono::steady_clock::now();auto elapsed=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};initialize_known_unit_context();if(argc>8&&std::string(argv[8])!="-")throw std::runtime_error("batch trace forbids extra row projection");double budget=std::stod(argv[3]);bool prescribed=argc>4&&std::string(argv[4])!="-",raw_export=!(argc>5&&std::string(argv[5])=="compact-only");
 if(raw_export)throw std::runtime_error("batch requires compact-only output");As4GzipInput input(argv[1]);uint32_t magic=r32(input);if(magic!=0x41533456)throw std::runtime_error("batch requires compactAS4V15 input");uint32_t format=r32(input);if(magic==0x41533456&&format!=15)throw std::runtime_error("requires fifteen-unit compact state");uint32_t ns=r32(input),nt=r32(input);std::vector<std::unique_ptr<FCol>>cols;std::vector<uint32_t>keys;std::unordered_map<uint32_t,uint32_t>sourcepos;std::vector<uint64_t>wordkeys;std::unordered_map<uint64_t,uint32_t>rowid;std::vector<std::unordered_set<uint32_t>>rows;fmpz_t integer;fmpz_init(integer);
 for(uint32_t j=0;j<ns+nt;j++){
  keys.push_back(r32(input));if(j<ns)sourcepos[keys.back()]=j;auto col=std::make_unique<FCol>();uint32_t count=r32(input);
  for(uint32_t i=0;i<count;i++){
   uint64_t word=r64(input);uint32_t r;if(rowid.count(word))r=rowid.at(word);else{r=wordkeys.size();rowid[word]=r;wordkeys.push_back(word);rows.emplace_back();}RatUnit a;
   if(magic==0x41533455||magic==0x41533456){uint32_t nc=r32(input);std::string q(nc,0);input.read(q.data(),nc);if(!input||fmpq_set_str(a.q,q.c_str(),10))throw std::runtime_error("factorized QQ scalar");fmpq_canonicalise(a.q);input.read((char*)a.e.data(),(magic==0x41533455?9:format)*sizeof(int64_t));if(!input)throw std::runtime_error("factorized unit powers");}
   uint32_t nn=r32(input);for(uint32_t h=0;h<nn;h++){uint32_t ex=r32(input),nc=r32(input);std::string text(nc,0);input.read(text.data(),nc);if(!input||ex>>16||fmpz_set_str(integer,text.c_str(),10))throw std::runtime_error("input integer coefficient");ulong e[3]={ex&255,(ex>>8)&255,0};fmpz_mpoly_set_coeff_fmpz_ui(a.n.p,integer,e,CTX);}
   if(magic==0x4153344B||magic==0x41533455||(magic==0x41533456&&format<15))normalize(a);if(nonzero(a)){col->emplace(r,std::move(a));rows[r].insert(j);}
  }
  cols.push_back(std::move(col));if((j+1)%250==0)std::cout<<"FACTORIZED_SOURCE_LOADED "<<j+1<<" / "<<ns+nt<<" seconds "<<elapsed()<<std::endl;
 }
 if(input.peek()!=std::char_traits<char>::eof())throw std::runtime_error("extra input data");
 std::string operator_prefix=argv[2];std::vector<std::string>operator_lines;std::vector<bool>completion_snapshot;uint64_t batch_ZZ_checks=0,batch_target_negatives=0;
 {std::ofstream keyfile(operator_prefix+"_original_keys.txt");keyfile<<ns<<" "<<nt<<"\n";std::set<uint32_t>seen;for(auto key:keys){if(!seen.insert(key).second)throw std::runtime_error("duplicate actual parent key");keyfile<<key<<"\n";}if(!keyfile)throw std::runtime_error("keymanifestwrite");}
 auto save_column=[&](const std::string&path,uint32_t key,const FCol&c){StreamWriter f(path);f.u32(0x41533456);f.u32(15);f.u32(1);f.u32(0);f.u32(key);f.u32(c.size());std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[r,a]:c)order.emplace_back(wordkeys[r],r);std::sort(order.begin(),order.end());for(auto[w,r]:order)f.item(w,c.at(r));return f.close();};
double load_seconds=elapsed();std::cout<<"LOADED_FACTORIZED_KNOWN_UNIT_MATRIX "<<ns<<" targets "<<nt<<" rows "<<rows.size()<<" seconds "<<load_seconds<<std::endl;

 // Optional exact augmented row projections, before any column operations.
 if(argc>8&&std::string(argv[8])!="-"){std::ifstream rp(argv[8]);size_t count;rp>>count;if(!rp)throw std::runtime_error("row projection header");std::set<uint32_t>projected;
  for(size_t id=0;id<count;id++){size_t support;uint64_t dropword;rp>>support>>dropword;if(!rp||support<2||!rowid.count(dropword))throw std::runtime_error("row projection support/drop");uint32_t dr=rowid.at(dropword);if(projected.count(dr))throw std::runtime_error("row already projected");std::vector<std::pair<uint32_t,RatUnit>>weights;std::set<uint32_t>distinct{dr};
   for(size_t h=1;h<support;h++){uint64_t word;std::string qq,num;rp>>word>>qq>>num;RatUnit rho;if(!rp||!rowid.count(word)||fmpq_set_str(rho.q,qq.c_str(),10))throw std::runtime_error("row projection keep/QQ");fmpq_canonicalise(rho.q);rho.n=parse_polynomial(num.c_str());for(auto&e:rho.e)rp>>e;normalize(rho);uint32_t rr=rowid.at(word);if(!rp||projected.count(rr)||!distinct.insert(rr).second)throw std::runtime_error("row reconstruction order or duplicate");weights.emplace_back(rr,std::move(rho));}
   bool negative=false,negative_nonzero=false;uint32_t negative_key=0;size_t checks=0;
   for(uint32_t j=0;j<cols.size();j++){const auto&c=*cols[j];RatUnit lhs;auto at=c.find(dr);if(at!=c.end())lhs=at->second;RatUnit rhs;std::vector<RatUnit>terms{lhs};for(auto&[rr,rho]:weights){auto v=c.find(rr);if(v==c.end())continue;RatUnit term=multiply(rho,v->second);rhs=add_or_subtract(rhs,term,false);terms.push_back(negate(term));}if(!same_canonical(lhs,rhs)||!independent_cleared_sum_is_zero(terms))throw std::runtime_error("actual augmented row reconstruction ZZ failed");checks++;if(j>=ns&&nonzero(lhs)&&!negative){terms.push_back(rational_constant("1"));if(independent_cleared_sum_is_zero(terms))throw std::runtime_error("actual target row plusone accepted");negative=true;negative_nonzero=true;negative_key=keys[j];}}
   if(!negative){if(!nt||independent_cleared_sum_is_zero({rational_constant("1")}))throw std::runtime_error("zero actual target coordinate plusone not rejected");negative=true;negative_key=keys[ns];}
   for(auto&c:cols)c->erase(dr);rows[dr].clear();projected.insert(dr);std::ofstream proof(std::string(argv[2])+"_row_projection_"+std::to_string(id)+"_applied.json");proof<<"{\"status\":\"PASS_INITIAL_LITERAL_AUGMENTED_ROW_PROJECTION_ALL_SOURCE_TARGET_ZZ_AND_NEGATIVE\",\"before_completed_pivots\":0,\"literal_file\":\""<<argv[8]<<"\",\"literal_relation_index\":"<<id<<",\"deleted_row\":"<<dropword<<",\"support\":"<<support<<",\"all_augmented_columns_independent_ZZ_checked\":"<<checks<<",\"actual_target_coordinate_plus_one_rejected\":true,\"changed_target_coordinate_was_nonzero\":"<<(negative_nonzero?"true":"false")<<",\"negative_target_key\":"<<negative_key<<",\"no_unknown_inverse\":true,\"seconds\":"<<elapsed()<<"}\n";
   std::cout<<"INITIAL_ROW_PROJECTION_ZZ_CERTIFIED drop "<<dropword<<" support "<<support<<" all_columns "<<checks<<" seconds "<<elapsed()<<std::endl;
  }std::string extra;if(rp>>extra)throw std::runtime_error("extra row projection input");
 }
 bool unitizer_pending=false;uint32_t unitizer_pc=0,unitizer_pr=0;size_t completion_count=0,current_pivot_count=0;
 auto apply_unitizer_file=[&](const std::string&file){
  
  std::ifstream weights(file);uint32_t count,n,monomial;uint64_t word;weights>>count>>word>>monomial>>n;if(!weights||count!=1||!rowid.count(word))throw std::runtime_error("unitizer expects exactly one actual word-row witness");
  struct Weight{uint32_t key,j;RatUnit alpha;};std::set<uint32_t>unique_weight_keys;std::vector<Weight>ws;FCol combined;uint64_t largest=0;
  for(uint32_t i=0;i<n;i++){
   Weight w;std::string qq,num;weights>>w.key>>qq;for(auto&e:w.alpha.e)weights>>e;weights>>num;w.alpha.n=parse_polynomial(num.c_str());
   if(!weights||fmpq_set_str(w.alpha.q,qq.c_str(),10)||!nonzero(w.alpha)||!sourcepos.count(w.key))throw std::runtime_error("invalid known-unit source coefficient");fmpq_canonicalise(w.alpha.q);if(!unique_weight_keys.insert(w.key).second)throw std::runtime_error("duplicate original source weight must be aggregated");w.j=sourcepos.at(w.key);if(!cols[w.j]||cols[w.j]->empty())throw std::runtime_error("unitizer source disappeared");
   uint64_t mass=0;for(auto&[r,a]:*cols[w.j]){mass+=fmpz_mpoly_length(a.n.p,CTX);RatUnit term=multiply(w.alpha,a);auto it=combined.find(r);if(it==combined.end()){if(nonzero(term))combined.emplace(r,std::move(term));}else{RatUnit sum=add_or_subtract(it->second,term,false);if(nonzero(sum))it->second=std::move(sum);else combined.erase(it);}}
   if(known_unit(w.alpha)&&mass>=largest){largest=mass;unitizer_pc=w.j;}ws.push_back(std::move(w));
  }
  std::string extra;if(weights>>extra)throw std::runtime_error("extra unitizer weight data");unitizer_pr=rowid.at(word);Pol wanted;fmpz_t one;fmpz_init(one);fmpz_one(one);ulong ex[3]={monomial&255,monomial>>8,0};fmpz_mpoly_set_coeff_fmpz_ui(wanted.p,one,ex,CTX);fmpz_clear(one);
  if(!combined.count(unitizer_pr)||!same_canonical(combined.at(unitizer_pr),from_polynomial(wanted))||!known_unit(combined.at(unitizer_pr)))throw std::runtime_error("actual source combination does not make claimed known unit");
  std::set<uint32_t>unionrows;for(auto&w:ws)for(auto&[r,a]:*cols[w.j])unionrows.insert(r);for(auto&[r,a]:combined)unionrows.insert(r);
  for(uint32_t r:unionrows){std::vector<RatUnit>identity;if(combined.count(r))identity.push_back(combined.at(r));for(auto&w:ws){auto it=cols[w.j]->find(r);if(it!=cols[w.j]->end()){identity.push_back(negate(multiply(w.alpha,it->second)));}}if(!independent_cleared_sum_is_zero(identity))throw std::runtime_error("unitizer actual full column integer identity fails");}
  bool negative=false;for(auto&[r,a]:combined)if(r!=unitizer_pr){std::vector<RatUnit>identity{a,rational_constant("1")};for(auto&w:ws){auto it=cols[w.j]->find(r);if(it!=cols[w.j]->end())identity.push_back(negate(multiply(w.alpha,it->second)));}if(independent_cleared_sum_is_zero(identity))throw std::runtime_error("unitizer nonpivot plusone not rejected");negative=true;break;}if(!negative)throw std::runtime_error("unitizer needs actual nonpivot row for negative control");
  bool determinant_unit=false;for(auto&w:ws)if(w.j==unitizer_pc){if(determinant_unit)throw std::runtime_error("duplicate destination weight");determinant_unit=known_unit(w.alpha);}if(!determinant_unit)throw std::runtime_error("replacement determinant not known unit");
  if(unitizer_pending)throw std::runtime_error("batch requires completion immediately followed by same pivot");save_column(operator_prefix+"_op_"+std::to_string(current_pivot_count)+"_original_destination.bin.gz",keys[unitizer_pc],*cols[unitizer_pc]);if(completion_snapshot.size()<=current_pivot_count)completion_snapshot.resize(current_pivot_count+1,false);completion_snapshot[current_pivot_count]=true;
  for(auto&[r,a]:*cols[unitizer_pc])rows[r].erase(unitizer_pc);for(auto&[r,a]:combined)rows[r].insert(unitizer_pc);cols[unitizer_pc]=std::make_unique<FCol>(std::move(combined));unitizer_pending=true;
  std::ofstream witness(std::string(argv[2])+"_unitizer_"+std::to_string(completion_count)+"_applied.json");witness<<"{\"before_completed_pivots\":"<<current_pivot_count<<",\"completion_event_index\":"<<completion_count<<",\"status\":\"PASS_ACTUAL_SOURCE_COLUMN_KNOWN_UNIT_DETERMINANT_COMPLETION\",\"weight_file\":\""<<file<<"\",\"word_row\":"<<word<<",\"source_weights\":"<<n<<",\"destination_key\":"<<keys[unitizer_pc]<<",\"all_column_rows_independent_ZZ_verified\":"<<unionrows.size()<<",\"actual_nonpivot_plus_one_rejected\":true,\"source_span_preserved_by_known_unit_determinant\":true,\"targets_unchanged_before_pivot\":true,\"seconds\":"<<elapsed()<<"}\n";
  std::cout<<"APPLIED_EXACT_SOURCE_COLUMN_UNITIZER weights "<<n<<" destination "<<keys[unitizer_pc]<<" row "<<word<<" all_word_rows_ZZ_checked "<<unionrows.size()<<" seconds "<<elapsed()<<std::endl;
  completion_count++;
 };if(argc>6&&std::string(argv[6])!="-")apply_unitizer_file(argv[6]);
 std::ifstream sequence;uint32_t expected=0;if(prescribed){sequence.open(argv[4]);uint32_t ignored;sequence>>ignored>>expected;if(!sequence)throw std::runtime_error("prescribed pivot header");}std::vector<std::pair<uint32_t,uint64_t>>pivots;std::string stop="TIME_LIMIT_PARTIAL_VALID_PREFIX";
 size_t initial_global_terms=0;for(auto&c:cols)if(c)for(auto&[r,a]:*c)initial_global_terms+=fmpz_mpoly_length(a.n.p,CTX);
 bool automatic_completion=argc>7&&std::string(argv[7])=="auto";
 auto try_auto_unitizer=[&]()->bool{
  auto search_start=elapsed();std::vector<std::vector<RowEntry>>pools(rows.size());std::vector<uint64_t>cm(cols.size(),0),rm(rows.size(),0);
  for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,a]:*cols[j]){
   size_t nn=fmpz_mpoly_length(a.n.p,CTX);cm[j]+=nn;rm[r]+=nn;if(j>=ns||nn>128)continue;if(known_unit(a))throw std::runtime_error("auto completion invoked with existing unit pivot");
   auto&pool=pools[r];bool duplicate=false;for(auto&b:pool)if(fmpz_mpoly_equal(a.n.p,b.value.n.p,CTX)){duplicate=true;break;}if(duplicate)continue;
   if(pool.size()>=64&&std::make_pair(nn,keys[j])>=std::make_pair(size_t(fmpz_mpoly_length(pool.back().value.n.p,CTX)),pool.back().key))continue;
   RowEntry entry;entry.key=keys[j];entry.value=a;pool.push_back(std::move(entry));std::sort(pool.begin(),pool.end(),[](const RowEntry&a,const RowEntry&b){return std::make_pair(fmpz_mpoly_length(a.value.n.p,CTX),a.key)<std::make_pair(fmpz_mpoly_length(b.value.n.p,CTX),b.key);});if(pool.size()>64)pool.pop_back();
  }
  std::vector<std::tuple<int64_t,size_t,uint64_t,uint64_t,uint32_t>>order;
  for(uint32_t r=0;r<pools.size();r++)if(pools[r].size()>1){auto monos=numerator_monomials(pools[r]);if(monos.size()<=512)order.emplace_back(int64_t(monos.size())-int64_t(pools[r].size()),monos.size(),rm[r],wordkeys[r],r);}
  std::sort(order.begin(),order.end());bool found=false;RowMonomialWitness best_witness;std::vector<RowEntry>best_entries;uint32_t best_row=0;std::tuple<uint64_t,size_t,uint64_t,size_t,uint64_t>best_rank;size_t best_samples=0,tried=0,candidates=0;
  for(auto&item:order){
   if(elapsed()>=budget||elapsed()-search_start>45){if(!found)stop="TIME_LIMIT_DURING_AUTO_UNITIZER_SEARCH";break;}
   uint32_t r=std::get<4>(item);auto&wentries=pools[r];auto w=exact_row_monomial_span(wentries);tried++;if(!w.found){std::vector<RowEntry>small(wentries.begin(),wentries.begin()+std::min<size_t>(32,wentries.size()));auto shifted=bounded_polynomial_source_shift(small);if(shifted.found){wentries=std::move(small);w=std::move(shifted);}}if(!w.found){std::vector<std::tuple<slong,uint32_t>>choices;for(auto j:rows[r])if(j<ns&&cols[j]&&cols[j]->count(r)){auto nn=fmpz_mpoly_length(cols[j]->at(r).n.p,CTX);if(nn<=4096)choices.emplace_back(nn,j);}std::sort(choices.begin(),choices.end());std::vector<RowEntry>large,used;for(auto[nn,j]:choices){bool same=false;for(auto&e:large)if(fmpz_mpoly_equal(e.value.n.p,cols[j]->at(r).n.p,CTX)){same=true;break;}if(!same){large.push_back(RowEntry{keys[j],cols[j]->at(r)});if(large.size()>=16)break;}}auto divided=bounded_polynomial_division_completion(wentries,large,used);if(divided.found){wentries=std::move(used);w=std::move(divided);std::cout<<"POLYNOMIAL_DIVISION_UNITIZER_FOUND row "<<wordkeys[r]<<" source_weights "<<w.nonzero_weights<<" seconds "<<elapsed()<<std::endl;}}if(!w.found)continue;
   FCol combined;uint32_t dest=0;uint64_t largest=0;
   for(size_t i=0;i<wentries.size();i++)if(nonzero(w.source_weights[i])){
    uint32_t j=sourcepos.at(wentries[i].key);if(known_unit(w.source_weights[i])&&cm[j]>=largest){largest=cm[j];dest=j;}
    for(auto&[rr,a]:*cols[j]){RatUnit term=multiply(w.source_weights[i],a);auto it=combined.find(rr);if(it==combined.end()){if(nonzero(term))combined.emplace(rr,std::move(term));}else{RatUnit sum=add_or_subtract(it->second,term,false);if(nonzero(sum))it->second=std::move(sum);else combined.erase(it);}}
   }
   if(!combined.count(r)||!known_unit(combined.at(r)))throw std::runtime_error("candidate did not produce actual known unit");
   uint64_t combined_mass=0;for(auto&[rr,a]:combined)combined_mass+=fmpz_mpoly_length(a.n.p,CTX);uint64_t row_mass=rm[r]-fmpz_mpoly_length(cols[dest]->at(r).n.p,CTX)+1;uint64_t cost=(combined_mass-1)*(row_mass-1);size_t target_terms=0;
   for(uint32_t t=ns;t<cols.size();t++){
    FCol trial=*cols[t];auto hit=trial.find(r);if(hit!=trial.end()){RatUnit mult=divide_by_known_unit(hit->second,combined.at(r));for(auto&[rr,a]:combined){RatUnit term=multiply(mult,a);auto it=trial.find(rr);if(it==trial.end()){if(nonzero(term))trial.emplace(rr,negate(term));}else{RatUnit next=add_or_subtract(it->second,term,true);if(nonzero(next))it->second=std::move(next);else trial.erase(it);}}if(trial.count(r))throw std::runtime_error("unitizer target lookahead row failed cancellation");}
    for(auto&[rr,a]:trial)target_terms+=fmpz_mpoly_length(a.n.p,CTX);
   }
   int64_t estimated_sources=0;for(uint32_t j=0;j<ns;j++)estimated_sources+=cm[j];estimated_sources-=cm[dest];std::map<Powers,std::vector<uint32_t>>byunit;for(uint32_t j=0;j<ns;j++)if(j!=dest&&cols[j]&&cols[j]->count(r))byunit[cols[j]->at(r).e].push_back(j);std::vector<std::vector<uint32_t>>classes;for(auto&[e,list]:byunit)classes.push_back(list);std::sort(classes.begin(),classes.end(),[](const auto&a,const auto&b){return a.size()>b.size();});size_t sample_count=0;
   for(auto group:classes){if(sample_count>=6)break;std::sort(group.begin(),group.end(),[&](auto a,auto b){return std::make_pair(cm[a],a)<std::make_pair(cm[b],b);});uint64_t class_mass=0;for(auto j:group)class_mass+=cm[j];uint32_t j=group[group.size()/2];FCol trial=*cols[j];auto mult=divide_by_known_unit(trial.at(r),combined.at(r));for(auto&[rr,a]:combined){auto term=multiply(mult,a);auto it=trial.find(rr);if(it==trial.end()){if(nonzero(term))trial.emplace(rr,negate(term));}else{auto next=add_or_subtract(it->second,term,true);if(nonzero(next))it->second=std::move(next);else trial.erase(it);}}if(trial.count(r))throw std::runtime_error("sampledsourcepivotrownotcancelled");uint64_t after=0;for(auto&[rr,a]:trial)after+=fmpz_mpoly_length(a.n.p,CTX);estimated_sources+=int64_t((__int128(int64_t(after)-int64_t(cm[j]))*class_mass)/cm[j]);sample_count++;}
   uint64_t estimated_global=uint64_t(std::max<int64_t>(0,estimated_sources))+target_terms;auto rank=std::make_tuple(estimated_global,target_terms,cost,w.nonzero_weights,wordkeys[r]);if(!found||rank<best_rank){found=true;best_rank=rank;best_samples=sample_count;best_row=r;best_entries=wentries;best_witness=std::move(w);}candidates++;if(candidates>=4)break;
  }
  {std::ofstream d(std::string(argv[2])+"_division_search_diagnostics.json");d<<"{\"rows_tested\":"<<division_rows<<",\"full_small_pool_nonunit_gcd_rows\":"<<division_pool_common_nonunit<<",\"successive_integer_polynomial_divisions\":"<<division_trials<<",\"known_unit_remainders_found\":"<<division_hits<<",\"small_divisors_per_row_limit\":4,\"distinct_numerator_candidates_per_row_limit\":16,\"candidate_numerator_term_limit\":4096,\"no_unknown_factor_inverted\":true,\"no_exhaustion_claim\":true}\n";}
  if(!found){std::cout<<"AUTO_UNITIZER_NOT_FOUND_IN_BOUNDED_POOLS rows_tried "<<tried<<" seconds "<<elapsed()<<std::endl;return false;}
  std::string name=std::string(argv[2])+"_auto_unitizer_"+std::to_string(completion_count);std::ofstream weights(name+"_weights.txt");weights<<1<<"\n"<<wordkeys[best_row]<<" "<<best_witness.monomial<<" "<<best_witness.nonzero_weights<<"\n";
  for(size_t i=0;i<best_entries.size();i++)if(nonzero(best_witness.source_weights[i])){weights<<best_entries[i].key<<" "<<unit_qq_string(best_witness.source_weights[i]);for(auto e:best_witness.source_weights[i].e)weights<<" "<<e;std::string num=numerator_string(best_witness.source_weights[i]);num.erase(std::remove_if(num.begin(),num.end(),[](unsigned char c){return std::isspace(c);}),num.end());weights<<" "<<num<<"\n";}weights.close();if(!weights)throw std::runtime_error("auto unitizer weight output failure");
  std::ofstream row_witness(name+"_row_witness.json");row_witness<<"{\"before_completed_pivots\":"<<current_pivot_count<<",\"candidates_scored\":"<<candidates<<",\"QQ_rows_tried\":"<<tried<<",\"target_terms_if_pivoted\":"<<std::get<1>(best_rank)<<",\"estimated_global_numerator_terms_if_pivoted\":"<<std::get<0>(best_rank)<<",\"source_classes_sampled\":"<<best_samples<<",\"estimated_fill_cost\":"<<std::get<2>(best_rank)<<",\"witness\":"<<polynomial_completion_witness_json(wordkeys[best_row],best_entries,best_witness)<<"}\n";
  apply_unitizer_file(name+"_weights.txt");return true;
 };

 std::map<size_t,std::vector<std::string>>literal_events;if(argc>9&&std::string(argv[9])!="-"){if(!prescribed)throw std::runtime_error("literal completion events require prescribed pivot file");std::ifstream ev(argv[9]);size_t n;ev>>n;if(!ev)throw std::runtime_error("event manifest header");for(size_t i=0;i<n;i++){size_t step;std::string path;ev>>step>>path;if(!ev||step>=expected)throw std::runtime_error("event manifest step");literal_events[step].push_back(path);}std::string extra;if(ev>>extra)throw std::runtime_error("extra event manifest");}
 size_t max_pivots=argc>10?std::stoull(argv[10]):std::numeric_limits<size_t>::max();
 while(elapsed()<budget||unitizer_pending){
  current_pivot_count=pivots.size();if(pivots.size()>=max_pivots){stop="PIVOT_COUNT_LIMIT_PARTIAL_VALID_PREFIX";break;}auto event=literal_events.find(pivots.size());if(event!=literal_events.end()){for(auto&file:event->second)apply_unitizer_file(file);literal_events.erase(event);}size_t global_terms=0;for(auto&c:cols)if(c)for(auto&[r,a]:*c)global_terms+=fmpz_mpoly_length(a.n.p,CTX);if(pivots.size()%5==0)std::cout<<"GLOBAL_SAVED_NUMERATOR_TERMS "<<global_terms<<" completed_pivots "<<pivots.size()<<" completion_events "<<completion_count<<" seconds "<<elapsed()<<std::endl;if(!prescribed&&!unitizer_pending&&global_terms>initial_global_terms+initial_global_terms/10){stop="GLOBAL_NUMERATOR_SIZE_LIMIT_PARTIAL_VALID_PREFIX";break;}
  if(prescribed&&pivots.size()==expected){stop="PRESCRIBED_PREFIX_COMPLETE";break;}uint32_t pc=0,pr=0;bool found=false;
  if(unitizer_pending&&!prescribed){pc=unitizer_pc;pr=unitizer_pr;found=true;unitizer_pending=false;}else if(prescribed){uint32_t key;uint64_t word;sequence>>key>>word;if(!sequence||!sourcepos.count(key)||!rowid.count(word))throw std::runtime_error("prescribed pivot index");pc=sourcepos.at(key);pr=rowid.at(word);found=true;if(unitizer_pending){if(pc!=unitizer_pc||pr!=unitizer_pr)throw std::runtime_error("literal completion/prescribed pivot mismatch");unitizer_pending=false;}}
  else{
   std::vector<uint64_t>cw(cols.size(),0),rw(rows.size(),0);for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,a]:*cols[j]){uint64_t w=fmpz_mpoly_length(a.n.p,CTX);cw[j]+=w;rw[r]+=w;}
   using Candidate=std::tuple<uint64_t,size_t,uint32_t,uint64_t,uint32_t,uint32_t>;
   std::vector<Candidate> shortlist;
   for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())for(auto&[r,a]:*cols[j])if(known_unit(a))shortlist.emplace_back((cw[j]-1)*(rw[r]-1),cols[j]->size(),keys[j],wordkeys[r],j,r);
   std::sort(shortlist.begin(),shortlist.end());
   if(!shortlist.empty()){
    uint64_t minimum_cost=std::get<0>(shortlist.front());std::tuple<size_t,slong,uint64_t,uint32_t,uint64_t> best;
    size_t tried=0;
    for(auto&candidate:shortlist){
     auto[cost,nrows,key,word,j,r]=candidate;if(tried>=8 || (minimum_cost&&cost>2*minimum_cost))break;
     size_t trial_terms=0;slong trial_degree=0;RatUnit p=cols[j]->at(r);
     for(uint32_t t=ns;t<cols.size();t++){
      FCol trial=*cols[t];auto at=trial.find(r);
      if(at!=trial.end()){
       RatUnit mult=divide_by_known_unit(at->second,p);
       for(auto&[rr,value]:*cols[j]){
        RatUnit term=multiply(mult,value);auto it=trial.find(rr);
        if(it==trial.end()){if(nonzero(term))trial.emplace(rr,negate(term));}
        else{RatUnit next=add_or_subtract(it->second,term,true);if(nonzero(next))it->second=std::move(next);else trial.erase(it);}
       }
       if(trial.count(r))throw std::runtime_error("lookahead failed row cancellation");
      }
      for(auto&[rr,a]:trial){trial_terms+=fmpz_mpoly_length(a.n.p,CTX);trial_degree=std::max(trial_degree,fmpz_mpoly_total_degree_si(a.n.p,CTX));}
     }
     tried++;auto rank=std::make_tuple(trial_terms,trial_degree,cost,key,word);
     if(!found||rank<best){best=rank;found=true;pc=j;pr=r;}
    }
    std::cout<<"TARGET_LOOKAHEAD selected_key "<<keys[pc]<<" row "<<wordkeys[pr]<<" candidates "<<tried<<" target_terms "<<std::get<0>(best)<<" degree "<<std::get<1>(best)<<" cost "<<std::get<2>(best)<<" minimum_cost "<<minimum_cost<<" seconds "<<elapsed()<<std::endl;
   }
  }
  if(!found){if(automatic_completion&&try_auto_unitizer())continue;if(stop=="TIME_LIMIT_DURING_AUTO_UNITIZER_SEARCH")break;stop=automatic_completion?"NO_QQ_MONOMIAL_UNITIZER_IN_BOUNDED_POOLS":"NO_MORE_KNOWN_UNIT_PIVOTS";break;}if(!cols[pc]||!cols[pc]->count(pr)||!known_unit(cols[pc]->at(pr)))throw std::runtime_error("pivot is not explicit known unit");FCol&pivot=*cols[pc];RatUnit p=pivot.at(pr);
  std::string opbase=operator_prefix+"_op_"+std::to_string(pivots.size());auto cp_sha=save_column(opbase+"_pivot.bin.gz",keys[pc],pivot);bool had_completion=pivots.size()<completion_snapshot.size()&&completion_snapshot[pivots.size()];
  {StreamWriter lm(opbase+"_multipliers.bin.gz");lm.u32(0x41533456);lm.u32(15);lm.u32(0);lm.u32(cols.size()-1);for(uint32_t j=0;j<cols.size();j++)if(j!=pc){lm.u32(keys[j]);bool hit=cols[j]&&cols[j]->count(pr);lm.u32(hit?1:0);if(hit)lm.item(wordkeys[pr],divide_by_known_unit(cols[j]->at(pr),p));}lm.close();}
  std::string opline=std::to_string(keys[pc])+" "+std::to_string(wordkeys[pr])+" "+opbase+"_pivot.bin.gz "+opbase+"_multipliers.bin.gz "+(had_completion?opbase+"_original_destination.bin.gz":"-");
  auto affected=std::vector<uint32_t>(rows[pr].begin(),rows[pr].end());
  std::vector<std::vector<uint32_t>>added(affected.size()),removed(affected.size());std::vector<std::string>errors(affected.size());std::vector<uint64_t>cell_checks(affected.size(),0),target_negatives(affected.size(),0);
  uint64_t before_shortcuts=filter_nondivision_shortcuts,before_attempts=filter_exact_division_attempts,total_shortcuts=0,total_attempts=0;
#pragma omp parallel num_threads(4) reduction(+:total_shortcuts,total_attempts)
  {
   uint64_t local_shortcuts=filter_nondivision_shortcuts,local_attempts=filter_exact_division_attempts;
#pragma omp for schedule(dynamic,1)
   for(size_t index=0;index<affected.size();index++){
    uint32_t j=affected[index];if(j==pc)continue;
    try{
     FCol&c=*cols[j];RatUnit multiplier=divide_by_known_unit(c.at(pr),p);FCol old_target;if(j>=ns)old_target=c;
     for(auto&[r,value]:pivot){RatUnit term=multiply(multiplier,value);auto it=c.find(r);RatUnit old=it==c.end()?RatUnit():it->second;RatUnit next=add_or_subtract(old,term,true);if(!cleared_zero({next,negate(old),term}))throw std::runtime_error("actual batchGaussianZZfailed");cell_checks[index]++;if(it==c.end()){if(nonzero(next)){c.emplace(r,std::move(next));added[index].push_back(r);}}else if(nonzero(next))it->second=std::move(next);else{c.erase(it);removed[index].push_back(r);}}
     if(c.count(pr))throw std::runtime_error("parallel exact pivot row failed to cancel");if(j>=ns){uint32_t rr=c.empty()?pr:c.begin()->first;RatUnit bad=c.count(rr)?c.at(rr):rational_constant("0");fmpz_mpoly_add_ui(bad.n.p,bad.n.p,1,CTX);std::vector<RatUnit>negative{bad};if(old_target.count(rr))negative.push_back(negate(old_target.at(rr)));if(pivot.count(rr))negative.push_back(multiply(multiplier,pivot.at(rr)));if(cleared_zero(negative))throw std::runtime_error("actual targetcoordinate+1accepted");target_negatives[index]++;}
    }catch(const std::exception&e){errors[index]=e.what();}
   }
   total_shortcuts+=filter_nondivision_shortcuts-local_shortcuts;total_attempts+=filter_exact_division_attempts-local_attempts;
  }
  filter_nondivision_shortcuts=before_shortcuts+total_shortcuts;filter_exact_division_attempts=before_attempts+total_attempts;
  for(size_t index=0;index<affected.size();index++){
   if(!errors[index].empty())throw std::runtime_error(errors[index]);uint32_t j=affected[index];batch_ZZ_checks+=cell_checks[index];batch_target_negatives+=target_negatives[index];
   for(uint32_t r:added[index])rows[r].insert(j);for(uint32_t r:removed[index])rows[r].erase(j);
  }
  operator_lines.push_back(opline);for(auto&[r,a]:pivot)rows[r].erase(pc);pivots.emplace_back(keys[pc],wordkeys[pr]);cols[pc].reset();bool targets_zero=true;for(uint32_t t=ns;t<cols.size();t++)targets_zero=targets_zero&&cols[t]->empty();if(targets_zero){stop="ALL_TARGETS_ZERO_EXACT_RESIDUAL";break;}
  if(pivots.size()%10==0||(prescribed&&expected<=10)){
   size_t terms=0;slong degree=0;int64_t power=0;std::cout<<"FACTORIZED_EXACT_PIVOTS "<<pivots.size()<<" target_rows";
   for(uint32_t j=ns;j<cols.size();j++){std::cout<<" "<<cols[j]->size();for(auto&[r,a]:*cols[j]){terms+=fmpz_mpoly_length(a.n.p,CTX);degree=std::max(degree,fmpz_mpoly_total_degree_si(a.n.p,CTX));for(auto e:a.e)power=std::max(power,std::abs(e));}}
   std::cout<<" unknown_numerator_terms "<<terms<<" degree "<<degree<<" max_abs_unit_power "<<power<<" seconds "<<elapsed()<<std::endl;
   if(terms>2000000||degree>160||power>512){stop="SIZE_LIMIT_PARTIAL_VALID_PREFIX";break;}
  }
  if(elapsed()>=budget)stop="TIME_LIMIT_PARTIAL_VALID_PREFIX";
 }
 if(unitizer_pending)throw std::runtime_error("incomplete completion cannot be exported as batch prefix");if(prescribed&&pivots.size()!=expected)throw std::runtime_error("prescribed factorized prefix incomplete");if(pivots.empty()){if(completion_count)throw std::runtime_error("zero pivots with completion");std::ofstream none(std::string(argv[2])+"_no_transformation_report.json");none<<"{\"status\":\"NO_TRANSFORMATION_BOUNDED_SEARCH_ONLY_NO_MATRIX_EXPORT\",\"unit_pivots\":0,\"completion_events\":0,\"input_full_CRC_read\":true,\"matrix_export_written\":false,\"stop\":\""<<stop<<"\",\"no_membership_or_exhaustion_claim\":true,\"seconds\":"<<elapsed()<<"}\n";std::cout<<"NO_TRANSFORMATION_MATRIX_EXPORT_SKIPPED "<<stop<<" seconds "<<elapsed()<<std::endl;return 0;}double arithmetic_seconds=elapsed()-load_seconds;std::vector<uint32_t>active;std::set<uint64_t>remainingrows;
 for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())active.push_back(j);uint32_t active_sources=active.size();for(uint32_t j=ns;j<cols.size();j++)active.push_back(j);std::string prefix=argv[2];

 {std::ofstream ops(operator_prefix+"_operators.txt");ops<<operator_lines.size()<<"\n";for(auto&line:operator_lines)ops<<line<<"\n";if(!ops)throw std::runtime_error("operatortracewrite");}
 // Save the exact operator trace BEFORE expensive serialization. This is not a valid matrix checkpoint until export succeeds.
 {std::ofstream pv(prefix+"_pivots.txt");pv<<0<<" "<<pivots.size()<<"\n";for(auto[key,word]:pivots)pv<<key<<" "<<word<<"\n";if(!pv)throw std::runtime_error("pre-export pivot trace failed");}
 {std::ofstream pre(prefix+"_pre_export_arithmetic_checkpoint.json");pre<<"{\"status\":\"EXACT_ARITHMETIC_PREFIX_OPERATORS_SAVED_MATRIX_EXPORT_PENDING_NOT_A_VALID_RESUME_BINARY\",\"input\":\""<<argv[1]<<"\",\"completed_unit_pivots\":"<<pivots.size()<<",\"completion_events\":"<<completion_count<<",\"active_sources\":"<<active_sources<<",\"only_uniform_R15_membership_conclusions_authorized\":true,\"seconds_before_export\":"<<elapsed()<<"}\n";if(!pre)throw std::runtime_error("pre-export arithmetic report failed");}
 std::cout<<"EXACT_PREFIX_OPERATORS_SAVED_BEFORE_EXPORT pivots "<<pivots.size()<<" completions "<<completion_count<<" active_sources "<<active_sources<<" seconds "<<elapsed()<<std::endl;
 std::string final_compact=prefix+"_factorized.bin.gz",temporary_compact=final_compact+".incomplete";if(std::filesystem::exists(final_compact))throw std::runtime_error("output prefix already has a completed matrix; choose a fresh prefix");
 BatchHashWriter compact(temporary_compact,6);compact.u32(0x41533456);compact.u32(15);compact.u32(active_sources);compact.u32(nt);
 std::ofstream raw;if(raw_export){raw.open(prefix+"_residual.bin",std::ios::binary);write32(raw,0x4153344B);write32(raw,0);write32(raw,active_sources);write32(raw,nt);}std::vector<std::string>target_scales;std::vector<size_t>target_rows;std::vector<std::string>final_target_statistics;
 for(uint32_t j:active){FCol&c=*cols[j];std::vector<std::pair<uint64_t,uint32_t>>order;for(auto&[r,a]:c)order.emplace_back(wordkeys[r],r);std::sort(order.begin(),order.end());ExportScale scale;if(j>=ns)export_scale(scale,c,wordkeys);compact.u32(keys[j]);compact.u32(c.size());if(raw_export){write32(raw,keys[j]);write32(raw,c.size());}
  for(auto[word,r]:order){remainingrows.insert(word);const RatUnit&a=c.at(r);compact.item(word,a);
   if(raw_export){write64(raw,word);Powers e{};for(size_t i=0;i<SF.size();i++)e[i]=a.e[i]+scale.e[i];Pol p=attach_nonnegative_powers(a.n,e);fmpz_t z;fmpz_init(z);fmpz_divexact(z,scale.K,fmpq_denref(a.q));fmpz_mul(z,z,fmpq_numref(a.q));fmpz_divexact(z,z,scale.g);if(scale.sign<0)fmpz_neg(z,z);fmpz_mpoly_scalar_mul_fmpz(p.p,p.p,z,CTX);write_polynomial(raw,p);fmpz_clear(z);}
  }
  if(j>=ns){std::string s="{\"key\":"+std::to_string(keys[j])+",\"QQscalar\":\""+qstring(scale.q)+"\",\"factor_powers\":[";for(size_t i=0;i<SF.size();i++)s+=(i?",":"")+std::to_string(scale.e[i]);s+="]}";target_scales.push_back(s);target_rows.push_back(c.size());size_t terms=0;slong degree=0;int64_t maxpower=0;for(auto&[rr,a]:c){terms+=fmpz_mpoly_length(a.n.p,CTX);degree=std::max(degree,fmpz_mpoly_total_degree_si(a.n.p,CTX));for(auto e:a.e)maxpower=std::max(maxpower,std::abs(e));}std::string stat="{\"key\":"+std::to_string(keys[j])+",\"rows\":"+std::to_string(c.size())+",\"unknown_numerator_terms\":"+std::to_string(terms)+",\"unknown_total_degree\":"+std::to_string(degree)+",\"max_abs_unit_power\":"+std::to_string(maxpower)+"}";final_target_statistics.push_back(stat);}
 }
 auto output_raw_sha256=compact.close();std::filesystem::rename(temporary_compact,final_compact);if(raw_export){raw.close();if(!raw)throw std::runtime_error("ordinary output failure");}std::ofstream pv(prefix+"_pivots.txt");pv<<0<<" "<<pivots.size()<<"\n";for(auto[key,word]:pivots)pv<<key<<" "<<word<<"\n";
 bool all_zero=std::all_of(target_rows.begin(),target_rows.end(),[](size_t x){return x==0;});std::ofstream report(prefix+"_report.json");report<<"{\"output_raw_sha256\":\""<<output_raw_sha256<<"\",\"output_raw_bytes\":"<<compact.bytes<<",\"compact_gzip_level\":6,\"batch_all_actual_Gaussian_ZZ_identities\":"<<batch_ZZ_checks<<",\"actual_target_coordinate_plus_one_negatives\":"<<batch_target_negatives<<",\"single_pass_inverse_operator_trace_complete\":true,\"status\":\"PASS_EXACT_FIFTEEN_KNOWN_UNIT_COMPLETION_PREFIX_ONLY_NOT_GLOBAL_NECESSITY\",\"initial_sources\":"<<ns<<",\"targets\":"<<nt<<",\"unit_pivots\":"<<pivots.size()<<",\"residual_sources\":"<<active_sources<<",\"residual_rows\":"<<remainingrows.size()<<",\"stop\":\""<<stop<<"\",\"all_targets_zero\":"<<(all_zero?"true":"false")<<",\"compact_entries_preserve_exact_unscaled_Gaussian_values\":true,\"ordinary_export_first_word_leading_positive\":true,\"ordinary_export_written\":"<<(raw_export?"true":"false")<<",\"completion_events\":"<<completion_count<<",\"unit_factors\":[";
 for(size_t i=0;i<SN.size();i++)report<<(i?",":"")<<"\""<<SN[i]<<"\"";report<<"],\"target_unit_scales\":[";for(size_t i=0;i<target_scales.size();i++)report<<(i?",":"")<<target_scales[i];report<<"],\"final_target_statistics\":[";for(size_t i=0;i<final_target_statistics.size();i++)report<<(i?",":"")<<final_target_statistics[i];report<<"],\"load_seconds\":"<<load_seconds<<",\"arithmetic_seconds\":"<<arithmetic_seconds<<",\"seconds\":"<<elapsed()<<"}\n";
 std::cout<<"EXACT_UNIT_FILTER_COUNTS nondivision_shortcuts "<<filter_nondivision_shortcuts<<" exact_division_attempts "<<filter_exact_division_attempts<<std::endl;std::cout<<"PASS_EXACT_FIFTEEN_KNOWN_UNIT_COMPLETION_PREFIX_ONLY_NOT_GLOBAL_NECESSITY pivots "<<pivots.size()<<" residual_sources "<<active_sources<<" rows "<<remainingrows.size()<<" all_targets_zero "<<all_zero<<" stop "<<stop<<" seconds "<<elapsed()<<std::endl;return 0;
 }catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
