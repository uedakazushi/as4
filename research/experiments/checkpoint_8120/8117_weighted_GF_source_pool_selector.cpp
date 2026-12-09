#include "8117_two_point_S21_evaluation_helpers.hpp"
#include "7967_complete_source_image_virtual_input.hpp"
struct Source{uint32_t key;uint64_t nn,raw,units;std::array<std::map<uint64_t,uint64_t>,2>v;};
struct Basis{uint64_t p;std::vector<std::vector<uint64_t>>v;std::vector<size_t>pivots;explicit Basis(uint64_t q):p(q){}bool add(std::vector<uint64_t>x){for(size_t i=0;i<v.size();i++){auto mu=x[pivots[i]];if(mu)for(size_t j=pivots[i];j<x.size();j++)x[j]=(x[j]+p-mu*v[i][j]%p)%p;}size_t k=0;while(k<x.size()&&!x[k])k++;if(k==x.size())return false;auto inv=pw(x[k],p-2,p);for(auto&a:x)a=a*inv%p;v.push_back(std::move(x));pivots.push_back(k);return true;}};
int main(int argc,char**argv){try{
 if(argc!=5)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();size_t extra=std::stoul(argv[4]);if(extra>128)throw std::runtime_error("bounded redundant pool source count");
 for(size_t q=0;q<2;q++)for(size_t f=0;f<21;f++){sfv[q][f]=eval(SF[f],q);if(!sfv[q][f])throw std::runtime_error("bad known unit diagnostic point");}
 // Physical input only. Every source and target is read and hashed before selection.
 PhysicalActualInput input(argv[1]);if(input.version!=21)throw std::runtime_error("canonical S21 required");
 As4ImageDigest canonical;canonical.u32(0x41533456);canonical.u32(21);canonical.u32(input.ns);canonical.u32(input.nt);
 std::vector<Source>cols;std::set<uint64_t>words;std::set<uint32_t>keys;uint64_t cells=0,totalNN=0;
 for(size_t j=0;j<input.ns+input.nt;j++){
  uint32_t key;auto c=input.read(key,cells);if(!keys.insert(key).second)throw std::runtime_error("duplicate source/target key");auto before=canonical.bytes();canonical.col(key,c);Source s{key,0,canonical.bytes()-before,0,{}};
  for(auto&[w,a]:c){words.insert(w);s.nn+=fmpz_mpoly_length(a.n.p,CTX);s.units+=known_unit(a);for(size_t q=0;q<2;q++)s.v[q][w]=value(a,q);}
  totalNN+=s.nn;cols.push_back(std::move(s));rusage u{};getrusage(RUSAGE_SELF,&u);
  if(u.ru_maxrss>768*1024||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>300)throw std::runtime_error("bounded GF source pool scan 300sec 768MiB");
  if((j+1)%100==0)std::cout<<"SOURCE_POOL_GF_SCAN "<<j+1<<std::endl;
 }
 if(input.finish()!=argv[3]||canonical.finish()!=argv[3]||canonical.bytes()!=input.digest->bytes())throw std::runtime_error("whole actual canonical input RAW and SHA");
 std::vector<uint64_t>ws(words.begin(),words.end());auto vec=[&](const Source&s,size_t q){std::vector<uint64_t>x;for(auto w:ws){auto it=s.v[q].find(w);x.push_back(it==s.v[q].end()?0:it->second);}return x;};
 std::vector<size_t>order;for(size_t i=0;i<input.ns;i++)if(cols[i].nn)order.push_back(i);
 std::sort(order.begin(),order.end(),[&](size_t a,size_t b){return std::tie(cols[a].raw,cols[a].nn,cols[a].key)<std::tie(cols[b].raw,cols[b].nn,cols[b].key);});
 std::set<uint32_t>selected;std::array<size_t,2>rank{},aug{};std::array<std::vector<uint32_t>,2>basiskeys;
 for(size_t q=0;q<2;q++){
  Basis b(prime[q]);for(auto i:order)if(b.add(vec(cols[i],q))){selected.insert(cols[i].key);basiskeys[q].push_back(cols[i].key);}rank[q]=b.v.size();
  for(size_t i=input.ns;i<cols.size();i++)b.add(vec(cols[i],q));aug[q]=b.v.size();
 }
 size_t added=0;for(auto i:order)if(added<extra&&!selected.count(cols[i].key)){selected.insert(cols[i].key);added++;}
 size_t knownadded=0;for(auto i:order)if(cols[i].units&&knownadded<32){selected.insert(cols[i].key);knownadded++;}
 size_t zeroadded=0;for(size_t i=0;i<input.ns;i++)if(!cols[i].nn&&zeroadded<4){selected.insert(cols[i].key);zeroadded++;}
 std::vector<uint32_t>chosen;uint64_t poolNN=0,poolRAW=16,poolunit=0;for(size_t i=0;i<cols.size();i++){
  if(i>=input.ns||selected.count(cols[i].key)){poolNN+=cols[i].nn;poolRAW+=cols[i].raw;if(i<input.ns){chosen.push_back(cols[i].key);poolunit+=cols[i].units;}}
 }
 if(chosen.empty())throw std::runtime_error("nonempty actual source subset required");
 std::string prefix=argv[2];std::ostringstream literal(std::ios::binary);auto u32=[&](uint32_t x){literal.write((char*)&x,4);};auto str=[&](const std::string&s){u32(s.size());literal.write(s.data(),s.size());};
 u32(0x41533453);u32(35);u32(21);str(argv[3]);u32(input.ns);u32(input.nt);u32(chosen.size());for(auto x:chosen)u32(x);u32(UINT32_MAX);str("candidate_source_subset_all_parent_rows_and_targets_retained");
 auto bytes=literal.str();std::ofstream spec(prefix+"_sourcelist.bin",std::ios::binary);spec.write(bytes.data(),bytes.size());spec.close();As4ImageDigest digest;digest.write(bytes.data(),bytes.size());auto listsha=digest.finish();
 std::ofstream out(prefix+".json");out<<"{\"status\":\"CANDIDATE_WEIGHTED_TWO_GF_SOURCE_SUBSET_ONLY_NO_CHAR0_RANK_OR_FULL_MODULE_EQUIVALENCE\",\"input_raw_sha256\":\""<<argv[3]<<"\",\"sources\":"<<input.ns<<",\"targets\":"<<input.nt<<",\"all_rows_retained\":"<<ws.size()<<",\"all_actual_input_cells\":"<<cells<<",\"all_input_NN\":"<<totalNN<<",\"selected_sources\":"<<chosen.size()<<",\"selected_source_known_unit_cells\":"<<poolunit<<",\"predicted_pool_NN_including_all_targets\":"<<poolNN<<",\"predicted_pool_RAW_bytes_including_all_targets\":"<<poolRAW<<",\"GF_source_ranks\":["<<rank[0]<<","<<rank[1]<<"],\"GF_target_augmented_ranks\":["<<aug[0]<<","<<aug[1]<<"],\"same_weighted_basis_at_both_points\":"<<(basiskeys[0]==basiskeys[1]?"true":"false")<<",\"redundant_low_byte_sources_added\":"<<added<<",\"zero_auxiliary_sources_added\":"<<zeroadded<<",\"source_list_file\":\""<<prefix<<"_sourcelist.bin\",\"source_list_raw_sha256\":\""<<listsha<<"\",\"selected_source_keys\":[";
 for(size_t i=0;i<chosen.size();i++){if(i)out<<",";out<<chosen[i];}out<<"],\"source_costs\":[";
 for(size_t i=0;i<input.ns;i++){if(i)out<<",";out<<"{\"source\":"<<cols[i].key<<",\"NN\":"<<cols[i].nn<<",\"RAW_bytes\":"<<cols[i].raw<<",\"known_units\":"<<cols[i].units<<",\"selected\":"<<(selected.count(cols[i].key)?"true":"false")<<"}";}
 out<<"],\"whole_input_RAW_canonical_reencoding_verified\":true,\"full_module_unchanged\":true,\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";
 std::cout<<"WEIGHTED_SOURCE_POOL_CANDIDATE "<<chosen.size()<<" GF ranks "<<rank[0]<<","<<rank[1]<<" NN "<<poolNN<<" RAW "<<poolRAW<<std::endl;return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
