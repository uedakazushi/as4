#include "8118_candidate_source_subset_spec.hpp"
#include "8111_compressed_inherited_FD_writer_logical4.hpp"
#include <sys/resource.h>
int main(int argc,char**argv){try{
 if(argc!=7)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();auto s=read_subset_spec(argv[2],argv[4],argv[5]);
 std::string prefix=argv[3];if(std::filesystem::exists(prefix+"_report.json"))throw std::runtime_error("fresh subset output prefix required");
 ActualInput input(argv[1]);if(input.version!=21||input.ns!=s.ns||input.nt!=s.nt)throw std::runtime_error("full source parent header context");
 RawImageWriter output(argv[6]);output.u32(0x41533456);output.u32(21);output.u32(s.keys.size());output.u32(s.nt);
 uint64_t cells=0,outcells=0,nn=0;size_t selected=0;std::set<uint32_t>seen;std::set<uint64_t>parentrows,outrows;
 for(size_t j=0;j<input.ns+input.nt;j++){
  uint32_t key;auto col=input.read(key,cells);if(!seen.insert(key).second)throw std::runtime_error("duplicate actual full source/target key");for(auto&[w,a]:col)parentrows.insert(w);
  bool take=j>=input.ns||s.wanted.count(key);
  if(j>=input.ns&&s.wanted.count(key))throw std::runtime_error("target cannot be selected as a source");
  if(j<input.ns&&take){if(selected>=s.keys.size()||key!=s.keys[selected++])throw std::runtime_error("selected sources must have parent source order");}
  if(take){output.u32(key);output.u32(col.size());for(auto&[w,a]:col){output.item(w,a);nn+=fmpz_mpoly_length(a.n.p,CTX);outrows.insert(w);}outcells+=col.size();}
  rusage u{};getrusage(RUSAGE_SELF,&u);if(u.ru_maxrss>768*1024||nn>30000000||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>300)throw std::runtime_error("bounded candidate source subset 30MNN 768MiB 300sec");
  if((j+1)%100==0)std::cout<<"CANDIDATE_SOURCE_SUBSET_COLUMNS "<<j+1<<" selected "<<selected<<std::endl;
 }
 if(selected!=s.keys.size()||input.finish()!=argv[4])throw std::runtime_error("every selected source exists and full parent RAW SHA/EOF");auto outsha=output.close();
 std::ofstream report(prefix+"_report.json");report<<"{\"status\":\"CANDIDATE_ACTUAL_SOURCE_SUBSET_ROOT_INDEPENDENT_FULL_PARENT_OUTPUT_V_REQUIRED\",\"input_raw_sha256\":\""<<argv[4]<<"\",\"source_list_raw_sha256\":\""<<argv[5]<<"\",\"output_raw_sha256\":\""<<outsha<<"\",\"input_RAW_bytes\":"<<input.digest->bytes()<<",\"output_RAW_bytes\":"<<output.bytes<<",\"input_sources\":"<<s.ns<<",\"sources\":"<<s.keys.size()<<",\"targets\":"<<s.nt<<",\"all_parent_input_cells\":"<<cells<<",\"output_cells\":"<<outcells<<",\"output_NN\":"<<nn<<",\"parent_word_rows\":"<<parentrows.size()<<",\"output_word_rows\":"<<outrows.size()<<",\"no_coordinate_filter_on_selected_sources_or_targets\":true,\"full_source_module_equality_not_claimed\":true,\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
