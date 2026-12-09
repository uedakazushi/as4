#include "8118_candidate_source_subset_spec.hpp"
#include "8111_compressed_inherited_FD_writer_logical4.hpp"
#include <sys/resource.h>
int main(int argc,char**argv){try{
 if(argc!=9)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();std::string mode=argv[8];if(mode!="verify"&&mode!="restore")throw std::runtime_error("explicit subset verify or restore mode");
 auto s=read_subset_spec(argv[2],argv[5],argv[6]);ActualInput parent(argv[1]);if(parent.version!=21||parent.ns!=s.ns||parent.nt!=s.nt)throw std::runtime_error("actual full subset parent context");
 std::unique_ptr<ActualInput>actual;std::unique_ptr<RawImageWriter>restore;
 if(mode=="verify"){actual=std::make_unique<ActualInput>(argv[3]);if(actual->version!=21||actual->ns!=s.keys.size()||actual->nt!=s.nt)throw std::runtime_error("actual source subset output header");}
 else{restore=std::make_unique<RawImageWriter>(argv[3]);restore->u32(0x41533456);restore->u32(21);restore->u32(s.keys.size());restore->u32(s.nt);}
 size_t hit=0;uint64_t allcells=0,childcells=0,nn=0,compared=0;std::set<uint32_t>roles;std::set<uint64_t>rows;
 for(size_t j=0;j<parent.ns+parent.nt;j++){
  uint32_t key;auto col=parent.read(key,allcells);if(!roles.insert(key).second)throw std::runtime_error("duplicate full parent role key");bool chosen=s.wanted.count(key);
  if(j<parent.ns){if(!chosen)continue;if(hit>=s.keys.size()||s.keys[hit++]!=key)throw std::runtime_error("selected source order/presence");}
  else if(chosen)throw std::runtime_error("target selected as source");
  if(actual){uint32_t outkey;auto other=actual->read(outkey,childcells);if(outkey!=key||other.size()!=col.size())throw std::runtime_error("actual subset source/target role or complete row count");for(auto&[w,a]:col){if(!other.count(w)||!same_canonical(a,other.at(w)))throw std::runtime_error("actual selected source/target coefficient differs");compared++;}}
  else{restore->u32(key);restore->u32(col.size());for(auto&[w,a]:col)restore->item(w,a);childcells+=col.size();}
  for(auto&[w,a]:col){rows.insert(w);nn+=fmpz_mpoly_length(a.n.p,CTX);}
  rusage u{};getrusage(RUSAGE_SELF,&u);if(u.ru_maxrss>768*1024||nn>30000000||std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>300)throw std::runtime_error("bounded complete candidate subset verification/restoration");
 }
 if(hit!=s.keys.size()||parent.finish()!=argv[5])throw std::runtime_error("all full parent bytes/source subset presence");auto sha=actual?actual->finish():restore->close();auto bytes=actual?actual->digest->bytes():restore->bytes;if(sha!=argv[7])throw std::runtime_error("all actual source-subset output bytes RAW SHA");
 std::ofstream report(std::string(argv[4])+".json");report<<"{\"status\":\"PASS_SOURCE_SUBSET_CANDIDATE_ROOT_ALL_FULL_PARENT_AND_SELECTED_SOURCE_TARGET_"<<(actual?"ACTUAL_OUTPUT":"FRESH_RESTORATION")<<"_BYTES\",\"mode\":\""<<mode<<"\",\"input_raw_sha256\":\""<<argv[5]<<"\",\"source_list_raw_sha256\":\""<<argv[6]<<"\",\"output_raw_sha256\":\""<<sha<<"\",\"output_RAW_bytes\":"<<bytes<<",\"input_sources\":"<<s.ns<<",\"sources\":"<<s.keys.size()<<",\"targets\":"<<s.nt<<",\"all_full_parent_cells\":"<<allcells<<",\"output_cells\":"<<childcells<<",\"actual_output_cells_exactly_compared\":"<<compared<<",\"output_NN\":"<<nn<<",\"output_word_rows\":"<<rows.size()<<",\"all_selected_source_coordinates_and_all_targets_unchanged\":true,\"source_subset_positive_inclusion_only_not_full_module_equality\":true,\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<"}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
