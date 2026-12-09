#pragma once
#include "7971_protected_source_ops.hpp"
struct SubsetSpec{uint32_t ns,nt;std::vector<uint32_t>keys;std::set<uint32_t>wanted;};
SubsetSpec read_subset_spec(const char*path,const std::string&inputsha,const std::string&expected){
 std::ifstream file(path,std::ios::binary);DigestInput in(file);if(r32(in)!=0x41533453||r32(in)!=35||r32(in)!=21||text32(in)!=inputsha)throw std::runtime_error("explicit S35 source-subset input binding");
 SubsetSpec s;s.ns=r32(in);s.nt=r32(in);auto count=r32(in);if(!s.nt||!count||count>s.ns||s.ns>100000)throw std::runtime_error("nonempty bounded source subset required");
 for(size_t i=0;i<count;i++){auto key=r32(in);if(!s.wanted.insert(key).second)throw std::runtime_error("duplicate selected source key");s.keys.push_back(key);}
 if(r32(in)!=UINT32_MAX||text32(in)!="candidate_source_subset_all_parent_rows_and_targets_retained"||in.peek()!=std::char_traits<char>::eof()||in.finish()!=expected)throw std::runtime_error("source-subset spec full RAW SHA or EOF");return s;
}
