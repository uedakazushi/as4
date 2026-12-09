#pragma once
#include "7967_complete_source_image_virtual_input.hpp"
using SourceOps=std::map<uint32_t,std::map<uint32_t,RatUnit>>;
SourceOps read_source_ops(const char*path,const std::string&inputsha,const std::string&expected){
 As4StrictGzipInput gz(path);DigestInput in(gz);
 if(r32(in)!=0x41533445||r32(in)!=28||r32(in)!=21||text32(in)!=inputsha)throw std::runtime_error("protected source-ops ring/input context");
 auto n=r32(in);if(n>10000)throw std::runtime_error("source-op bound");SourceOps ops;std::set<uint32_t>donors;
 for(size_t j=0;j<n;j++){
  auto key=r32(in),nd=r32(in);if(!nd||nd>128||ops.count(key))throw std::runtime_error("source donor count or duplicate destination");
  auto&weights=ops[key];
  for(size_t k=0;k<nd;k++){auto donor=r32(in);auto a=readitem(in);if(donor==key||a.word||!nonzero(a.value)||!weights.emplace(donor,a.value).second)throw std::runtime_error("literal source donor");donors.insert(donor);}
 }
 for(auto&[key,weights]:ops)if(donors.count(key))throw std::runtime_error("donor columns must remain protected");
 if(r32(in)!=UINT32_MAX||text32(in)!="protected_source_donors_only"||in.peek()!=std::char_traits<char>::eof()||in.finish()!=expected)throw std::runtime_error("source-ops RAW/EOFCRC");
 return ops;
}
void write_source_ops(const std::string&path,const std::string&inputsha,const SourceOps&ops,std::string&sha){
 StreamWriter out(path);out.u32(0x41533445);out.u32(28);out.u32(21);out.str(inputsha);out.u32(ops.size());
 for(auto&[key,weights]:ops){out.u32(key);out.u32(weights.size());for(auto&[donor,a]:weights){out.u32(donor);out.item(0,a);}}
 out.u32(UINT32_MAX);out.str("protected_source_donors_only");sha=out.close();
}
std::map<uint32_t,Column> actual_protected_donors(const char*path,const std::string&sha,const SourceOps&ops){
 std::set<uint32_t>need,sources;for(auto&[key,weights]:ops)for(auto&[donor,a]:weights)need.insert(donor);
 ActualInput in(path);uint64_t cells=0;std::map<uint32_t,Column>data;
 for(size_t j=0;j<in.ns+in.nt;j++){uint32_t key;auto col=in.read(key,cells);if(j<in.ns)sources.insert(key);if(need.count(key))data.emplace(key,std::move(col));}
 if(in.finish()!=sha)throw std::runtime_error("all actual protected-donor input RAW");
 for(auto&[key,weights]:ops){if(!sources.count(key))throw std::runtime_error("AXPY destination cannot be a target");for(auto&[donor,a]:weights)if(!sources.count(donor))throw std::runtime_error("AXPY donor cannot be a target");}
 return data;
}
uint64_t numerator_terms(const Column&c){uint64_t n=0;for(auto&[w,a]:c)n+=fmpz_mpoly_length(a.n.p,CTX);return n;}
Column actual_source_combination(const Column&old,const std::map<uint32_t,RatUnit>&weights,const std::map<uint32_t,Column>&donors){
 Column out=old;
 for(auto&[key,lambda]:weights)for(auto&[word,a]:donors.at(key)){
  auto term=multiply(lambda,a);auto it=out.find(word);
  if(it==out.end())out.emplace(word,negate(term));
  else{auto value=add_or_subtract(it->second,term,true);if(nonzero(value))it->second=std::move(value);else out.erase(it);}
 }
 return out;
}
