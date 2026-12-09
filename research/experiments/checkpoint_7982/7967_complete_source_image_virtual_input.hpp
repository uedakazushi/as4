#pragma once
#define ActualInput PhysicalActualInput
#include "7956_S21_codec_actual_stream_IO.hpp"
#undef ActualInput
struct As4ImageFrame{uint32_t pivot;uint64_t row;Column column;std::map<uint32_t,RatUnit>mu;};
struct As4ImageDigest{
 EVP_MD_CTX*h=nullptr;uint64_t n=0;PhysicalActualInput*physical=nullptr;std::ostream*mirror=nullptr;
 As4ImageDigest(){h=EVP_MD_CTX_new();if(!h||EVP_DigestInit_ex(h,EVP_sha256(),nullptr)!=1)throw std::runtime_error("virtual SHA init");}
 ~As4ImageDigest(){EVP_MD_CTX_free(h);}
 uint64_t bytes()const{return physical?physical->digest->bytes():n;}
 void write(const void*p,size_t z){if(mirror){mirror->write((const char*)p,z);if(!*mirror)throw std::runtime_error("complete image materialization write");}if(EVP_DigestUpdate(h,p,z)!=1)throw std::runtime_error("virtual SHA update");n+=z;}
 void u32(uint32_t z){write(&z,4);}void u64(uint64_t z){write(&z,8);}
 void text(const std::string&s){u32(s.size());write(s.data(),s.size());}
 void item(uint64_t word,const RatUnit&a){
  u64(word);char*q=fmpq_get_str(nullptr,10,a.q);text(q);flint_free(q);write(a.e.data(),168);
  auto length=fmpz_mpoly_length(a.n.p,CTX);u32(length);fmpz_t z;fmpz_init(z);
  for(slong j=0;j<length;j++){ulong e[3];fmpz_mpoly_get_term_exp_ui(e,a.n.p,j,CTX);if(e[0]>255||e[1]>255||e[2])throw std::runtime_error("virtual packed exponent");u32(e[0]|(e[1]<<8));fmpz_mpoly_get_term_coeff_fmpz(z,a.n.p,j,CTX);char*s=fmpz_get_str(nullptr,10,z);text(s);flint_free(s);}fmpz_clear(z);
 }
 void col(uint32_t key,const Column&c){u32(key);u32(c.size());for(auto&[w,a]:c)item(w,a);}
 std::string finish(){unsigned char d[32];unsigned n;if(EVP_DigestFinal_ex(h,d,&n)!=1||n!=32)throw std::runtime_error("virtual SHA final");std::string s;for(auto c:d){s+="0123456789abcdef"[c>>4];s+="0123456789abcdef"[c&15];}return s;}
};
struct ActualInput{
 std::unique_ptr<PhysicalActualInput>base;
 std::unique_ptr<As4ImageDigest>digest=std::make_unique<As4ImageDigest>();
 uint32_t ns=0,nt=0,version=21;uint64_t normalized_original_cells=0;
 bool virtual_image=false;std::string base_sha,logical_sha,descriptor_sha;
 std::vector<uint32_t>keys;std::set<uint32_t>removed;std::set<uint64_t>keep;
 std::vector<As4ImageFrame>frames;size_t cursor=0,read_columns=0;uint64_t base_cells=0;
 explicit ActualInput(const char*path){
  std::string p(path);virtual_image=p.size()>=7&&p.substr(p.size()-7)==".vinput";
  if(!virtual_image){base=std::make_unique<PhysicalActualInput>(path);ns=base->ns;nt=base->nt;version=base->version;digest->physical=base.get();return;}
  std::ifstream file(path,std::ios::binary);DigestInput in(file);
  if(r32(in)!=0x41533449||r32(in)!=32||r32(in)!=21)throw std::runtime_error("complete source virtual-image S21 context");
  auto original_ns=r32(in);nt=r32(in);if(original_ns>100000||nt>1000)throw std::runtime_error("image bounds");
  auto base_path=text32(in);base_sha=text32(in);logical_sha=text32(in);
  auto nw=r32(in);if(nw>10000)throw std::runtime_error("retained row bounds");
  for(size_t j=0;j<nw;j++)if(!keep.insert(r64(in)).second)throw std::runtime_error("duplicate retained row");
  std::set<uint32_t>sources,all;
  for(size_t j=0;j<original_ns+nt;j++){auto key=r32(in);if(!all.insert(key).second)throw std::runtime_error("image duplicate role");keys.push_back(key);if(j<original_ns)sources.insert(key);}
  auto nf=r32(in);if(nf>10000||nf>original_ns)throw std::runtime_error("image frame bounds");
  for(size_t j=0;j<nf;j++){
   As4ImageFrame f;f.pivot=r32(in);f.row=r64(in);uint32_t pc;f.column=literal_column(in,pc);
   if(pc!=f.pivot||!sources.count(pc)||removed.count(pc)||!f.column.count(f.row)||!known_unit(f.column.at(f.row)))throw std::runtime_error("image pivot source role/unit");
   for(auto&[w,a]:f.column)if(!keep.count(w))throw std::runtime_error("image pivot outside initial projection");
   auto n=r32(in);if(n>original_ns+nt)throw std::runtime_error("image weight bounds");
   for(size_t k=0;k<n;k++){auto key=r32(in);auto a=readitem(in);if(a.word||key==pc||!all.count(key)||removed.count(key)||!nonzero(a.value)||!f.mu.emplace(key,a.value).second)throw std::runtime_error("image literal multiplier role");}
   removed.insert(pc);frames.push_back(std::move(f));
  }
  if(r32(in)!=UINT32_MAX||text32(in)!="complete_source_and_target_image_not_target_only"||in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("image footer and strict EOF");
  descriptor_sha=in.finish();ns=original_ns-removed.size();
  base=std::make_unique<PhysicalActualInput>(base_path.c_str());
  if(base->version!=21||base->ns!=original_ns||base->nt!=nt)throw std::runtime_error("image full base role context");
  digest->u32(0x41533456);digest->u32(21);digest->u32(ns);digest->u32(nt);
 }
 Column read(uint32_t&key,uint64_t&entries){
  if(!virtual_image)return base->read(key,entries);
  for(;;){
   if(cursor>=keys.size())throw std::runtime_error("image overread");
   auto c=base->read(key,base_cells);if(key!=keys[cursor++])throw std::runtime_error("image actual base role order");
   if(removed.count(key))continue;
   for(auto it=c.begin();it!=c.end();)if(!keep.count(it->first))it=c.erase(it);else++it;
   for(auto&f:frames)if(f.mu.count(key)){
    auto&mu=f.mu.at(key);
    for(auto&[w,a]:f.column){
     auto term=multiply(mu,a);auto it=c.find(w);
     if(it==c.end())c.emplace(w,negate(term));
     else{auto v=add_or_subtract(it->second,term,true);if(nonzero(v))it->second=std::move(v);else c.erase(it);}
    }
   }
   digest->col(key,c);entries+=c.size();read_columns++;return c;
  }
 }
 std::string finish(){
  if(!virtual_image)return base->finish();
  if(cursor!=keys.size()||read_columns!=ns+nt||base->finish()!=base_sha)throw std::runtime_error("image ALL full base bytes/hash/EOF or logical count");
  auto h=digest->finish();if(h!=logical_sha)throw std::runtime_error("image ALL canonical source AND target RAW SHA differs");
  return h;
 }
};
