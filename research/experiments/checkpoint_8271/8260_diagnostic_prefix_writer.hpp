#pragma once
#include <unistd.h>
#include <sys/stat.h>
// A hard 256MiB byte prefix of canonical output, never a complete-matrix claim.
// The exception is intentional and leaves the actual parent and ledger intact.
class As4DiagnosticPrefixBuffer:public std::streambuf{
 std::filebuf file;uint64_t used=0;
 public:static constexpr uint64_t cap=256ULL*1024*1024;
 explicit As4DiagnosticPrefixBuffer(const std::string&p){
  if(p.rfind("/proc/self/fd/",0)!=0)throw std::runtime_error("own inherited prefix memfd required");
  int fd=std::stoi(p.substr(14));struct stat s{};if(fstat(fd,&s)||!S_ISREG(s.st_mode)||s.st_size)throw std::runtime_error("fresh empty regular prefix FD required");
  if(!file.open(p,std::ios::out|std::ios::binary))throw std::runtime_error("prefix FD open");
 }
 ~As4DiagnosticPrefixBuffer(){file.pubsync();}
 std::streamsize xsputn(const char*s,std::streamsize n)override{
  auto keep=std::min<uint64_t>(uint64_t(n),cap-used);
  if(keep&&file.sputn(s,keep)!=std::streamsize(keep))throw std::runtime_error("prefix FD write");used+=keep;
  if(keep<uint64_t(n)){file.pubsync();throw std::runtime_error("DIAGNOSTIC_PREFIX_COMPLETE_NOT_A_MATRIX");}
  return n;
 }
 int_type overflow(int_type c)override{if(traits_type::eq_int_type(c,traits_type::eof()))return traits_type::not_eof(c);char v=traits_type::to_char_type(c);xsputn(&v,1);return c;}
 int sync()override{return file.pubsync();}
};
struct RawImageWriter{
 As4DiagnosticPrefixBuffer buffer;std::ostream output;As4ImageDigest hash;uint64_t bytes=0;
 explicit RawImageWriter(const std::string&p):buffer(p),output(&buffer){output.exceptions(std::ios::badbit|std::ios::failbit);hash.mirror=&output;}
 void u32(uint32_t n){hash.u32(n);bytes=hash.bytes();}
 void item(uint64_t w,const RatUnit&a){hash.item(w,a);bytes=hash.bytes();}
 std::string close(){output.flush();bytes=hash.bytes();return hash.finish();}
};
