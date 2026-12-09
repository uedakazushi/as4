#pragma once
// I/O-only clone: canonical AS4V21 bytes/digest and all arithmetic stay upstream.
#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>
#include <memory>
struct RawImageWriter{
 static constexpr uint64_t logical_limit=4ULL*1024*1024*1024;
 static constexpr uint64_t physical_limit=1536ULL*1024*1024;
 int fd=-1;std::string directory,alias;std::unique_ptr<As4GzipOutput>compressed;
 As4ImageDigest hash;uint64_t bytes=0;
 explicit RawImageWriter(const std::string&p){
  if(p.rfind("/proc/self/fd/",0)!=0||p.size()==14||p.substr(14).find_first_not_of("0123456789")!=std::string::npos)throw std::runtime_error("own inherited output FD required");
  fd=std::stoi(p.substr(14));struct stat s{};
  if(fstat(fd,&s)||!S_ISREG(s.st_mode)||s.st_size||fcntl(fd,F_GET_SEALS)!=0)throw std::runtime_error("fresh empty unsealed memfd required");
  char d[]="/tmp/as4-research/as4_owned_compressed_fd_XXXXXX";char*made=mkdtemp(d);
  if(!made)throw std::runtime_error("private compressed FD alias directory");
  directory=made;alias=directory+"/output.bin.zst";
  if(symlink(p.c_str(),alias.c_str())){rmdir(directory.c_str());throw std::runtime_error("own inherited compressed FD alias");}
  try{compressed=std::make_unique<As4GzipOutput>(alias);hash.mirror=compressed.get();}
  catch(...){unlink(alias.c_str());rmdir(directory.c_str());throw;}
 }
 ~RawImageWriter(){compressed.reset();if(!alias.empty())unlink(alias.c_str());if(!directory.empty())rmdir(directory.c_str());}
 void guard(){bytes=hash.bytes();struct stat s{};if(bytes>logical_limit)throw std::runtime_error("COMPRESSED_CACHE_LOGICAL_RAW_4GiB_LIMIT");if(fstat(fd,&s)||uint64_t(s.st_size)>physical_limit)throw std::runtime_error("COMPRESSED_CACHE_PHYSICAL_1536MiB_LIMIT");}
 void u32(uint32_t n){hash.u32(n);guard();}
 void item(uint64_t w,const RatUnit&a){hash.item(w,a);guard();}
 std::string close(){compressed->close();if(!*compressed)throw std::runtime_error("compressed cache close/checksum");guard();return hash.finish();}
};
