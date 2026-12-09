#pragma once
#include <zlib.h>
#include <zstd.h>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
// Physical codec only. All algebra, serialization and RAW digests remain upstream.
struct As4PhysicalCodecFile{
 gzFile gzip=nullptr;FILE*file=nullptr;ZSTD_CCtx*enc=nullptr;ZSTD_DCtx*dec=nullptr;
 bool writing=false,finished=false;int error=Z_OK;std::string message;
 std::vector<char>in=std::vector<char>(131072),out=std::vector<char>(131072);
 size_t pos=0,size=0;
};
inline int as4CodecFail(As4PhysicalCodecFile*f,const char*s){f->error=Z_DATA_ERROR;f->message=s;return -1;}
inline As4PhysicalCodecFile*as4CodecOpen(const char*path,const char*mode){
 auto*f=new As4PhysicalCodecFile;f->writing=mode[0]=='w';std::string p(path);
 bool useZstd=false;
 if(f->writing)useZstd=p.find(".zst")!=std::string::npos;
 else{
  f->file=std::fopen(path,"rb");if(!f->file){delete f;return nullptr;}
  unsigned char m[4];auto n=std::fread(m,1,4,f->file);std::rewind(f->file);
  useZstd=n==4&&m[0]==0x28&&m[1]==0xb5&&m[2]==0x2f&&m[3]==0xfd;
  if(!useZstd){std::fclose(f->file);f->file=nullptr;}
 }
 if(!useZstd){f->gzip=gzopen(path,mode);if(!f->gzip){delete f;return nullptr;}return f;}
 if(f->writing){
  f->file=std::fopen(path,"wb");f->enc=ZSTD_createCCtx();
  if(!f->file||!f->enc){if(f->file)std::fclose(f->file);ZSTD_freeCCtx(f->enc);delete f;return nullptr;}
  for(auto kv:std::vector<std::pair<ZSTD_cParameter,int>>{{ZSTD_c_compressionLevel,9},{ZSTD_c_windowLog,27},{ZSTD_c_checksumFlag,1}})
   if(ZSTD_isError(ZSTD_CCtx_setParameter(f->enc,kv.first,kv.second))){std::fclose(f->file);ZSTD_freeCCtx(f->enc);delete f;return nullptr;}
 }else{f->dec=ZSTD_createDCtx();if(!f->dec){std::fclose(f->file);delete f;return nullptr;}}
 return f;
}
inline int as4CodecBuffer(As4PhysicalCodecFile*f,unsigned n){return f->gzip?gzbuffer(f->gzip,n):0;}
inline const char*as4CodecError(As4PhysicalCodecFile*f,int*error){if(f->gzip)return gzerror(f->gzip,error);if(error)*error=f->error;return f->message.c_str();}
inline int as4CodecRead(As4PhysicalCodecFile*f,void*data,unsigned len){
 if(f->gzip)return gzread(f->gzip,data,len);
 if(f->writing||f->error!=Z_OK)return -1;
 if(f->finished||!len)return 0;
 ZSTD_outBuffer ob{data,len,0};
 while(ob.pos<ob.size&&!f->finished){
  if(f->pos==f->size){
   f->size=std::fread(f->in.data(),1,f->in.size(),f->file);f->pos=0;
   if(!f->size)return as4CodecFail(f,"truncated zstd frame or read failure");
  }
  ZSTD_inBuffer ib{f->in.data(),f->size,f->pos};size_t result=ZSTD_decompressStream(f->dec,&ob,&ib);f->pos=ib.pos;
  if(ZSTD_isError(result))return as4CodecFail(f,ZSTD_getErrorName(result));
  if(result==0){
   if(f->pos!=f->size||std::fgetc(f->file)!=EOF||std::ferror(f->file))return as4CodecFail(f,"zstd trailing bytes or read failure");
   f->finished=true;
  }
 }
 return int(ob.pos);
}
inline int as4CodecWrite(As4PhysicalCodecFile*f,const void*data,unsigned len){
 if(f->gzip)return gzwrite(f->gzip,data,len);
 if(!f->writing||f->error!=Z_OK)return 0;
 ZSTD_inBuffer ib{data,len,0};
 while(ib.pos<ib.size){
  ZSTD_outBuffer ob{f->out.data(),f->out.size(),0};auto n=ZSTD_compressStream2(f->enc,&ob,&ib,ZSTD_e_continue);
  if(ZSTD_isError(n)){as4CodecFail(f,ZSTD_getErrorName(n));return 0;}
  if(std::fwrite(f->out.data(),1,ob.pos,f->file)!=ob.pos){as4CodecFail(f,"zstd write failure");return 0;}
 }
 return int(len);
}
inline int as4CodecClose(As4PhysicalCodecFile*f){
 int result=Z_OK;
 if(f->gzip)result=gzclose(f->gzip);
 else{
  if(f->writing&&f->error==Z_OK){
   size_t remaining;
   do{
    ZSTD_inBuffer ib{nullptr,0,0};ZSTD_outBuffer ob{f->out.data(),f->out.size(),0};
    remaining=ZSTD_compressStream2(f->enc,&ob,&ib,ZSTD_e_end);
    if(ZSTD_isError(remaining)||std::fwrite(f->out.data(),1,ob.pos,f->file)!=ob.pos){f->error=Z_DATA_ERROR;break;}
   }while(remaining);
  }
  if(std::fclose(f->file))result=Z_ERRNO;
  if(f->error!=Z_OK)result=f->error;
  ZSTD_freeCCtx(f->enc);ZSTD_freeDCtx(f->dec);
 }
 delete f;return result;
}
#define gzFile As4PhysicalCodecFile*
#define gzopen as4CodecOpen
#define gzread as4CodecRead
#define gzwrite as4CodecWrite
#define gzclose as4CodecClose
#define gzbuffer as4CodecBuffer
#define gzerror as4CodecError
