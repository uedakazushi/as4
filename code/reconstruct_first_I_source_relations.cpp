#include <flint/fmpz.h>
#include <flint/fmpq.h>
#include <flint/fmpz_mpoly.h>
#include <zlib.h>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <vector>
#include <array>
#include <memory>
#include <chrono>
#include <stdexcept>
using U=uint32_t;using W=uint64_t;
U r32(std::ifstream&f){U v;f.read((char*)&v,4);if(!f)throw std::runtime_error("EOF32");return v;}W r64(std::ifstream&f){W v;f.read((char*)&v,8);if(!f)throw std::runtime_error("EOF64");return v;}
struct Z{fmpz_t a;Z(){fmpz_init(a);}~Z(){fmpz_clear(a);}Z(const Z&)=delete;Z&operator=(const Z&)=delete;};struct Q{fmpq_t a;Q(){fmpq_init(a);}~Q(){fmpq_clear(a);}Q(const Q&)=delete;};
void gztext(gzFile f,const std::string&s){if(gzwrite(f,s.data(),s.size())!=(int)s.size())throw std::runtime_error("gzwrite");}std::string integer(const fmpz_t v){char*p=fmpz_get_str(nullptr,10,v);std::string s(p);flint_free(p);return s;}
int main(int argc,char**argv){try{if(argc<5){std::cerr<<"H.txt output.json.gz grid0.bin grid1.bin ...\n";return 2;}auto start=std::chrono::steady_clock::now();auto sec=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();};std::vector<std::ifstream>files;std::vector<W>primes;U nk=0,nt=0,n=0,m=0;std::vector<U>keys,extras;
for(int z=3;z<argc;z++){files.emplace_back(argv[z],std::ios::binary);auto&f=files.back();if(r32(f)!=0x4B45524E)return 3;W p=r64(f);U kk=r32(f),tt=r32(f),nn=r32(f),mm=r32(f);std::vector<U>ks(nn),es(mm);for(auto&v:ks)v=r32(f);for(auto&v:es)v=r32(f);if(z==3){nk=kk;nt=tt;n=nn;m=mm;keys=ks;extras=es;}else if(nk!=kk||nt!=tt||n!=nn||m!=mm||keys!=ks||extras!=es)throw std::runtime_error("header mismatch");primes.push_back(p);}
std::vector<std::unique_ptr<Z>>mods;Z total;fmpz_one(total.a);for(auto p:primes){auto v=std::make_unique<Z>();fmpz_set(v->a,total.a);mods.push_back(std::move(v));fmpz_mul_ui(total.a,total.a,p);}std::cout<<"CRT modulus bits "<<fmpz_bits(total.a)<<" degrees "<<nk<<","<<nt<<std::endl;
size_t per=nk*nt;std::vector<std::vector<W>>values(primes.size(),std::vector<W>(per));std::vector<std::unique_ptr<Q>> polys;polys.reserve(n*per);for(size_t z=0;z<n*per;z++)polys.push_back(std::make_unique<Q>());
fmpz_mpoly_ctx_t ctx;fmpz_mpoly_ctx_init(ctx,2,ORD_LEX);fmpz_mpoly_t H,P;fmpz_mpoly_init(H,ctx);fmpz_mpoly_init(P,ctx);std::ifstream hf(argv[1]);U hn;hf>>hn;Z co;for(U z=0;z<hn;z++){ulong ex[2];std::string s;hf>>ex[0]>>ex[1]>>s;if(fmpz_set_str(co.a,s.c_str(),10))return 4;fmpz_mpoly_set_coeff_fmpz_ui(H,co.a,ex,ctx);}if(!hf)return 5;const char*vn[2]={"k","tau"};char*hs=fmpz_mpoly_get_str_pretty(H,vn,ctx);gzFile out=gzopen(argv[2],"wb6");if(!out)return 6;gztext(out,"{\"status\":\"RATIONAL_RECONSTRUCTION_PROPOSAL_EXACT_VERIFICATION_REQUIRED\",\"basis_source_keys\":[");for(U j=0;j<n;j++)gztext(out,(j?",":"")+std::to_string(keys[j]));gztext(out,"],\"extra_source_keys\":[");for(U j=0;j<m;j++)gztext(out,(j?",":"")+std::to_string(extras[j]));gztext(out,"],\"H\":\""+std::string(hs)+"\",\"records\":[");flint_free(hs);
Z acc,den,scale,NB,DB;fmpz_one(NB.a);fmpz_mul_2exp(NB.a,NB.a,fmpz_bits(total.a)-42);fmpz_one(DB.a);fmpz_mul_2exp(DB.a,DB.a,40);long maxnbits=0,maxdbits=0;
for(U rel=0;rel<m;rel++){
 fmpz_one(den.a);for(U col=0;col<n;col++){
  for(size_t z=0;z<files.size();z++){files[z].read((char*)values[z].data(),per*8);if(!files[z])throw std::runtime_error("short coefficients");}
  for(size_t term=0;term<per;term++){
   fmpz_set_ui(acc.a,values[0][term]);for(size_t z=1;z<primes.size();z++)fmpz_CRT_ui(acc.a,acc.a,mods[z]->a,values[z][term],primes[z],0);
   auto q=polys[col*per+term]->a;if(!fmpq_reconstruct_fmpz_2(q,acc.a,total.a,NB.a,DB.a))throw std::runtime_error("rational reconstruction failed rel="+std::to_string(rel)+" col="+std::to_string(col)+" term="+std::to_string(term));
   fmpz_lcm(den.a,den.a,fmpq_denref(q));maxnbits=std::max<long>(maxnbits,fmpz_bits(fmpq_numref(q)));maxdbits=std::max<long>(maxdbits,fmpz_bits(fmpq_denref(q)));
  }
  if(col%50==0)std::cout<<"reconstructed rel "<<rel<<" column "<<col<<" max bits "<<maxnbits<<","<<maxdbits<<" seconds "<<sec()<<std::endl;
 }
 if(rel)gztext(out,",");gztext(out,"{\"extra_source_key\":"+std::to_string(extras[rel])+",\"H_scalar\":\""+integer(den.a)+"\",\"basis_numerators\":[");
 for(U col=0;col<n;col++){fmpz_mpoly_zero(P,ctx);for(U b=0;b<nt;b++)for(U a=0;a<nk;a++){auto q=polys[col*per+b*nk+a]->a;if(fmpq_is_zero(q))continue;fmpz_divexact(scale.a,den.a,fmpq_denref(q));fmpz_mul(co.a,scale.a,fmpq_numref(q));ulong ex[2]={a,b};fmpz_mpoly_set_coeff_fmpz_ui(P,co.a,ex,ctx);}char*ps=fmpz_mpoly_get_str_pretty(P,vn,ctx);if(col)gztext(out,",");gztext(out,"\""+std::string(ps)+"\"");flint_free(ps);}
 gztext(out,"]}");std::cout<<"saved relation "<<rel<<" H scalar bits "<<fmpz_bits(den.a)<<" max numerator/denominator bits "<<maxnbits<<","<<maxdbits<<" seconds "<<sec()<<std::endl;
}
for(auto&f:files)if(f.peek()!=std::char_traits<char>::eof())throw std::runtime_error("trailing coefficients");gztext(out,"]}\n");if(gzclose(out)!=Z_OK)return 7;std::cout<<"PROPOSAL_SAVED_NOT_YET_VERIFIED seconds "<<sec()<<std::endl;return 0;
}catch(std::exception&e){std::cerr<<e.what()<<std::endl;return 1;}}
