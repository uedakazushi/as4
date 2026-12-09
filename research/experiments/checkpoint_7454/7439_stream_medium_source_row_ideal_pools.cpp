#include "7191_fifteen_unit_stream_IO.hpp"
#include "7346_strict_hashed_gzip_input.hpp"
#include <iostream>
#include <tuple>
struct PoolItem{uint32_t source;slong degree,terms;RatUnit value;};
int main(int argc,char**argv){try{
 if(argc!=4)return 2;initialize_known_unit_context();As4StrictGzipInput gz(argv[1]);DigestInput in(gz);if(r32(in)!=0x41533456||r32(in)!=15)throw std::runtime_error("header");uint32_t ns=r32(in),nt=r32(in);std::map<uint64_t,std::vector<PoolItem>>pools;std::set<uint64_t>words;size_t inputentries=0,smallentries=0,sourceunits=0;auto start=std::chrono::steady_clock::now();
 for(size_t j=0;j<ns+nt;j++){
  uint32_t key=r32(in),n=r32(in);
  for(size_t i=0;i<n;i++){
   auto a=readitem(in);inputentries++;words.insert(a.word);if(j>=ns)continue;
   if(known_unit(a.value))sourceunits++;
   slong count=fmpz_mpoly_length(a.value.n.p,CTX);if(count>512)continue;slong degree=fmpz_mpoly_total_degree_si(a.value.n.p,CTX);if(degree>24)continue;smallentries++;
   auto&pool=pools[a.word];bool duplicate=false;for(auto&x:pool)if(fmpz_mpoly_equal(x.value.n.p,a.value.n.p,CTX)){duplicate=true;break;}if(duplicate)continue;
   pool.push_back(PoolItem{key,degree,count,std::move(a.value)});std::sort(pool.begin(),pool.end(),[](auto&a,auto&b){return std::tie(a.degree,a.terms,a.source)<std::tie(b.degree,b.terms,b.source);});if(pool.size()>48)pool.pop_back();
  }
  if((j+1)%100==0)std::cout<<"ROW_IDEAL_POOL_COLUMNS "<<j+1<<std::endl;
 }
 if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("EOFCRC");auto sha=in.finish();if(sha!=argv[3])throw std::runtime_error("PARENT_RAW_SHA_MISMATCH");std::ofstream out(argv[2]);out<<"{\"status\":\"EXACT_SOURCE_ROW_SMALL_POLYNOMIAL_POOLS_FULL_PARENT_RAW_SHA_STRICT_GZIP_VERIFIED\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"rows\":"<<words.size()<<",\"input_entries\":"<<inputentries<<",\"input_raw_sha256\":\""<<sha<<"\",\"input_raw_bytes\":"<<in.bytes()<<",\"all_source_known_unit_entries\":"<<sourceunits<<",\"source_small_entries_considered\":"<<smallentries<<",\"pool_limit\":48,\"max_unknown_degree\":24,\"max_unknown_terms\":512,\"pools\":[";bool firstrow=true;const char*names[3]={"k","tau","unused"};
 for(auto word:words){if(!firstrow)out<<",";firstrow=false;out<<"{\"row\":"<<word<<",\"entries\":[";bool first=true;for(auto&x:pools[word]){if(!first)out<<",";first=false;char*q=fmpq_get_str(nullptr,10,x.value.q),*N=fmpz_mpoly_get_str_pretty(x.value.n.p,names,CTX);out<<"{\"source_key\":"<<x.source<<",\"q\":\""<<q<<"\",\"N\":\""<<N<<"\",\"degree\":"<<x.degree<<",\"terms\":"<<x.terms<<",\"known_factor_powers\":[";for(size_t i=0;i<15;i++){if(i)out<<",";out<<x.value.e[i];}out<<"]}";flint_free(q);flint_free(N);}out<<"]}";}
 out<<"],\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<",\"scope\":\"Bounded actual source coefficient pools for localized row ideal exploration. Targets never become source generators. No unit combination, module membership or classification claim.\"}\n";std::cout<<"ROW_IDEAL_POOLS_COMPLETE\n";return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
