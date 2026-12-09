#include "7449_redundant_source_common.hpp"
#include <sstream>
int main(int argc,char**argv){try{
 if(argc!=7)return 2;initialize_known_unit_context();auto start=std::chrono::steady_clock::now();uint64_t row=std::stoull(argv[3]);auto virtualsource=read_redundant_source(argv[2],row,argv[6]);As4StrictGzipInput gz(argv[1]);DigestInput in(gz);uint32_t ns,nt;read_row_header(in,ns,nt);std::string prefix=argv[4];StreamWriter out(prefix+"_multipliers.bin.gz.incomplete");out.u32(0x41533456);out.u32(15);out.u32(0);out.u32(ns+nt);std::set<uint32_t>keys;uint64_t entries=0,checks=0,negatives=0;char buffer[65536];
 for(size_t j=0;j<ns+nt;j++){
  uint32_t key=r32(in),n=r32(in);if(!keys.insert(key).second)throw std::runtime_error("duplicate key");RatUnit actual;bool found=false;std::set<uint64_t>words;
  for(size_t i=0;i<n;i++){
   uint64_t word=r64(in);if(!words.insert(word).second)throw std::runtime_error("duplicate word");bool capture=word==row;std::string item;if(capture)item.append(reinterpret_cast<char*>(&word),8);
   auto u32=[&](){uint32_t v=r32(in);if(capture)item.append(reinterpret_cast<char*>(&v),4);return v;};
   auto copy=[&](size_t len){while(len){size_t take=std::min(len,sizeof(buffer));in.read(buffer,take);if(!in)throw std::runtime_error("truncated coefficient");if(capture)item.append(buffer,take);len-=take;}};
   copy(u32());copy(120);uint32_t terms=u32();for(size_t z=0;z<terms;z++){auto e=u32();if(e>>16)throw std::runtime_error("exponent");copy(u32());}entries++;
   if(capture){if(found)throw std::runtime_error("duplicate pivot");std::istringstream selected(item,std::ios::binary);auto value=readitem(selected);if(value.word!=row||selected.peek()!=std::char_traits<char>::eof())throw std::runtime_error("selected parse");actual=std::move(value.value);found=true;}
  }
  RatUnit lambda;if(found)lambda=divide_by_known_unit(actual,virtualsource.pivot);if(!cleared_zero({multiply(lambda,virtualsource.pivot),negate(actual)}))throw std::runtime_error("actual multiplier ZZ");checks++;
  if(j>=ns){auto bad=lambda;fmpz_mpoly_add_ui(bad.n.p,bad.n.p,1,CTX);if(cleared_zero({multiply(bad,virtualsource.pivot),negate(actual)}))throw std::runtime_error("actual target multiplier plusone accepted");negatives++;}
  R15RowColumn value;if(nonzero(lambda))value.emplace(row,std::move(lambda));write_row_column(out,key,value);if((j+1)%100==0)std::cout<<"MULTIPLIER_PREPASS_COLUMNS "<<j+1<<std::endl;
 }
 if(in.peek()!=std::char_traits<char>::eof())throw std::runtime_error("parent EOF CRC");auto inputsha=in.finish();if(inputsha!=argv[5])throw std::runtime_error("PARENT_RAW_SHA_MISMATCH");auto outputsha=out.close();std::filesystem::rename(prefix+"_multipliers.bin.gz.incomplete",prefix+"_multipliers.bin.gz");std::ofstream report(prefix+"_report.json");report<<"{\"status\":\"PASS_EXACT_ALL_ORIGINAL_SOURCE_TARGET_PIVOT_MULTIPLIERS_PARENT_ENTIRE_RAW_SHA_STRICT_GZIP_AND_ACTUAL_ZZ\",\"sources\":"<<ns<<",\"targets\":"<<nt<<",\"all_multiplier_ZZ_identities\":"<<checks<<",\"actual_target_multiplier_plusone_rejections\":"<<negatives<<",\"parent_raw_sha256\":\""<<inputsha<<"\",\"parent_raw_bytes\":"<<in.bytes()<<",\"virtual_source_raw_sha256\":\""<<virtualsource.raw_sha<<"\",\"multipliers_raw_sha256\":\""<<outputsha<<"\",\"multipliers_raw_bytes\":"<<out.bytes<<",\"seconds\":"<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<",\"scope\":\"Exact operator coefficients only. Full Gaussian forward and parent byte inverse pending.\"}\n";std::cout<<"EXACT_MULTIPLIER_PREPASS_COMPLETE\n";return 0;
}catch(const std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 1;}}
