#define main as4_unused_coefficient_transport_main
#include "8009_transport_second_unit_combination.cpp"
#undef main
Column literal(const char*path,const char*sha,uint32_t&key){
 ActualInput in(path);if(in.version!=21||in.ns||in.nt!=1)throw std::runtime_error("single derived source literal");
 uint64_t cells=0;auto c=in.read(key,cells);if(in.finish()!=sha)throw std::runtime_error("whole derived literal RAW");return c;
}
int main(int argc,char**argv){try{
 if(argc!=12)return 2;initialize_known_unit_context();auto a=scalars(argv[1],argv[2]),b=scalars(argv[3],argv[4]);uint32_t anchor=std::stoul(argv[9]),k0,k1;uint64_t row=std::stoull(argv[10]);
 auto P=literal(argv[5],argv[6],k0),Q=literal(argv[7],argv[8],k1);if(k0!=k1||!P.count(row)||!known_unit(P.at(row)))throw std::runtime_error("first actual source unit role");
 auto delta=add_or_subtract(a.at(anchor),b.at(anchor),true);if(!known_unit(delta))throw std::runtime_error("transport normalization requires a known unit coefficient");
 RatUnit mu;if(Q.count(row))mu=divide_by_known_unit(Q.at(row),P.at(row));
 std::set<uint64_t>words;for(auto&[w,x]:P)words.insert(w);for(auto&[w,x]:Q)words.insert(w);Column F;uint64_t checks=0,nn=0;std::vector<uint64_t>units;
 for(auto w:words){
  RatUnit value;if(Q.count(w))value=Q.at(w);if(P.count(w))value=add_or_subtract(value,multiply(mu,P.at(w)),true);
  value=divide_by_known_unit(value,delta);
  std::vector<RatUnit>sum;if(nonzero(value))sum.push_back(multiply(delta,value));if(Q.count(w))sum.push_back(negate(Q.at(w)));if(P.count(w))sum.push_back(multiply(mu,P.at(w)));
  if(!cleared_zero(sum))throw std::runtime_error("all actual transported full-source integer identities");checks++;
  if(nonzero(value)){if(known_unit(value))units.push_back(w);nn+=fmpz_mpoly_length(value.n.p,CTX);F.emplace(w,value);}
 }
 if(F.count(row))throw std::runtime_error("first Gauss coordinate must be zero");
 StreamWriter out(std::string(argv[11])+"_literal_source.bin.gz");out.u32(0x41533456);out.u32(21);out.u32(0);out.u32(1);writecol(out,anchor,F);auto sha=out.close();
 std::ofstream r(std::string(argv[11])+".json");r<<"{\"status\":\"PASS_ACTUAL_DERIVED_SOURCE_LITERAL_TRANSPORT_ALL_COMPONENTS_AFTER_FIRST_GAUSS_CONDITIONAL_ON_COMPLETED_FIRST_OPERATION\",\"source_anchor\":"<<anchor<<",\"rows\":"<<F.size()<<",\"numerator_terms\":"<<nn<<",\"exact_integer_component_checks\":"<<checks<<",\"literal_source_raw_sha256\":\""<<sha<<"\",\"known_unit_words\":[";
 for(size_t j=0;j<units.size();j++){if(j)r<<",";r<<units[j];}
 r<<"],\"no_unknown_polynomial_inverse\":true,\"second_source_operation_applied\":false}\n";return 0;
}catch(std::exception&e){std::cerr<<"ERROR "<<e.what()<<std::endl;return 2;}}
