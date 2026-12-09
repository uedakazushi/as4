from pathlib import Path
p=Path('work/6816_exact_gcd_cancelled_three_row_reduction.cpp').read_text().replace('#include "6798_thirteen_unit_QQ_row_span.hpp"','#include "6798_thirteen_unit_QQ_row_span.hpp"\n#include "6837_exact_R_determinant.hpp"')
p=p.replace('std::array<uint64_t,2>keep{};std::array<RatUnit,2>rho;','std::vector<uint64_t>keep;std::vector<RatUnit>rho;')
a=p.index(' auto minor=');b=p.index('  for(auto&a:ell)',a)
p=p[:a]+r''' auto attempt=[&](const std::vector<uint64_t>&r,const std::vector<uint32_t>&anchors){Relation result;size_t n=r.size();std::vector<RatUnit>ell;for(size_t omitted=0;omitted<n;omitted++){std::vector<std::vector<RatUnit>>matrix;for(size_t i=0;i<n;i++)if(i!=omitted){std::vector<RatUnit>row;for(auto j:anchors)row.push_back(value(j,r[i]));matrix.push_back(std::move(row));}RatUnit d=exact_determinant_R(std::move(matrix));ell.push_back(omitted%2?negate(d):d);}Pol common;
'''+p[b:]
p=p.replace('int d=-1;for(int i:{2,0,1})if(known_unit(ell[i])){d=i;break;}','int d=known_unit(ell.back())?int(n-1):-1;if(d<0)for(size_t i=0;i<n;i++)if(known_unit(ell[i])){d=i;break;}',1)
p=p.replace('size_t index=0;for(int i=0;i<3;i++)if(i!=d){result.keep[index]=r[i];result.rho[index]=negate(divide_by_known_unit(ell[i],ell[d]));index++;}','for(size_t i=0;i<n;i++)if(i!=size_t(d)){result.keep.push_back(r[i]);result.rho.push_back(negate(divide_by_known_unit(ell[i],ell[d])));}',1)
p=p.replace('k<2','k<result.keep.size()')
a=p.index(' for(uint32_t id=0;id<ng;id++){');b=p.index('\n std::string extra;',a)
p=p[:a]+r''' for(uint32_t id=0;id<ng;id++){uint32_t size;groups>>size;if(size<2||size>6)throw std::runtime_error("bounded support2..6 required");std::vector<uint64_t>rows(size);std::vector<uint32_t>anchors(size-1);for(auto&r:rows)groups>>r;std::set<uint32_t>anchor_keys;for(auto&j:anchors){uint32_t key;groups>>key;if(!position.count(key)||position[key]>=ns||!anchor_keys.insert(key).second)throw std::runtime_error("distinct source-only anchors required");j=position[key];}if(!groups)throw std::runtime_error("short candidate");std::set<uint64_t>unique(rows.begin(),rows.end());if(unique.size()!=rows.size())throw std::runtime_error("duplicate rows");for(auto r:rows)if(!allrows.count(r))throw std::runtime_error("word missing");if(!std::all_of(rows.begin(),rows.end(),[&](uint64_t r){return active.count(r);})){skipped++;continue;}
  Relation result=attempt(rows,anchors);if(result.valid){drops.insert(result.drop);active.erase(result.drop);std::cout<<"EXACT_SPARSE_ROW_CERTIFIED candidate "<<id<<" support "<<size<<" drop "<<result.drop<<" all_columns "<<result.checked_columns<<" seconds "<<elapsed()<<std::endl;}else{rejected++;std::cout<<"FINITE_SPARSE_RELATION_REJECTED candidate "<<id<<" support "<<size<<" reason "<<result.reason<<" seconds "<<elapsed()<<std::endl;}relations.push_back(std::move(result));}
'''+p[b:]
# Report serialization uses the actual support length rather than fixed triples.
p=p.replace('candidate_triples','candidate_sparse_relations').replace('PASS_EXACT_GCD_CANCELLED_THREE_ROW_REDUCTION_PARTIAL_NOT_GLOBAL_NECESSITY','PASS_EXACT_GCD_CANCELLED_SPARSE_ROW_REDUCTION_PARTIAL_NOT_GLOBAL_NECESSITY').replace('PASS_EXACT_THREE_ROW_REDUCTION','PASS_EXACT_SPARSE_ROW_REDUCTION')
p=p.replace('r.keep[0]<<","<<r.keep[1]','r.keep[0]',1) if False else p
needle='<<r.keep[0]<<","<<r.keep[1]<<"],\\"rho\\":[";for(size_t k=0;k<result.keep.size();k++)'
replacement=';for(size_t h=0;h<r.keep.size();h++)report<<(h?",":"")<<r.keep[h];report<<"],\\"rho\\":[";for(size_t k=0;k<r.keep.size();k++)'
assert needle in p;p=p.replace(needle,replacement,1)
p=p.replace('Exact augmented row syzygies verified after polynomial gcd cancellation','Exact support2..6 augmented row syzygies verified after exact Bareiss determinants and polynomial gcd cancellation')
Path('work/6837_exact_general_sparse_row_reduction.cpp').write_text(p)
