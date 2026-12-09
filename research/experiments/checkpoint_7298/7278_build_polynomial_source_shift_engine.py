from pathlib import Path
src=Path('work/7270_sampled_source_fill_R15_batch_prefix.cpp').read_text()
header=r'''
// Virtual monomial multiples are only search columns. Their weights are summed
// for each original source before the replacement determinant is tested.
inline RowMonomialWitness bounded_polynomial_source_shift(const std::vector<RowEntry>&entries){
 RowMonomialWitness none;if(entries.size()>32)return none;std::vector<RowEntry>v;std::vector<size_t>origin;std::vector<RatUnit>shifts;
 for(size_t i=0;i<entries.size();i++)for(const char*text:{"1","k","tau"}){auto m=from_polynomial(parse_polynomial(text));RowEntry e=entries[i];fmpz_mpoly_mul(e.value.n.p,e.value.n.p,parse_polynomial(text).p,CTX);v.push_back(std::move(e));origin.push_back(i);shifts.push_back(std::move(m));}
 if(numerator_monomials(v).size()>512)return none;auto w=exact_row_monomial_span(v);if(!w.found)return none;RowMonomialWitness out=w;out.source_weights.assign(entries.size(),RatUnit());out.coefficients.assign(entries.size(),RatUnit());
 for(size_t i=0;i<v.size();i++)if(nonzero(w.source_weights[i]))out.source_weights[origin[i]]=add_or_subtract(out.source_weights[origin[i]],multiply(w.source_weights[i],shifts[i]),false);
 out.nonzero_weights=0;bool determinant=false;std::vector<RatUnit>terms;RatUnit sum;
 for(size_t i=0;i<entries.size();i++)if(nonzero(out.source_weights[i])){out.nonzero_weights++;out.coefficients[i]=out.source_weights[i];out.negative_entry_index=i;determinant=determinant||known_unit(out.source_weights[i]);sum=add_or_subtract(sum,multiply(out.source_weights[i],entries[i].value),false);}
 if(!determinant)return none;Pol mon;fmpz_t one;fmpz_init(one);fmpz_one(one);ulong ex[3]={out.monomial&255,out.monomial>>8,0};fmpz_mpoly_set_coeff_fmpz_ui(mon.p,one,ex,CTX);fmpz_clear(one);if(!same_canonical(sum,from_polynomial(mon)))throw std::runtime_error("aggregated polynomial source shift identity failed");return out;
}
inline std::string polynomial_completion_witness_json(uint64_t word,const std::vector<RowEntry>&entries,const RowMonomialWitness&w){std::ostringstream out;out<<"{\"word_row\":"<<word<<",\"target_parameter_monomial_packed\":"<<w.monomial<<",\"nonzero_aggregated_source_weights\":"<<w.nonzero_weights<<",\"aggregated_actual_row_identity_verified\":true,\"weights\":[";bool first=true;for(size_t i=0;i<entries.size();i++)if(nonzero(w.source_weights[i])){if(!first)out<<",";first=false;out<<"{\"source_key\":"<<entries[i].key<<",\"q\":\""<<unit_qq_string(w.source_weights[i])<<"\",\"unknown_numerator\":\""<<numerator_string(w.source_weights[i])<<"\",\"known_unit\":"<<(known_unit(w.source_weights[i])?"true":"false")<<",\"powers\":[";for(size_t j=0;j<SF.size();j++)out<<(j?",":"")<<w.source_weights[i].e[j];out<<"]}";}out<<"]}";return out.str();}
'''
Path('work/7278_polynomial_source_shift_completion.hpp').write_text('#pragma once\n'+header)
src=src.replace('#include "7249_batch_hash_writer.hpp"','#include "7249_batch_hash_writer.hpp"\n#include "7278_polynomial_source_shift_completion.hpp"')
src=src.replace('Weight w;std::string qq;weights>>w.key>>qq;for(auto&e:w.alpha.e)weights>>e;fmpz_mpoly_one(w.alpha.n.p,CTX);','Weight w;std::string qq,num;weights>>w.key>>qq;for(auto&e:w.alpha.e)weights>>e;weights>>num;w.alpha.n=parse_polynomial(num.c_str());')
src=src.replace('!known_unit(w.alpha)||!sourcepos.count(w.key)','!nonzero(w.alpha)||!sourcepos.count(w.key)')
src=src.replace('if(mass>=largest){largest=mass;unitizer_pc=w.j;}','if(known_unit(w.alpha)&&mass>=largest){largest=mass;unitizer_pc=w.j;}')
src=src.replace('RatUnit term=it->second;fmpq_mul(term.q,term.q,w.alpha.q);fmpq_neg(term.q,term.q);for(size_t i=0;i<SF.size();i++)term.e[i]+=w.alpha.e[i];identity.push_back(std::move(term));','identity.push_back(negate(multiply(w.alpha,it->second)));')
src=src.replace('auto w=exact_row_monomial_span(wentries);tried++;if(!w.found)continue;','auto w=exact_row_monomial_span(wentries);tried++;if(!w.found)w=bounded_polynomial_source_shift(wentries);if(!w.found)continue;')
src=src.replace('if(cm[j]>=largest){largest=cm[j];dest=j;}','if(known_unit(w.source_weights[i])&&cm[j]>=largest){largest=cm[j];dest=j;}')
src=src.replace('for(auto e:best_witness.source_weights[i].e)weights<<" "<<e;weights<<"\\n";','for(auto e:best_witness.source_weights[i].e)weights<<" "<<e;std::string num=numerator_string(best_witness.source_weights[i]);num.erase(std::remove_if(num.begin(),num.end(),[](unsigned char c){return std::isspace(c);}),num.end());weights<<" "<<num<<"\\n";')
src=src.replace('row_witness_json(wordkeys[best_row],best_entries,best_witness)','polynomial_completion_witness_json(wordkeys[best_row],best_entries,best_witness)')
# Every supplied original key must occur once, including non-destination keys.
src=src.replace('struct Weight{uint32_t key,j;RatUnit alpha;};','struct Weight{uint32_t key,j;RatUnit alpha;};std::set<uint32_t>unique_weight_keys;')
src=src.replace('fmpq_canonicalise(w.alpha.q);w.j=sourcepos.at(w.key);','fmpq_canonicalise(w.alpha.q);if(!unique_weight_keys.insert(w.key).second)throw std::runtime_error("duplicate original source weight must be aggregated");w.j=sourcepos.at(w.key);')
Path('work/7278_polynomial_source_shift_R15_batch_prefix.cpp').write_text(src)
print('BUILT_SOURCE_POLYNOMIAL_SHIFT_EXTENSION_UNTESTED')
