from pathlib import Path
import json
p=json.load(open('work/6883_higher_sample_actual_sparse_row_reduction_report.json'))
r=p['relations_in_deletion_order'][0];assert r['valid'] and r['all_augmented_columns_independent_ZZ_checked']==679
lines=[str(len(r['retained_rows'])+1),str(r['deleted_row'])]
for row,a in zip(r['retained_rows'],r['rho']):lines += [str(row),a['QQscalar'],a['unknown_numerator'],' '.join(map(str,a['known_factor_powers']))]
Path('work/6885_literal_transported_relation.txt').write_text('\n'.join(lines)+'\n')
s=Path('work/6852_exact_large_sparse_row_reduction.cpp').read_text()
a=s.index('std::vector<RatUnit>ell;');b=s.index('  for(uint32_t j=0;j<cols.size();j++){const RatUnit&actual',a)
s=s[:a]+'''result.drop=r[0];result.common_factor="PREVIOUSLY_CANCELLED_EXACT_RELATION_LITERAL_REPLAY";
  for(size_t i=1;i<n;i++){std::string q,num;groups>>q>>num;RatUnit a;if(fmpq_set_str(a.q,q.c_str(),10))throw std::runtime_error("literal QQ");fmpq_canonicalise(a.q);a.n=parse_polynomial(num.c_str());for(auto&e:a.e)groups>>e;if(!groups)throw std::runtime_error("literal rho short");normalize(a);result.keep.push_back(r[i]);result.rho.push_back(std::move(a));}
'''+s[b:]
a=s.index(' for(uint32_t id=0;id<ng;id++)');b=s.index('\n std::string extra;',a)
s=s[:a]+''' for(uint32_t id=0;id<ng;id++){uint32_t size;groups>>size;if(size<2||size>13)throw std::runtime_error("support bounds");std::vector<uint64_t>rows(size);groups>>rows[0];std::streampos start=groups.tellg();for(size_t i=1;i<size;i++){std::string q,num;groups>>rows[i]>>q>>num;int64_t e;for(size_t h=0;h<SF.size();h++)groups>>e;}groups.seekg(start);for(auto r:rows)if(!active.count(r))throw std::runtime_error("literal relation row missing");std::vector<uint32_t>anchors;Relation result=attempt(rows,anchors);if(!result.valid)throw std::runtime_error(result.reason);drops.insert(result.drop);active.erase(result.drop);relations.push_back(std::move(result));}
'''+s[b:]
# Input grammar starts number of relations, then support, drop, followed by keep and rho records.
s=s.replace('std::string q,num;groups>>q>>num;RatUnit a;','uint64_t literal_row;std::string q,num;groups>>literal_row>>q>>num;if(literal_row!=r[i])throw std::runtime_error("row replay mismatch");RatUnit a;',1)
Path('work/6885_literal_transported_relation.txt').write_text('1\n'+Path('work/6885_literal_transported_relation.txt').read_text())
s=s.replace('PASS_EXACT_GCD_CANCELLED_SPARSE_ROW_REDUCTION_PARTIAL_NOT_GLOBAL_NECESSITY','PASS_EXACT_LITERAL_TRANSPORTED_ROW_RELATION_ALL_CURRENT_AUGMENTED_COLUMNS_NOT_GLOBAL_NECESSITY')
s=s.replace('source_only_anchor_minors', 'inherited_source_only_anchor_minors_no_new_minors_computed')
s=s.replace('Exact support2..13 augmented row syzygies verified after exact Bareiss determinants and polynomial gcd cancellation and known-unit row elimination only.', 'Previously proved literal row relation replayed after Gaussian column operations. Every current source and target column independently ZZ checked with actual target coordinate plus one negative. Drop coefficient is one; no new determinant or unknown division performed.')
Path('work/6885_exact_literal_row_relation_replay.cpp').write_text(s)
