from pathlib import Path
import json
s=Path('work/7206_small_support_R15_exact_row_certificate.cpp').read_text();a=s.index('std::ifstream cand(argv[2]);');b=s.index('As4GzipInput in(argv[1]);uint32_t n2,t2;',a)
load=r'''std::ifstream literal(argv[2]);size_t count;literal>>count;std::vector<Relation>R(count);std::set<uint64_t>allwords;uint32_t ns=0,nt=0;for(auto&r:R){size_t n;uint64_t drop;literal>>n>>drop;if(n<2)throw std::runtime_error("support");r.words.resize(n);r.ell.resize(n);std::set<uint64_t>seen;bool found=false;for(size_t i=0;i<n;i++){std::string q,N;literal>>r.words[i]>>q>>N;if(!seen.insert(r.words[i]).second)throw std::runtime_error("duplicate row");auto&a=r.ell[i];a.n=parse_polynomial(N.c_str());if(fmpq_set_str(a.q,q.c_str(),10))throw std::runtime_error("QQ literal");fmpq_canonicalise(a.q);for(auto&e:a.e)literal>>e;normalize(a);if(r.words[i]==drop){r.drop=i;found=true;}allwords.insert(r.words[i]);}if(!literal||!found||!nonzero(r.ell[r.drop]))throw std::runtime_error("literal drop");r.unit=known_unit(r.ell[r.drop]);}std::string extra;if(literal>>extra)throw std::runtime_error("extra literal tokens");
'''
s=s[:a]+load+s[b:];s=s.replace('if(n2!=ns||t2!=nt)throw std::runtime_error("headerchange");','ns=n2;nt=t2;');Path('work/7209_R15_literal_augmented_row_certificate.cpp').write_text(s)
# Known unit pair relations are rechecked on this actual child, not inferred from finite ranks.
base=[[(8606711809,'1'),(8858374144,'-1')],[(5100273664,'tau'),(8875147264,'-k')],[(4328521729,'1'),(4580184064,'-1')]];props=json.load(open('work/7208_low_degree_modular_row_proposals.json'))['records'];lines=['6']
for terms in base:
 lines.append(f'{len(terms)} {terms[0][0]}')
 for w,N in terms:lines.append(f'{w} 1 {N} '+' '.join(['0']*15))
for r in props:
 r=r['exact_source_anchor_proposal'];assert r;idx=1 if len(r['rows'])==10 else 0;lines.append(f'{len(r["rows"])} {r["rows"][idx]}')
 for word,N in zip(r['rows'],r['coefficients']):lines.append(f'{word} 1 {N.replace(" ","")} '+' '.join(['0']*15))
Path('work/7209_actual_six_literal_row_relations.txt').write_text('\n'.join(lines)+'\n')
