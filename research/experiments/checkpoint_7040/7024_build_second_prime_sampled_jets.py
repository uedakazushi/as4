from pathlib import Path
s=Path('work/7022_multi_point_first_jet_diagnostics.cpp').read_text();s=s.replace('uint32_t r32(std::istream&f){','uint64_t AS4_RAW_POSITION=0;\nuint32_t r32(std::istream&f){',1).replace('return x;}uint64_t r64','AS4_RAW_POSITION+=4;return x;}uint64_t r64',1).replace('return x;}\nuint64_t power','AS4_RAW_POSITION+=8;return x;}\nuint64_t power',1)
s=s.replace('fmpz_t z;fmpz_init(z);','fmpz_t z;fmpz_init(z);struct Sample{size_t point;uint32_t key;uint64_t word,column_offset,entry_offset,value,dk,dt;};std::vector<Sample>samples;',1)
s=s.replace('uint32_t key=r32(input);if(!keys.insert(key).second)','uint64_t column_offset=AS4_RAW_POSITION;uint32_t key=r32(input);if(!keys.insert(key).second)',1)
s=s.replace('uint64_t word=r64(input);if(!position.count(word))','uint64_t entry_offset=AS4_RAW_POSITION;uint64_t word=r64(input);if(!position.count(word))',1)
s=s.replace('input.read(qs.data(),nq);uint64_t scalar;','input.read(qs.data(),nq);AS4_RAW_POSITION+=nq;uint64_t scalar;',1)
s=s.replace('input.read((char*)e.data(),104);if(!input)','input.read((char*)e.data(),104);AS4_RAW_POSITION+=104;if(!input)',1)
s=s.replace('input.read(text.data(),nc);if(!input','input.read(text.data(),nc);AS4_RAW_POSITION+=nc;if(!input',1)
needle='nmod_mat_entry(At[p]->m,id,j)=s*((et[p]*points[p].it%P+v[p]*u.lt)%P)%P;'
assert needle in s;s=s.replace(needle,needle+'if((j==0||j==ns)&&r==0)samples.push_back({p,key,word,column_offset,entry_offset,nmod_mat_entry(A[p]->m,id,j),nmod_mat_entry(Ak[p]->m,id,j),nmod_mat_entry(At[p]->m,id,j)});',1)
a=s.index(' report<<"],\\\"seconds')
s=s[:a]+r''' report<<"],\"sampled_actual_entry_jets\":[";for(size_t i=0;i<samples.size();i++){auto&v=samples[i];auto&pt=points[v.point];if(i)report<<",";report<<"{\"name\":\""<<pt.name<<"\",\"kappa_mod_p\":"<<pt.k<<",\"tau_mod_p\":"<<pt.t<<",\"key\":"<<v.key<<",\"word_row\":"<<v.word<<",\"column_raw_offset\":"<<v.column_offset<<",\"entry_raw_offset\":"<<v.entry_offset<<",\"value\":"<<v.value<<",\"kappa_derivative\":"<<v.dk<<",\"tau_derivative\":"<<v.dt<<"}";}
''' +s[a:]
Path('work/7024_second_prime_sampled_first_jets.cpp').write_text(s)
