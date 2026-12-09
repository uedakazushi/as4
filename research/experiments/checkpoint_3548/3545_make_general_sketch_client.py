from pathlib import Path
s=Path('work/3542_global_weight_dense_projection.cpp').read_text();s=s.replace('#include <random>','#include <random>\n#include <array>')
s=s.replace('int selectedGroup=-1;','int selectedGroup=-1;std::vector<int> targetgroups;')
s=s.replace('if(selectedGroup>=0&&selectedGroup!=int(j-ns0))throw std::runtime_error("multiple target groups in one weight");selectedGroup=j-ns0;','if(si==0)targetgroups.push_back(j-ns0);selectedGroup=j-ns0;')
s=s.replace('if(selectedGroup<0||nt!=tshifts.size())','if(selectedGroup<0||nt!=targetgroups.size()*tshifts.size())').replace('nt0=1;','nt0=targetgroups.size();')
a=s.index(' uint32_t nr=rows.size();');b=s.index(' std::cout<<"DENSE_PROJECTION_READY',a)
s=s[:a]+''' uint32_t nr=rows.size();rows.clear();rows.shrink_to_fit();uint32_t sample=std::min(nr,ns*3/2+64);std::mt19937_64 rng(3545+weight+6*degree);std::vector<std::array<uint32_t,3>>buckets(nr),multipliers(nr);for(uint32_t r=0;r<nr;r++)for(int a=0;a<3;a++){buckets[r][a]=rng()%sample;multipliers[r][a]=rng()%(p-1)+1;}
 nmod_mat_t M;nmod_mat_init(M,sample,ns+nt,p);for(uint32_t j=0;j<ns+nt;j++)for(auto[r,c]:*cols[j])for(int a=0;a<3;a++){uint32_t value=uint64_t(c)*multipliers[r][a]%p;auto&entry=nmod_mat_entry(M,buckets[r][a],j);entry+=value;if(entry>=p)entry-=p;}
 std::ofstream sketch(std::string(argv[2])+"_sketch_rows.txt");sketch<<p<<" "<<nr<<" "<<sample<<"\\n";for(uint32_t r=0;r<nr;r++){sketch<<rowkeys[r];for(int a=0;a<3;a++)sketch<<" "<<buckets[r][a]<<" "<<multipliers[r][a];sketch<<"\\n";}sketch.close();
 std::ofstream tg(std::string(argv[2])+"_target_groups.txt");for(auto g:targetgroups)tg<<g<<" ";tg<<"\\n";
 nmod_mat_t ORIGINAL;nmod_mat_init_set(ORIGINAL,M);
'''+s[b:]
# Export a nonzero square minor for a future exact QQ Dixon solve.
anchor=' uint32_t candidates=0,verified=0;'
block=''' nmod_mat_t TR;nmod_mat_init(TR,srank,sample,p);uint32_t cc=0;std::vector<uint32_t>sourcepivots;for(auto col:pivot)if(col<ns){sourcepivots.push_back(col);for(uint32_t r=0;r<sample;r++)nmod_mat_entry(TR,cc,r)=nmod_mat_entry(ORIGINAL,r,col);cc++;}slong rr=nmod_mat_rref(TR);if(rr!=srank)throw std::runtime_error("source square minor rank mismatch");std::vector<uint32_t>independentrows;uint32_t ccol=0;for(slong r=0;r<rr;r++){while(ccol<sample&&!nmod_mat_entry(TR,r,ccol))ccol++;independentrows.push_back(ccol++);}
 std::ofstream minor(std::string(argv[2])+"_square_selection.txt");minor<<p<<" "<<srank<<" "<<nt<<"\\n";for(auto col:sourcepivots)minor<<sourcekeys[col]<<" ";minor<<"\\n";for(auto r:independentrows)minor<<r<<" ";minor<<"\\n";for(auto g:targetgroups)minor<<g<<" ";minor<<"\\n";nmod_mat_clear(TR);nmod_mat_clear(ORIGINAL);
'''
s=s.replace(anchor,block+anchor)
Path('work/3545_global_weight_sketch_projection.cpp').write_text(s)
