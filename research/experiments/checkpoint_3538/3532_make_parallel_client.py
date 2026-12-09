from pathlib import Path
s=Path('work/3531_global_polynomial_unit_elimination.cpp').read_text().replace('#include <algorithm>','#include <algorithm>\n#include <omp.h>')
s=s.replace('auto enqueue=[&]', 'auto enqueue=[&]')
start=s.index('for(uint32_t j=0;j<ns;j++)enqueue(j);');end=start+len('for(uint32_t j=0;j<ns;j++)enqueue(j);')
s=s[:start]+'''std::vector<std::tuple<uint32_t,uint64_t,uint32_t>> replay;std::unordered_map<uint32_t,uint32_t> sourceindex;for(uint32_t j=0;j<ns;j++)sourceindex[sourcekeys[j]]=j;
 if(argc>5){std::ifstream q(argv[5]);uint32_t pp,n;q>>pp>>n;if(pp!=p)throw std::runtime_error("replay prime mismatch");for(uint32_t k=0;k<n;k++){uint32_t c,a;uint64_t r;q>>c>>r>>a;replay.emplace_back(c,r,a);}}
 size_t replaypos=0;bool heapready=replay.empty();if(heapready)for(uint32_t j=0;j<ns;j++)enqueue(j);
'''+s[end:]
a=s.index('while(!heap.empty()){');b=s.index('auto pivot=std::move(cols[j]);',a)
s=s[:a]+'''while(true){
  if(!heapready&&replaypos==replay.size()){heapready=true;for(uint32_t j=0;j<ns;j++)enqueue(j);std::cout<<"CPP_REPLAY_COMPLETE "<<replaypos<<" seconds "<<seconds()<<std::endl;}
  if(heapready&&heap.empty())break;
  if(seconds()-eliminationstart>budget){reason="TIME_BUDGET";break;}
  uint32_t j,r;bool replaying=replaypos<replay.size();
  if(replaying){auto[ck,rk,expected]=replay[replaypos++];j=sourceindex.at(ck);r=rowids.at(rk);if(!cols[j]||!nmod_mpoly_is_ui(cols[j]->at(r).a,CTX)||nmod_mpoly_get_ui(cols[j]->at(r).a,CTX)!=expected)throw std::runtime_error("replay constant pivot mismatch");}
  else{auto item=heap.top();heap.pop();auto[cls,cost,ver,jj,key,rr]=item;j=jj;r=rr;if(!cols[j]||versions[j]!=ver)continue;auto fresh=best(j);if(std::get<0>(fresh)>=2)continue;if(fresh!=item){heap.push(fresh);continue;}}
  '''+s[b:]
a=s.index('for(auto k:others){if(!cols[k])continue;Col&col=*cols[k];');b=s.index('pivots.emplace_back',a)
s=s[:a]+'''std::vector<std::vector<uint32_t>> added(others.size()),removed(others.size());uint64_t newproducts=0;
  #pragma omp parallel for schedule(dynamic,1) num_threads(3) reduction(+:newproducts) if(others.size()>8)
  for(size_t oi=0;oi<others.size();oi++){auto k=others[oi];if(!cols[k])continue;Col&col=*cols[k];Poly factor(col.at(r));for(auto&entry:*pivot){uint32_t rr=entry.first;Poly product;nmod_mpoly_mul(product.a,factor.a,entry.second.a,CTX);newproducts++;auto it=col.find(rr);if(it==col.end()){nmod_mpoly_neg(product.a,product.a,CTX);if(!nmod_mpoly_is_zero(product.a,CTX)){col.emplace(rr,std::move(product));added[oi].push_back(rr);}}else{nmod_mpoly_sub(it->second.a,it->second.a,product.a,CTX);if(nmod_mpoly_is_zero(it->second.a,CTX)){col.erase(it);removed[oi].push_back(rr);}}}versions[k]++;}
  products+=newproducts;updates+=others.size();for(size_t oi=0;oi<others.size();oi++){auto k=others[oi];for(auto rr:added[oi])rows[rr].insert(k);for(auto rr:removed[oi])rows[rr].erase(k);}if(heapready)for(auto k:others)enqueue(k);
  '''+s[b:]
a=s.index('std::cout<<"CPP_UNIT_FINAL');s=s[:a]+'''std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);auto w32=[&](uint32_t a){state.write((char*)&a,4);};auto w64=[&](uint64_t a){state.write((char*)&a,8);};uint32_t active=0;for(uint32_t j=0;j<ns;j++)if(cols[j])active++;w32(0x4153344D);w32(p);w32(active);w32(nt);
 for(uint32_t j=0;j<ns+nt;j++){if(!cols[j])continue;w32(sourcekeys[j]);w32(cols[j]->size());for(auto&entry:*cols[j]){w64(rowkeys[entry.first]);slong length=nmod_mpoly_length(entry.second.a,CTX);w32(length);for(slong k=0;k<length;k++){ulong e[3];nmod_mpoly_get_term_exp_ui(e,entry.second.a,k,CTX);if(e[0]>=256||e[1]>=256||e[2]>=256)throw std::runtime_error("checkpoint exponent exceeds byte format");w32(e[0]|(e[1]<<8)|(e[2]<<16));w32(nmod_mpoly_get_term_coeff_ui(entry.second.a,k,CTX));}}}state.close();
 '''+s[a:]
Path('work/3532_global_polynomial_unit_parallel.cpp').write_text(s)
