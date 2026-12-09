from pathlib import Path
s=Path('work/3901_multivariate_fractionfree_discovery.cpp').read_text();s='#include <omp.h>\n'+s
old='void primitive(Col&c){if(c.empty())return;Pol h=c.begin()->second;for(auto&[r,a]:c){if(one(h))break;h=gcdp(h,a);}if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);}'
new='''void primitive(Col&c){if(c.empty())return;std::vector<const Pol*>co;co.reserve(c.size());for(auto&[r,a]:c)co.push_back(&a);std::sort(co.begin(),co.end(),[](auto a,auto b){auto na=nmod_mpoly_length(a->p,CTX),nb=nmod_mpoly_length(b->p,CTX);if(na!=nb)return na<nb;return nmod_mpoly_total_degree_si(a->p,CTX)<nmod_mpoly_total_degree_si(b->p,CTX);});Pol h=*co.front();for(auto a:co){if(one(h))break;h=gcdp(h,*a);}if(!one(h))for(auto&[r,a]:c)a=divexact(a,h);}'''
assert old in s;s=s.replace(old,new)
a=s.index('for(auto j:affected){if(j==pc)continue;');b=s.index('for(auto&[r,a]:pivot)rows[r].erase(pc);',a)
s=s[:a]+'''struct Delta{std::vector<uint32_t>add,remove;std::string error;};std::vector<Delta>deltas(affected.size());
  #pragma omp parallel for schedule(dynamic,1) num_threads(3)
  for(size_t ai=0;ai<affected.size();ai++){auto j=affected[ai];if(j==pc)continue;auto&dd=deltas[ai];try{Col&c=*cols[j];Pol a=c.at(pr),h=gcdp(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){nmod_mpoly_neg(b.p,b.p,CTX);if(nz(b)){c.emplace(r,std::move(b));dd.add.push_back(r);}}else{nmod_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second)){c.erase(it);dd.remove.push_back(r);}}}
   if(c.count(pr))throw std::runtime_error("pivot row survived");primitive(c);
  }catch(const std::exception&e){dd.error=e.what();}}
  for(size_t ai=0;ai<affected.size();ai++){auto j=affected[ai];auto&dd=deltas[ai];if(!dd.error.empty())throw std::runtime_error(dd.error);for(auto r:dd.add)rows[r].insert(j);for(auto r:dd.remove)rows[r].erase(j);}
  '''+s[b:]
Path('work/3907_parallel_multivariate_fractionfree.cpp').write_text(s)
print('PREPARED_CHEAP_GCD_PARALLEL_FF')
