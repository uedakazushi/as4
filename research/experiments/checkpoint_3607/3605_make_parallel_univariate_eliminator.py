from pathlib import Path
s=Path('work/3604_exact_univariate_fractionfree_elimination.cpp').read_text().replace('#include <stdexcept>','#include <stdexcept>\n#include <omp.h>')
s=s.replace('if(r32(f)!=0x4153345A)throw std::runtime_error("bad magic");r32(f);','uint32_t magic=r32(f);if(magic!=0x4153345A&&magic!=0x41533453)throw std::runtime_error("bad magic");r32(f);')
s=s.replace('for(uint32_t e=0;e<n;e++)fmpz_poly_set_coeff_si(p.p,e,ri64(f));','if(magic==0x4153345A){for(uint32_t e=0;e<n;e++)fmpz_poly_set_coeff_si(p.p,e,ri64(f));}else{std::string str(n,0);f.read(str.data(),n);if(!f||fmpz_poly_set_str(p.p,str.c_str()))throw std::runtime_error("invalid checkpoint polynomial");}')
a=s.index(' for(auto j:affected){');b=s.index(' if(partial)break;for(auto&',a)
new=''' struct Delta{std::vector<uint32_t>add,remove;bool divided=false;std::string factor,error;};std::vector<Delta>deltas(affected.size());
 #pragma omp parallel for schedule(dynamic,1) num_threads(4)
 for(size_t ai=0;ai<affected.size();ai++){auto j=affected[ai];if(j==pc)continue;auto&dd=deltas[ai];try{Col&c=*cols[j];Z a=c.at(pr),h=gcd(p,a),p1=divexact(p,h),a1=divexact(a,h);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
  for(auto&[r,v]:pivot){Z bb=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_poly_neg(bb.p,bb.p);if(nz(bb)){c.emplace(r,std::move(bb));dd.add.push_back(r);}}else{fmpz_poly_sub(it->second.p,it->second.p,bb.p);if(!nz(it->second)){c.erase(it);dd.remove.push_back(r);}}}
  if(c.count(pr))throw std::runtime_error("pivot row survived");if(!c.empty()){Z hh=c.begin()->second;for(auto&[r,v]:c){if(one(hh))break;hh=gcd(hh,v);}if(!one(hh)){if(fmpz_poly_degree(hh.p)>0){char*str=fmpz_poly_get_str(hh.p);dd.factor=str;flint_free(str);}for(auto&[r,v]:c)v=divexact(v,hh);dd.divided=true;}}
 }catch(const std::exception&e){dd.error=e.what();}}
 for(size_t ai=0;ai<affected.size();ai++){auto j=affected[ai];if(j==pc)continue;auto&dd=deltas[ai];if(!dd.error.empty())throw std::runtime_error(dd.error);for(auto r:dd.add)rows[r].insert(j);for(auto r:dd.remove)rows[r].erase(j);if(dd.divided)divisions++;if(!dd.factor.empty()&&nonconstantfactors.size()<100000)nonconstantfactors.push_back(std::move(dd.factor));updates++;}
'''
s=s[:a]+new+s[b:]
a=s.index('std::cout<<"EXACT_ZZ_ELL_FINAL')
s=s[:a]+'''std::ofstream state(std::string(argv[2])+"_state.bin",std::ios::binary);auto w32=[&](uint32_t x){state.write((char*)&x,4);};auto w64=[&](uint64_t x){state.write((char*)&x,8);};w32(0x41533453);w32(0);w32(ns);w32(nt);for(size_t j=0;j<cols.size();j++){w32(keys[j]);w32(cols[j]?cols[j]->size():0);if(cols[j])for(auto&[r,a]:*cols[j]){w64(vkeys[r]);char*ss=fmpz_poly_get_str(a.p);std::string str(ss);flint_free(ss);w32(str.size());state.write(str.data(),str.size());}}state.close();if(!state)throw std::runtime_error("checkpoint write failed");
'''+s[a:]
s=s.replace('EXACT_ZZ_ELL_LOADED','PARALLEL_EXACT_ZZ_ELL_LOADED').replace('EXACT_ZZ_ELL_FINAL','PARALLEL_EXACT_ZZ_ELL_FINAL')
Path('work/3605_parallel_univariate_fractionfree.cpp').write_text(s)
