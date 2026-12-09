from pathlib import Path
s=Path('work/5272_heap_localized_univariate.cpp').read_text()
s=s.replace('bool unit(const Pol&a){return one(badpart(a));}', '''static std::unordered_map<std::string,bool> unit_cache;
bool unit(const Pol&a){if(fmpz_poly_degree(a.p)==0)return true;char* raw=fmpz_poly_get_str(a.p);std::string key(raw);flint_free(raw);auto it=unit_cache.find(key);if(it!=unit_cache.end())return it->second;bool yes=one(badpart(a));if(unit_cache.size()>100000)unit_cache.clear();unit_cache.emplace(std::move(key),yes);return yes;}''')
s=s.replace('int phase=0;','int phase=1;')
s=s.replace('if(!cols[pc]->count(pr))continue;picked=true;', '''if(!cols[pc]->count(pr))continue;uint64_t actualcost=uint64_t(cols[pc]->size()-1)*uint64_t(rows[pr].size()-1);if(actualcost!=std::get<0>(item)){offer(pc);continue;}picked=true;''')
s=s.replace('EXACT_LOCALIZED_QQ_HEAP_UNIVARIATE','EXACT_LOCALIZED_QQ_CACHED_ALLUNIT_HEAP')
Path('work/5278_cached_allunit_heap.cpp').write_text(s)
