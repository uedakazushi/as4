from pathlib import Path
s=Path('work/6888_exact_dual_row_unitizer_scan.cpp').read_text()
a=s.index(' struct Pool{')
s=s[:a]+r'''
 const RatUnit zero;auto value=[&](uint32_t j,uint64_t r)->const RatUnit&{auto it=cols[j].find(r);return it==cols[j].end()?zero:it->second;};
 std::vector<uint64_t>cm(ns,0);for(uint32_t j=0;j<ns;j++)for(auto&[r,a]:cols[j])cm[j]+=fmpz_mpoly_length(a.n.p,CTX);
 std::vector<std::tuple<uint64_t,uint32_t,uint64_t>>ordinary;for(uint32_t j=0;j<ns;j++)for(auto&[r,a]:cols[j])if(known_unit(a))ordinary.emplace_back((cm[j]-1)*(rowmass[r]-1),j,r);std::sort(ordinary.begin(),ordinary.end());size_t best_ordinary=SIZE_MAX,ordinary_tried=0;uint32_t best_source=0;uint64_t best_row=0;
 for(auto[cost,j,dest]:ordinary){if(ordinary_tried>=32||elapsed()>budget/2)break;size_t total=0;for(uint32_t t=ns;t<cols.size();t++){RatUnit mult=divide_by_known_unit(value(t,dest),value(j,dest));for(auto r:allrows)if(r!=dest){RatUnit out=add_or_subtract(value(t,r),multiply(mult,value(j,r)),true);total+=fmpz_mpoly_length(out.n.p,CTX);}}if(total<best_ordinary){best_ordinary=total;best_source=keys[j];best_row=dest;}ordinary_tried++;}
 std::cout<<"ORDINARY_UNIT_PREVIEW candidates "<<ordinary.size()<<" tried "<<ordinary_tried<<" best_target_terms "<<best_ordinary<<" source "<<best_source<<" row "<<best_row<<" seconds "<<elapsed()<<std::endl;
''' +s[a:]
s=s.replace('size_t tried=0,found=0;','size_t tried=0,found=0,best_dual=SIZE_MAX;')
a=s.index('std::string name=prefix+');b=s.index('std::ofstream report(name+',a)
s=s[:a]+r'''std::map<uint64_t,RatUnit>alpha;for(size_t i=0;i<pool.entries.size();i++)if(nonzero(w.source_weights[i]))alpha.emplace(words[pool.entries[i].key],w.source_weights[i]);RatUnit unit;for(auto&[r,a]:alpha)unit=add_or_subtract(unit,multiply(a,value(pool.j,r)),false);if(!known_unit(unit))throw std::runtime_error("dual preview no unit");
 size_t total=0;std::map<uint64_t,size_t>removable;for(auto&[r,a]:alpha)removable[r]=0;for(uint32_t t=ns;t<cols.size();t++){RatUnit combined;for(auto&[r,a]:alpha)combined=add_or_subtract(combined,multiply(a,value(t,r)),false);RatUnit mult=divide_by_known_unit(combined,unit);for(auto r:allrows){RatUnit out=add_or_subtract(value(t,r),multiply(mult,value(pool.j,r)),true);size_t nn=fmpz_mpoly_length(out.n.p,CTX);total+=nn;if(removable.count(r))removable[r]+=nn;}}
 uint64_t dest=alpha.begin()->first;for(auto&[r,m]:removable)if(m>removable[dest])dest=r;total-=removable[dest];best_dual=std::min(best_dual,total);std::string name=prefix+"_candidate_"+std::to_string(found);std::ofstream weights(name+"_weights.txt");weights<<keys[pool.j]<<" "<<w.monomial<<" "<<w.nonzero_weights<<"\n";for(auto&[r,a]:alpha){weights<<r<<" "<<unit_qq_string(a);for(auto e:a.e)weights<<" "<<e;weights<<"\n";}weights.close();
''' +s[b:]
s=s.replace('<<",\\\"weights\\\":\\\""','<<",\\\"preview_target_terms\\\":"<<total<<",\\\"weights\\\":\\\""')
s=s.replace('<<" seconds "<<elapsed()<<std::endl;if(++found>=4)break;','<<" target_terms "<<total<<" best "<<best_dual<<" seconds "<<elapsed()<<std::endl;if(++found>=32)break;')
s=s.replace('<<",\\\"seconds\\\":"<<elapsed()', '<<",\\\"best_ordinary_target_terms\\\":"<<best_ordinary<<",\\\"best_ordinary_source\\\":"<<best_source<<",\\\"best_ordinary_row\\\":"<<best_row<<",\\\"ordinary_tried\\\":"<<ordinary_tried<<",\\\"best_dual_target_terms\\\":"<<best_dual<<",\\\"seconds\\\":"<<elapsed()')
Path('work/6894_combined_pivot_preview.cpp').write_text(s)
