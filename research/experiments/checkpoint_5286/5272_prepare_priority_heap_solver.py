from pathlib import Path
s=Path('work/5267_ZZpoly_localized_univariate.cpp').read_text().replace('#include <vector>','#include <vector>\n#include <queue>\n#include <functional>')
needle='while(seconds()<budget){'
setup='''using Item=std::tuple<uint64_t,slong,slong,uint32_t,uint64_t,uint64_t>;
 std::priority_queue<Item,std::vector<Item>,std::greater<Item>> heap;std::vector<uint64_t>version(cols.size(),0);int phase=0;
 auto offer=[&](uint32_t j){if(j>=ns||!cols[j]||cols[j]->empty())return;bool found=false;Item best;
 for(auto&[r,v]:*cols[j]){slong degree=fmpz_poly_degree(v.p);if(phase==0&&degree!=0)continue;if(phase==1&&!unit(v))continue;uint64_t cost=uint64_t(cols[j]->size()-1)*uint64_t(rows[r].size()-1);Item item={cost,degree,fmpz_poly_length(v.p),j,vkeys[r],version[j]};if(!found||item<best){found=true;best=item;}}if(found)heap.push(best);};
 if(adaptive)for(uint32_t j=0;j<ns;j++)offer(j);
 '''
s=s.replace(needle,setup+needle)
a=s.index('if(adaptive){std::tuple');b=s.index('\n  else{',a)
s=s[:a]+'''if(adaptive){while(true){while(!heap.empty()){auto item=heap.top();heap.pop();pc=std::get<3>(item);if(std::get<5>(item)!=version[pc]||!cols[pc])continue;pr=ids.at(std::get<4>(item));if(!cols[pc]->count(pr))continue;picked=true;break;}if(picked||phase==1)break;phase=1;for(uint32_t j=0;j<ns;j++)offer(j);}}'''+s[b:]
s=s.replace('primitive(c);\n  }','primitive(c);version[j]++;if(adaptive)offer(j);\n  }')
s=s.replace('cols[pc].reset();bool all=true','cols[pc].reset();version[pc]++;bool all=true')
s=s.replace('EXACT_LOCALIZED_QQ_ZZPOLY_UNIVARIATE','EXACT_LOCALIZED_QQ_HEAP_UNIVARIATE')
Path('work/5272_heap_localized_univariate.cpp').write_text(s)
