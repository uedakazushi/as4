from pathlib import Path
s=Path('work/4427_source_surjection_degree_first.cpp').read_text()
s=s.replace('uint32_t pc=0,pr=0;bool picked=false;','uint32_t pc=0,pr=0;bool picked=false;std::vector<slong>coldegree(ns,0);for(uint32_t j=0;j<ns;j++)if(cols[j])for(auto&[r,v]:*cols[j])coldegree[j]=std::max(coldegree[j],fmpz_mpoly_total_degree_si(v.p,CTX));')
s=s.replace('if(degree&&picked&&std::get<0>(best)==0)continue;','')
s=s.replace('std::make_tuple(degree==0?0:1,cost,degree,terms,keys[j],vkeys[r])','std::make_tuple(int(coldegree[j]),cost,degree,terms,keys[j],vkeys[r])')
s=s.replace('slong d=fmpz_mpoly_total_degree_si(cols[j]->at(r).p,CTX);if(d<first)','slong d=coldegree[j];if(d<first)')
s=s.replace('std::make_tuple(fmpz_mpoly_total_degree_si(cols[a]->at(pr).p,CTX),cols[a]->size(),keys[a])<std::make_tuple(fmpz_mpoly_total_degree_si(cols[b]->at(pr).p,CTX),cols[b]->size(),keys[b])','std::make_tuple(coldegree[a],fmpz_mpoly_total_degree_si(cols[a]->at(pr).p,CTX),cols[a]->size(),keys[a])<std::make_tuple(coldegree[b],fmpz_mpoly_total_degree_si(cols[b]->at(pr).p,CTX),cols[b]->size(),keys[b])')
# In the Euclidean loop recalculate changed column degrees before sorting.
s=s.replace('while(true){js.clear();','while(true){for(uint32_t jj=0;jj<ns;jj++)if(cols[jj]){coldegree[jj]=0;for(auto&[rr,vv]:*cols[jj])coldegree[jj]=std::max(coldegree[jj],fmpz_mpoly_total_degree_si(vv.p,CTX));}js.clear();')
Path('work/4433_source_surjection_low_column_degree.cpp').write_text(s)
