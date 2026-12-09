from pathlib import Path
p=Path('work/6763_automatic_QQ_unitizer_completion_prefix.cpp').read_text()
p=p.replace('for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,a]:*cols[j]){\n   size_t nn=', 'for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,a]:*cols[j])cm[j]+=fmpz_mpoly_length(a.n.p,CTX);\n  for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,a]:*cols[j]){\n   size_t nn=',1)
p=p.replace('cm[j]+=nn;rm[r]+=nn;','rm[r]+=nn;',1)
p=p.replace('std::make_pair(nn,keys[j])>=std::make_pair(size_t(fmpz_mpoly_length(pool.back().value.n.p,CTX)),pool.back().key)','std::make_tuple(cm[j],nn,keys[j])>=std::make_tuple(cm[sourcepos.at(pool.back().key)],size_t(fmpz_mpoly_length(pool.back().value.n.p,CTX)),pool.back().key)',1)
p=p.replace('[](const RowEntry&a,const RowEntry&b){return std::make_pair(fmpz_mpoly_length(a.value.n.p,CTX),a.key)<std::make_pair(fmpz_mpoly_length(b.value.n.p,CTX),b.key);}', '[&](const RowEntry&a,const RowEntry&b){return std::make_tuple(cm[sourcepos.at(a.key)],fmpz_mpoly_length(a.value.n.p,CTX),a.key)<std::make_tuple(cm[sourcepos.at(b.key)],fmpz_mpoly_length(b.value.n.p,CTX),b.key);}',1)
a=p.index('  for(auto&item:order){');b=p.index('   FCol combined;',a)
new=r'''  struct QuickCandidate{RowMonomialWitness witness;std::vector<RowEntry>entries;uint32_t row;uint64_t estimate;};std::vector<QuickCandidate>quick;
  for(auto&item:order){
   if(elapsed()>=budget||elapsed()-search_start>12)break;uint32_t r=std::get<4>(item);auto w=exact_row_monomial_span(pools[r]);tried++;if(!w.found)continue;
   uint64_t estimate=0;Powers low{},high{};bool first=true;
   for(size_t i=0;i<pools[r].size();i++)if(nonzero(w.source_weights[i])){estimate+=cm[sourcepos.at(pools[r][i].key)];if(first){low=high=w.source_weights[i].e;first=false;}else for(size_t h=0;h<9;h++){low[h]=std::min(low[h],w.source_weights[i].e[h]);high[h]=std::max(high[h],w.source_weights[i].e[h]);}}
   uint64_t spread=1;for(size_t h=0;h<9;h++)spread+=high[h]-low[h];estimate*=spread;
   quick.push_back(QuickCandidate{std::move(w),pools[r],r,estimate});
  }
  std::sort(quick.begin(),quick.end(),[&](const QuickCandidate&a,const QuickCandidate&b){return std::make_pair(a.estimate,wordkeys[a.row])<std::make_pair(b.estimate,wordkeys[b.row]);});
  std::cout<<"MASS_ORDERED_QQ_UNITIZER_CANDIDATES rows_tried "<<tried<<" exact_candidates "<<quick.size()<<" seconds "<<elapsed()<<std::endl;
  for(size_t index=0;index<quick.size()&&index<8;index++){
   if(elapsed()>=budget){if(!found)stop="TIME_LIMIT_DURING_AUTO_UNITIZER_SEARCH";break;}
   auto&qc=quick[index];uint32_t r=qc.row;auto&wentries=qc.entries;auto w=std::move(qc.witness);
'''
p=p[:a]+new+p[b:]
p=p.replace('candidates++;if(candidates>=4)break;','candidates++;',1)
p=p.replace('PASS_EXACT_AUTOMATIC_COMPLETION_PREFIX_ONLY_NOT_GLOBAL_NECESSITY','PASS_EXACT_MASS_ORDERED_AUTOMATIC_COMPLETION_PREFIX_ONLY_NOT_GLOBAL_NECESSITY')
Path('work/6772_mass_ordered_automatic_completion_prefix.cpp').write_text(p)
