from pathlib import Path
p=Path('work/6732_factorized_prefix_final_statistics.cpp').read_text()
start=p.index('   std::vector<uint64_t>cw(')
end=p.index('\n  }\n  if(!found)',start)
new=r'''   std::vector<uint64_t>cw(cols.size(),0),rw(rows.size(),0);for(uint32_t j=0;j<cols.size();j++)if(cols[j])for(auto&[r,a]:*cols[j]){uint64_t w=fmpz_mpoly_length(a.n.p,CTX);cw[j]+=w;rw[r]+=w;}
   using Candidate=std::tuple<uint64_t,size_t,uint32_t,uint64_t,uint32_t,uint32_t>;
   std::vector<Candidate> shortlist;
   for(uint32_t j=0;j<ns;j++)if(cols[j]&&!cols[j]->empty())for(auto&[r,a]:*cols[j])if(known_unit(a))shortlist.emplace_back((cw[j]-1)*(rw[r]-1),cols[j]->size(),keys[j],wordkeys[r],j,r);
   std::sort(shortlist.begin(),shortlist.end());
   if(!shortlist.empty()){
    uint64_t minimum_cost=std::get<0>(shortlist.front());std::tuple<size_t,slong,uint64_t,uint32_t,uint64_t> best;
    size_t tried=0;
    for(auto&candidate:shortlist){
     auto[cost,nrows,key,word,j,r]=candidate;if(tried>=8 || (minimum_cost&&cost>2*minimum_cost))break;
     size_t trial_terms=0;slong trial_degree=0;RatUnit p=cols[j]->at(r);
     for(uint32_t t=ns;t<cols.size();t++){
      FCol trial=*cols[t];auto at=trial.find(r);
      if(at!=trial.end()){
       RatUnit mult=divide_by_known_unit(at->second,p);
       for(auto&[rr,value]:*cols[j]){
        RatUnit term=multiply(mult,value);auto it=trial.find(rr);
        if(it==trial.end()){if(nonzero(term))trial.emplace(rr,negate(term));}
        else{RatUnit next=add_or_subtract(it->second,term,true);if(nonzero(next))it->second=std::move(next);else trial.erase(it);}
       }
       if(trial.count(r))throw std::runtime_error("lookahead failed row cancellation");
      }
      for(auto&[rr,a]:trial){trial_terms+=fmpz_mpoly_length(a.n.p,CTX);trial_degree=std::max(trial_degree,fmpz_mpoly_total_degree_si(a.n.p,CTX));}
     }
     tried++;auto rank=std::make_tuple(trial_terms,trial_degree,cost,key,word);
     if(!found||rank<best){best=rank;found=true;pc=j;pr=r;}
    }
    std::cout<<"TARGET_LOOKAHEAD selected_key "<<keys[pc]<<" row "<<wordkeys[pr]<<" candidates "<<tried<<" target_terms "<<std::get<0>(best)<<" degree "<<std::get<1>(best)<<" cost "<<std::get<2>(best)<<" minimum_cost "<<minimum_cost<<" seconds "<<elapsed()<<std::endl;
   }'''
p=p[:start]+new+p[end:]
p=p.replace('PASS_EXACT_FACTORIZED_KNOWN_UNIT_GAUSSIAN_PREFIX_ONLY_NOT_GLOBAL_NECESSITY','PASS_EXACT_TARGET_LOOKAHEAD_KNOWN_UNIT_PREFIX_ONLY_NOT_GLOBAL_NECESSITY')
Path('work/6737_target_lookahead_known_unit_prefix.cpp').write_text(p)
