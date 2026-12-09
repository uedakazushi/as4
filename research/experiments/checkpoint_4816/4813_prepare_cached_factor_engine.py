from pathlib import Path
s=Path('work/4801_parallel_source_generic_rank_engine.cpp').read_text();start=s.index('  std::vector<std::unique_ptr<Pol>> pending_factors(ns);');end=s.index('  for(uint32_t j=0;j<ns;j++)if(pending_factors[j])',start)
new='''  std::vector<std::unique_ptr<Pol>> pending_factors(ns);
  #pragma omp parallel for schedule(dynamic,1) num_threads(3)
  for(slong aj=0;aj<(slong)affected.size();aj++){uint32_t j=affected[aj];if(j==pc)continue;Col&c=*cols[j];Pol a=c.at(pr),g=gcdp(p,a),p1=divexact(p,g),a1=divexact(a,g);if(!one(p1))for(auto&[r,v]:c)v=mul(v,p1);
   for(auto&[r,v]:pivot){Pol b=mul(a1,v);auto it=c.find(r);if(it==c.end()){fmpz_mpoly_neg(b.p,b.p,CTX);if(nz(b))c.emplace(r,std::move(b));}else{fmpz_mpoly_sub(it->second.p,it->second.p,b.p,CTX);if(!nz(it->second))c.erase(it);}}
   if(c.count(pr))throw std::runtime_error("source pivot row survived");
  }
  // A common factor is only a proposal. Every entry must divide exactly.
  uint32_t reference=ns;uint64_t cheapest=UINT64_MAX;
  for(auto j:affected)if(j!=pc&&!cols[j]->empty()){uint64_t count=0;for(auto&[r,a]:*cols[j])count+=fmpz_mpoly_length(a.p,CTX);if(count<cheapest){cheapest=count;reference=j;}}
  Pol shared;fmpz_mpoly_one(shared.p,CTX);
  if(reference!=ns){Pol h=column_content(*cols[reference]);fmpz_mpoly_primitive_part(shared.p,h.p,CTX);if(!one(h)){for(auto&[r,a]:*cols[reference])a=divexact(a,h);pending_factors[reference]=std::make_unique<Pol>(std::move(h));}}
  uint32_t shared_successes=0;
  #pragma omp parallel for schedule(dynamic,1) num_threads(3) reduction(+:shared_successes)
  for(slong aj=0;aj<(slong)affected.size();aj++){uint32_t j=affected[aj];if(j==pc||j==reference||cols[j]->empty())continue;Col&c=*cols[j];Pol total;fmpz_mpoly_one(total.p,CTX);
   if(!one(shared)){Col quotient;bool divides=true;for(auto&[r,a]:c){Pol q;if(!fmpz_mpoly_divides(q.p,a.p,shared.p,CTX)){divides=false;break;}quotient.emplace(r,std::move(q));}if(divides){c.swap(quotient);total=shared;shared_successes++;}}
   Pol h=column_content(c);if(!one(h)){for(auto&[r,a]:c)a=divexact(a,h);total=mul(total,h);}if(!one(total))pending_factors[j]=std::make_unique<Pol>(std::move(total));
  }
  std::cout<<"EXACT_SHARED_COLUMN_FACTOR_REUSE "<<shared_successes<<" seconds "<<seconds()<<std::endl;
'''
s=s[:start]+new+s[end:];s=s.replace('if(terms>8000000ULL)', 'if(argc>4&&pivots.size()>=(size_t)std::stoul(argv[4])){reason="FIXED_PIVOT_COUNT_CHECKPOINT";break;}\n  if(terms>8000000ULL)');Path('work/4813_cached_factor_generic_rank_engine.cpp').write_text(s)
