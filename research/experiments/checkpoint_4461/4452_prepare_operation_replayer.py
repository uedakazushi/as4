from pathlib import Path
s=Path('work/4425_source_surjection_checked.cpp').read_text()
a=s.index('std::ifstream prescribed(argv[4]);');b=s.index('std::unordered_map<uint32_t,uint32_t>sourcepos;',a)
s=s[:a]+'std::ifstream prescribed(argv[4]);uint32_t discoveryprime=0,totalsteps=ns;bool adaptive=false;uint32_t euclidean_operations=0;'+s[b:]
a=s.index(' while(seconds()<budget){');b=s.index('  if(!cols[pc]||!cols[pc]->count(pr)',a)
head=''' while(seconds()<budget){
  std::string op;if(!(prescribed>>op)){reason="EXACT_OPERATION_TRANSCRIPT_COMPLETE";break;}
  uint32_t pc=0,pr=0;
  if(op=="E"){
   uint32_t ka,kb;uint64_t rk;if(!(prescribed>>ka>>kb>>rk))throw std::runtime_error("short E operation");auto ca=sourcepos.at(ka),cb=sourcepos.at(kb);pr=ids.at(rk);
   if(ca==cb||!cols[ca]||!cols[cb]||!cols[ca]->count(pr)||!cols[cb]->count(pr))throw std::runtime_error("invalid E source or row");
   Pol a=cols[ca]->at(pr),b=cols[cb]->at(pr);auto dq=quotient_step(a,b);
   if(!allowed_unit(dq.first)||fmpz_mpoly_total_degree_si(dq.first.p,CTX)!=0)throw std::runtime_error("Euclidean scalar is not a QQ unit");
   Pol minusq=dq.second;fmpz_mpoly_neg(minusq.p,minusq.p,CTX);Col next=combine(*cols[ca],dq.first,*cols[cb],minusq);
   for(auto&[rr,v]:*cols[ca])rows[rr].erase(ca);*cols[ca]=std::move(next);primitive(*cols[ca]);for(auto&[rr,v]:*cols[ca])rows[rr].insert(ca);euclidean_operations++;continue;
  }
  if(op!="P")throw std::runtime_error("unknown operation");uint32_t sk;uint64_t rk;if(!(prescribed>>sk>>rk))throw std::runtime_error("short P operation");pc=sourcepos.at(sk);pr=ids.at(rk);
'''
s=s[:a]+head+s[b:]
s=s.replace('if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";','if(seconds()>=budget)reason="TIME_BUDGET_INCONCLUSIVE";')
s=s.replace('report<<"{\\"initial_rows\\":"','report<<"{\\"euclidean_operations\\":"<<euclidean_operations<<",\\"initial_rows\\":"')
Path('work/4452_replay_unit_operations.cpp').write_text(s)
