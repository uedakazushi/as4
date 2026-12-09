from pathlib import Path
s=Path('work/3536_global_constant_ansatz.cpp').read_text()
s=s.replace('uint32_t p=r32(f),ns0=r32(f),nt=r32(f);','uint32_t p=r32(f),ns0=r32(f),nt0=r32(f);')
s=s.replace('uint32_t ns=ns0*shifts.size();','int targetdegree=argc>5?std::stoi(argv[5]):1;std::vector<uint32_t> tshifts;for(int d=0;d<=targetdegree;d++)for(int a=0;a<=d;a++)for(int b=0;b<=d-a;b++)tshifts.push_back(a|(b<<8)|((d-a-b)<<16));uint32_t ns=ns0*shifts.size(),nt=nt0*tshifts.size();')
s=s.replace('j<ns0+nt;j++','j<ns0+nt0;j++').replace('size_t reps=j<ns0?shifts.size():1;','size_t reps=j<ns0?shifts.size():tshifts.size();')
s=s.replace('1000000+j-ns0','1000000+(j-ns0)*tshifts.size()+si').replace('(pk+shifts[si])','(pk+(j<ns0?shifts[si]:tshifts[si]))')
anchor='std::ofstream seq(std::string(argv[2])+"_pivots.txt");'
block='''std::vector<std::vector<std::vector<uint32_t>>> kernels(nt0);
 for(uint32_t group=0;group<nt0;group++){
  struct Basis{Col col;std::vector<uint32_t> combination;};std::unordered_map<uint32_t,Basis> base;
  for(uint32_t a=0;a<tshifts.size();a++){Col col=*cols[ns+group*tshifts.size()+a];std::vector<uint32_t> combo(tshifts.size(),0);combo[a]=1;
   while(!col.empty()){auto lead=std::min_element(col.begin(),col.end(),[&](auto&aa,auto&bb){return rowkeys[aa.first]<rowkeys[bb.first];});uint32_t r=lead->first,factor=lead->second;auto it=base.find(r);
    if(it==base.end()){auto iv=power(factor,p-2,p);for(auto&[rr,c]:col)c=uint64_t(c)*iv%p;for(auto&c:combo)c=uint64_t(c)*iv%p;base.emplace(r,Basis{std::move(col),std::move(combo)});break;}
    for(auto[rr,c]:it->second.col){uint32_t value=uint64_t(factor)*c%p;auto old=col.find(rr);if(old==col.end()){if(value)col[rr]=p-value;}else{uint32_t next=old->second>=value?old->second-value:old->second+p-value;if(next)old->second=next;else col.erase(old);}}
    for(size_t j=0;j<combo.size();j++){uint32_t value=uint64_t(factor)*it->second.combination[j]%p;combo[j]=combo[j]>=value?combo[j]-value:combo[j]+p-value;}
   }
   if(col.empty()&&!combo.empty()){bool nonzero=false;for(auto c:combo)if(c)nonzero=true;if(nonzero)kernels[group].push_back(combo);}
  }
  std::cout<<"LOCALIZED_TARGET_KERNEL "<<group<<" dimension "<<kernels[group].size()<<std::endl;
 }
 std::ofstream kout(std::string(argv[2])+"_multiplier_kernels.txt");kout<<p<<" "<<nt0<<" "<<tshifts.size()<<"\\n";for(auto m:tshifts)kout<<m<<" ";kout<<"\\n";for(auto&ker:kernels){kout<<ker.size()<<"\\n";for(auto&v:ker){for(auto c:v)kout<<c<<" ";kout<<"\\n";}}
 '''
s=s.replace(anchor,block+anchor)
# A moved basis vector must not be mistaken for a zero residual relation.
s=s.replace('std::vector<uint32_t> combo(tshifts.size(),0);combo[a]=1;','std::vector<uint32_t> combo(tshifts.size(),0);combo[a]=1;bool stored=false;').replace('base.emplace(r,Basis{std::move(col),std::move(combo)});break;','base.emplace(r,Basis{std::move(col),std::move(combo)});stored=true;break;').replace('if(col.empty()&&!combo.empty())','if(!stored&&col.empty()&&!combo.empty())')
Path('work/3537_global_localized_ansatz.cpp').write_text(s)
