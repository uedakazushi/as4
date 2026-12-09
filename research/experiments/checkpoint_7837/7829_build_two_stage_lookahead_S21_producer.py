from pathlib import Path
import hashlib
p=Path('work/7826_wider_lookahead_candidate_S21_batch_Gaussian.cpp');s=p.read_text();assert hashlib.sha256(p.read_bytes()).hexdigest()=='62f4bf14c67b876091358340a6910935b54ffa1513141b34cca6a0701d131d07'
a=s.index(' size_t considered=0;std::map<size_t,size_t> per_column;');b=s.index('\n}\nif(pi==SIZE_MAX)',a)
new=r'''
 struct Model{__int128 numerator;uint64_t denominator;};
 auto estimate=[&](size_t j,uint64_t word,size_t sample_limit,bool include_targets)->Model{
  auto&pv=columns[j];auto&pp=pv.at(word);if(!known_unit(pp))throw std::runtime_error("lookahead unknown pivot");
  int64_t source_delta=0,target_delta=0,pivot_terms=0;size_t samples=0;
  for(auto&[w,a]:pv)pivot_terms+=fmpz_mpoly_length(a.n.p,CTX);
  auto simulated_delta=[&](size_t c)->int64_t{
   auto it=columns[c].find(word);if(it==columns[c].end())return 0;
   auto lambda=divide_by_known_unit(it->second,pp);int64_t delta=0;
   for(auto&[w,a]:pv){auto value=multiply(lambda,a);auto old=columns[c].find(w);long oldn=0;
    if(old!=columns[c].end()){oldn=fmpz_mpoly_length(old->second.n.p,CTX);value=add_or_subtract(old->second,value,true);}
    delta+=fmpz_mpoly_length(value.n.p,CTX)-oldn;
   }return delta;
  };
  for(auto [hash,c]:sample_order)if(c!=j&&samples<sample_limit){source_delta+=simulated_delta(c);samples++;}
  if(include_targets)for(size_t c=ns;c<ns+nt;c++)target_delta+=simulated_delta(c);
  uint64_t denominator=std::max<size_t>(1,samples);
  return {__int128(source_delta)*(active_sources-1)+__int128(target_delta-pivot_terms)*denominator,denominator};
 };
 struct Trial{std::tuple<uint64_t,uint32_t,uint64_t,size_t> candidate;Model model;};
 std::vector<Trial> coarse;std::set<size_t> included;
 for(auto candidate:candidates){auto [oldscore,key,word,j]=candidate;if(!included.insert(j).second)continue;coarse.push_back({candidate,estimate(j,word,4,false)});if(coarse.size()>=256)break;}
 std::sort(coarse.begin(),coarse.end(),[](const Trial&a,const Trial&b){auto x=a.model.numerator*b.model.denominator,y=b.model.numerator*a.model.denominator;if(x!=y)return x<y;return a.candidate<b.candidate;});
 std::cout<<"S21_COARSE_LOOKAHEAD_SOURCE_CANDIDATES "<<coarse.size()<<std::endl;
 size_t considered=0;bool admitted=false;__int128 best_numerator=0;uint64_t best_denominator=1;
 for(auto&trial:coarse){if(considered++>=12)break;auto [oldscore,key,word,j]=trial.candidate;auto m=estimate(j,word,16,true);
  if(!admitted||m.numerator*best_denominator<best_numerator*m.denominator){admitted=true;best_numerator=m.numerator;best_denominator=m.denominator;pi=j;pr=word;best=oldscore;}}
 std::cout<<"S21_LOOKAHEAD_SELECTED candidates "<<std::min<size_t>(considered,12)<<" source "<<keys[pi]<<" word "<<pr<<" predicted_delta_numerator "<<(long long)best_numerator<<" denominator "<<best_denominator<<" input_terms "<<allterms<<std::endl;
'''
s=s[:a]+new+s[b:];Path('work/7829_two_stage_lookahead_candidate_S21_batch_Gaussian.cpp').write_text(s);print('TWO_STAGE_CANDIDATE_SOURCE_CREATED',hashlib.sha256(s.encode()).hexdigest())
