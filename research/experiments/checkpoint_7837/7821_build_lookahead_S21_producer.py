from pathlib import Path
import hashlib
p=Path('work/7808_candidate_only_S21_batch_Gaussian.cpp');s=p.read_text();assert hashlib.sha256(p.read_bytes()).hexdigest()=='e5248289bce97e84928f5b21abbd0aa118815cf3df7af7355915a4936ef91a63'
s=s.replace('size_t pi=SIZE_MAX;uint64_t pr=0,best=UINT64_MAX;', 'std::vector<std::tuple<uint64_t,uint32_t,uint64_t,size_t>> candidates;size_t pi=SIZE_MAX;uint64_t pr=0,best=UINT64_MAX;')
needle='auto score=wide>UINT64_MAX?UINT64_MAX:uint64_t(wide);';assert s.count(needle)==1;s=s.replace(needle,needle+'candidates.emplace_back(score,keys[j],w,j);')
needle='if(pi==SIZE_MAX){stop="no_known_unit_source_cell";break;}'
assert s.count(needle)==1
look=r'''
if(pi!=SIZE_MAX){
 std::sort(candidates.begin(),candidates.end());
 std::vector<std::pair<uint64_t,size_t>> sample_order;
 auto mix=[](uint64_t x){x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);};
 for(size_t j=0;j<ns;j++)if(active[j])sample_order.emplace_back(mix(keys[j]),j);
 std::sort(sample_order.begin(),sample_order.end());
 size_t considered=0;std::map<size_t,size_t> per_column;bool admitted=false;__int128 best_numerator=0;uint64_t best_denominator=1;
 for(auto [oldscore,key,word,j]:candidates){
  if(per_column[j]>=2)continue;per_column[j]++;if(considered++>=12)break;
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
  for(auto [hash,c]:sample_order)if(c!=j&&samples<16){source_delta+=simulated_delta(c);samples++;}
  for(size_t c=ns;c<ns+nt;c++)target_delta+=simulated_delta(c);
  uint64_t denominator=std::max<size_t>(1,samples);
  __int128 numerator=__int128(source_delta)*(active_sources-1)+__int128(target_delta-pivot_terms)*denominator;
  if(!admitted||numerator*best_denominator<best_numerator*denominator){admitted=true;best_numerator=numerator;best_denominator=denominator;pi=j;pr=word;best=oldscore;}
 }
 std::cout<<"S21_LOOKAHEAD_SELECTED candidates "<<std::min<size_t>(considered,12)<<" source "<<keys[pi]<<" word "<<pr<<" predicted_delta_numerator "<<(long long)best_numerator<<" denominator "<<best_denominator<<" input_terms "<<allterms<<std::endl;
}
'''
s=s.replace(needle,look+needle)
needle='columns[pi].clear();active[pi]=false;active_sources--;';assert s.count(needle)==1
s=s.replace(needle,needle+'uint64_t observed_terms_after=0;for(size_t j=0;j<columns.size();j++)if(j>=ns||active[j])for(auto&[w,a]:columns[j])observed_terms_after+=fmpz_mpoly_length(a.n.p,CTX);std::cout<<"S21_LOOKAHEAD_OBSERVED input_terms "<<allterms<<" output_terms "<<observed_terms_after<<" delta "<<(int64_t(observed_terms_after)-int64_t(allterms))<<std::endl;')
Path('work/7821_lookahead_candidate_S21_batch_Gaussian.cpp').write_text(s);print('LOOKAHEAD_CANDIDATE_SOURCE_CREATED',hashlib.sha256(s.encode()).hexdigest())
