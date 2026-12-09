from pathlib import Path
import hashlib
p=Path('work/7808_candidate_only_S21_batch_Gaussian.cpp');s=p.read_text();assert hashlib.sha256(p.read_bytes()).hexdigest()=='e5248289bce97e84928f5b21abbd0aa118815cf3df7af7355915a4936ef91a63'
needle='std::string temp=final+".incomplete";'
assert s.count(needle)==1
branch=r'''
{uint64_t terms=0,cells=0;for(size_t j=0;j<columns.size();j++)if(j>=ns||active[j])for(auto&[w,a]:columns[j]){terms+=fmpz_mpoly_length(a.n.p,CTX);cells++;}std::ofstream out(prefix+"_mass_diagnostic.json");out<<"{\"status\":\"DIAGNOSTIC_ONLY_UNREPLAYED_OLD_GREEDY_CANDIDATE_TERM_MASS_NO_OUTPUT_MATRIX\",\"input_raw_sha256\":\""<<inputsha<<"\",\"completed_candidate_steps\":"<<steps.size()<<",\"output_candidate_unknown_numerator_terms\":"<<terms<<",\"output_candidate_cells\":"<<cells<<",\"seconds\":"<<elapsed()<<",\"literal_steps\":[";for(size_t i=0;i<steps.size();i++){if(i)out<<",";out<<steps[i];}out<<"],\"scope\":\"Resource comparison only; no full output or module-equivalence certificate. The partial trace lacks its footer and is not a proof artifact.\"}\n";std::cout<<"OLD_GREEDY_DIAGNOSTIC_ONLY terms "<<terms<<" seconds "<<elapsed()<<std::endl;return 0;}
'''
s=s.replace(needle,branch+needle);Path('work/7824_old_greedy_mass_diagnostic.cpp').write_text(s)
