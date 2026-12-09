from pathlib import Path
import hashlib,json
p=Path('work/7821_lookahead_candidate_S21_batch_Gaussian.cpp');s=p.read_text();assert hashlib.sha256(p.read_bytes()).hexdigest()=='78b837661844880c3362c4861b66af0219565116fb86f4b8dbc0d71d98038b96'
for old,new in [('if(allterms>30000000)','if(allterms>33000000)'),('if(per_column[j]>=2)','if(per_column[j]>=1)'),('if(considered++>=12)','if(considered++>=32)'),('std::min<size_t>(considered,12)','std::min<size_t>(considered,32)')]:
 assert s.count(old)==1,(old,s.count(old));s=s.replace(old,new)
Path('work/7826_wider_lookahead_candidate_S21_batch_Gaussian.cpp').write_text(s)
Path('work/7826_finite_resource_and_selector_change.json').write_text(json.dumps({'status':'EXPLICIT_BOUNDED_RESOURCE_AND_SELECTOR_CHANGE_PENDING_ACTUAL_VALIDATION','old_term_guard':30000000,'new_term_guard':33000000,'reason':'Verified batch19 output 30,325,002 terms exceeds the former guard by about one percent, while actual producer RSS stayed below 929 MiB; 1,800 MiB admission guard and 2,400 MiB within-step hard failure remain. Current /tmp available about 756 MiB, active compressed matrix about 320 MiB. Limit first actual batch to one pivot and require separate full replay.','new_candidate_frontier':32,'max_candidates_per_source':1,'source_samples':16,'target_samples':'all actual targets','prior_frontier':12,'prior_max_per_source':2,'new_producer_source_sha256':hashlib.sha256(s.encode()).hexdigest(),'no_new_coefficient_inversion':True},indent=2)+'\n')
print('WIDER_CANDIDATE_CREATED',hashlib.sha256(s.encode()).hexdigest())
