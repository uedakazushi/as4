import sys,json
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
p=Path('certificates/scalar_quarter_Kronecker_samples_discovery/balanced_rank1.sing');script=p.read_text();anchor='print("KRONECKER_SAMPLE_RANK_SIX_DISCOVERY_PASS");quit;';assert anchor in script
probes=['v10','v7','2*v4-v6','v2+2*v5','v3','v0-2*v9','(v0-2*v9)^2+4*v5^2','v3^2','((v0-2*v9)^2+4*v5^2)^2','v3^4','(v0-2*v9)^2','v5^2']
insert='\n'.join('print("PROBE '+q+'");print(reduce(poly('+q+'),G));' for q in probes)
script=script.replace(anchor,insert+'\nprint("RANK1_RADICAL_PROBE_PASS");quit;')
r=replay(script,'rank1_radical_probe','scalar_quarter_Kronecker_samples_discovery','RANK1_RADICAL_PROBE_PASS',timeout=60,return_stdout=True);print(r.pop('stdout'));print(r)
