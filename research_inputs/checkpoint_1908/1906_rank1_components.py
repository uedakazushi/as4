import sys
sys.path.insert(0,'code')
from pathlib import Path
from scalar_quarter_nonreduced_211_cas import replay
script=Path('certificates/scalar_quarter_Kronecker_samples_discovery/balanced_rank1.sing').read_text();anchor='print("KRONECKER_SAMPLE_RANK_SIX_DISCOVERY_PASS");quit;';assert anchor in script
insert='LIB "primdec.lib";list AP=minAssGTZ(G);print("COMPONENT_BEGIN");print(AP);print("COMPONENT_END");print("RANK1_COMPONENTS_PASS");quit;'
r=replay(script.replace(anchor,insert),'rank1_components','scalar_quarter_Kronecker_samples_discovery','RANK1_COMPONENTS_PASS',timeout=90,return_stdout=True);print(r.pop('stdout'));print(r)
