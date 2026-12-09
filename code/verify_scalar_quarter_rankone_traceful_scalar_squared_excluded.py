"""Exclude the entire fixed scalar-binary rankone projection with nonzero square correction."""
import json
from pathlib import Path
from scalar_quarter_fixed_projection_kernel import reconstruct,Y
from scalar_quarter_fixed_projection_cas import necessary_chart
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_rankone_traceful_scalar_squared_excluded';a,b,c,d=Y
D=reconstruct([a*b,a*d,b*b-a*a,b*c,b*d-a*c,c*c+d*d+a*a]);assert D['kernel'].cols==12
unit=necessary_chart(D,{},[],'full_projection_unit',SLUG,'RANKONE_TRACEFUL_SCALAR_SQUARED_UNIT_PASS',unit=True,timeout=60)
report={'status':'PASS','scope':'Entire scalar +/-i,c0 GL4 orbitU=<ab,ad,b²-a²,bc,bd-ac,c²+d²+a²>.','conclusion':'No rank6 candidates with invertible symmetric block,hence noAS4objects.','full_kernel_dimension':12,'strict_QQ_unit':unit,'proof_status':'proof_written','audit_status':'pending','novelty_status':'unsearched','limitations':['Generaltracefuldiagonal/Jordan/otherKroneckermodels/globalclassificationremainopen.']}
(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,indent=2)+'\n');print('PASS ENTIRE_TRACEFUL_SCALAR_SQUARED_PROJECTION_EXCLUDED',flush=True)
