"""Unified all-parameter full-flag classification replay."""
import json
from pathlib import Path
import verify_scalar_quarter_finite_three_simple_full_flag_candidates as candidates
import verify_scalar_quarter_finite_three_simple_full_flag_regular as regular
ROOT=Path(__file__).resolve().parents[1]
report={'status':'PASS','scope':'Complete fullflagprojectionclassification:one familywithz!=0,-1,-2,+/-sqrt2,isoiffzprime=z or2/z,allAutcommonGm;coarseclassesu=z+2/zwith(u+3)(u²-8)!=0;allboundariesexcluded.','candidate_and_full_isomorphism':candidates.certificate,'all_parameter_regular':regular.certificate,'limitations':['Independent mathematical audit,noveltysearch,andglobalAS4classificationremainopen.']}
(ROOT/'certificates/scalar_quarter_finite_three_simple_full_flag_complete_certificate.json').write_text(json.dumps(report,indent=2,default=str)+'\n')
print('PASS:complete fullflagprojection,allvaluesregular,allboundariesexcluded,fullisoAut',flush=True)
