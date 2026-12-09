from pathlib import Path
import sys,json,time
sys.path.insert(0,'code');from discriminant_curve_sources import fresh_discriminant_sources
from univariate_commutative_quotient_certificate import verify_quotients
st=time.monotonic();d=fresh_discriminant_sources(Path('.'));metadata=json.load(open('work/4529_positive_minor_proposals.json'));selected=[325,270,454,224,211,19,21,64,52,39,23,307,266,233,322,213,71,6,5,0,10,168,271,62,87,279,247,111,425,7,29,214,2,1];paths=[str(Path('work/4526_commutative_vectors')/('d'+str(j)+'_coordinates.json.gz'))for j in range(2,8)];r=verify_quotients(d,paths,selected,metadata);r['total_seconds']=time.monotonic()-st;Path('work/4530_independent_generic_discriminant_quotients.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['total_seconds'],flush=True)
