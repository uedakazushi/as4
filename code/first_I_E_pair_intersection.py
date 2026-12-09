#!/usr/bin/env python3
"""Exact bounded resultant for an ordered pair in the fixed28-factor E atlas."""
import hashlib,json,signal,time
from flint import fmpz_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from exact_parameter_fraction import PC


def build(i,j):
    started=time.monotonic()
    def expired(a,b):raise TimeoutError('120-second E pair elimination')
    signal.signal(signal.SIGALRM,expired);signal.alarm(120)
    source='certificates/first_I_global_AS_coefficient_support.json.gz';r=archive(source)
    factors=r['finite_residual_factored_polynomial'];assert len(factors)==28 and 0<=i<28 and 0<=j<28
    original=factors[j];ref=[a['reciprocal_primitive_factor']for a in r['primitive_reciprocal_factors']if a['polynomial']==original];assert len(ref)==1
    H,R=fmpz_mpoly(factors[i],PC),fmpz_mpoly(ref[0],PC);P=fmpz_mpoly(original,PC);d=int(P.degrees()[0])
    reflected=PC.from_dict({(d-int(a),int(b)):int(c)for(a,b),c in P.to_dict().items()});q,rem=divmod(reflected,R)
    assert not rem and q and q.degrees()==(0,0) and H.gcd(R).degrees()==(0,0)
    result=H.resultant(R,'tau');assert result and all(b==0 for a,b in result.to_dict())
    rr=fmpz_poly([int(result.to_dict().get((a,0),0))for a in range(int(result.degrees()[0])+1)]);content,ff=rr.factor();product=fmpz_poly([int(content)]);records=[]
    for g,e in ff:
        product*=g**int(e);records.append({'field_polynomial':list(map(int,g.coeffs())),'degree':int(g.degree()),'multiplicity':int(e)})
    assert product==rr
    report={'status':'EXACT_E_PAIR_RESULTANT_FACTORIZATION_ONLY','pair':[i,j],
      'source':source,'source_sha256':hashlib.sha256((ROOT/source).read_bytes()).hexdigest(),
      'equations':[str(H),str(R)],'bidegrees':[list(map(int,H.degrees())),list(map(int,R.degrees()))],
      'resultant_coefficients':list(map(int,rr.coeffs())),'content':int(content),'factors':records,
      'limits':['No tau fibre, A0 implication, or AS exclusion is certified by this elimination step alone.']}
    folder=ROOT/f'work/first_I_E_pair_{i}_{j}';folder.mkdir(exist_ok=True);(folder/'resultant.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0)
    print('EXACT_E_PAIR_RESULTANT',i,j,'resultant_degree',rr.degree(),'factors',[(a['degree'],a['multiplicity'])for a in records],'seconds',time.monotonic()-started,flush=True);return report
