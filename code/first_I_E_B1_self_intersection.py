#!/usr/bin/env python3
"""Bounded exact first E-cell discovery: B1 and its actual reciprocal.

This is an intersection calculation, not an AS-exclusion certificate.
All non-S21 resultant factors are retained, including non-linear tau fibres.
"""
import hashlib,json,signal,time
from flint import fmpz_mpoly,fmpz_poly
from first_I_reflected_regular_points import ROOT,archive
from exact_parameter_fraction import PC


def build():
    started=time.monotonic()
    def expired(a,b):raise TimeoutError('120-second B1 self-cell elimination')
    signal.signal(signal.SIGALRM,expired);signal.alarm(120)
    folder=ROOT/'work/first_I_E_B1_self_intersection';folder.mkdir(exist_ok=True)
    source='certificates/first_I_global_AS_coefficient_support.json.gz';r=archive(source)
    found=[a for a in r['squarefree_AS_necessary_support'] if 'actual_old_kernel_minor_0' in a['origins']]
    assert len(found)==1 and found[0]['degrees']==[11,5]
    H=fmpz_mpoly(found[0]['polynomial'],PC)
    reciprocal=[a['reciprocal_primitive_factor'] for a in r['primitive_reciprocal_factors'] if a['polynomial']==str(H)]
    assert len(reciprocal)==1
    R=fmpz_mpoly(reciprocal[0],PC)
    reflected=PC.from_dict({(11-int(i),int(j)):int(c) for (i,j),c in H.to_dict().items()})
    assert reflected in [R,-R] and not H.gcd(R).degrees()[0]
    result=H.resultant(R,'tau');assert all(j==0 for i,j in result.to_dict())
    rr=fmpz_poly([int(result.to_dict().get((i,0),0)) for i in range(int(result.degrees()[0])+1)])
    content,ff=rr.factor();product=fmpz_poly([int(content)])
    records=[]
    for g,e in ff:
        product*=g**int(e)
        records.append({'field_polynomial':list(map(int,g.coeffs())),'degree':int(g.degree()),'multiplicity':int(e)})
    assert product==rr
    report={'status':'EXACT_B1_RECIPROCAL_RESULTANT_FACTORIZATION_ONLY',
      'source':source,'source_sha256':hashlib.sha256((ROOT/source).read_bytes()).hexdigest(),
      'equations':[str(H),str(R)],'bidegrees':[list(map(int,H.degrees())),list(map(int,R.degrees()))],
      'resultant_coefficients':list(map(int,rr.coeffs())),'content':int(content),'factors':records,
      'limits':['No tau fibre, A0 implication, or AS exclusion is yet adopted.']}
    (folder/'resultant.json').write_text(json.dumps(report,indent=2)+'\n')
    signal.alarm(0)
    print(report['status'],'resultant_degree',rr.degree(),'fields',[(a['degree'],a['multiplicity'])for a in records],'seconds',time.monotonic()-started,flush=True)
    return report


if __name__=='__main__':build()
