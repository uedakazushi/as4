from pathlib import Path
import json,textwrap
parent=Path('code/verify_scalar_quarter_two_point_balanced_nondeg_form_I_xy_one_generic_constructed_Koszul.py');src=parent.read_text();head=src[:src.index('def run_branch')];body=src[src.index('def run_branch'):src.index('reports=[run_branch')];body=body[:body.index('    from apolar_native_quadratic_filtration import certify')]
extra='''
    from apolar_semilocal_quadratic_filtration import certify,NonUnitPivotError
    nfactors=json.loads((ROOT/'work/4238_xy_one_closed_open_n_inventory.json').read_text())['records'];factors=next(r['factors']for r in nfactors if r['branch']==branch);target=[r for r in factors if all(reason=='inverse_norm_absolute_numerator'for reason in r['reasons'])]
    targetG=B.polynomial_one
    for rec in target:targetG*=fmpq_mpoly(rec['polynomial'],B.context)
    assert targetG.degrees()[0]==(72 if branch=='rational'else 111)
    def regB(v):assert v.den.gcd(targetG).is_constant()
    def regH(v):regB(v.a);regB(v.b)
    def regF(v):regH(v.a);regH(v.b)
    regB(H.square);regH(F.square);regF(Q.square)
    for row in C+frame+R:
     for v in row:regF(v)
    for v in V:regF(v)
    for row in points:
     for v in row:regF(v.a);regF(v.b)
    z=initpf(tuple(range(6))).norm().norm();assert(z.real*z.real+z.imag*z.imag).gcd(targetG).is_constant()and z.den.gcd(targetG).is_constant()
    accepted=0;rejected=0
    def unit(v):
     nonlocal accepted,rejected
     z=v.norm().norm();bad=(z.real*z.real+z.imag*z.imag).gcd(targetG)
     if not bad.is_constant():
      rejected+=1
      if rejected<=10:print('SEMILOCAL_XY_ONE_REJECTED',branch,rejected,bad.degrees(),time.monotonic()-begin,flush=True)
      raise NonUnitPivotError('nonunit target minor')
     assert z.den.gcd(targetG).is_constant();accepted+=1
    result=certify(wd,Q,sampleQ,prime,spaces,points,table,int(ref['full']),unit_callback=unit,unit_pivot_search=True);norms=result.pop('pivot_norms');assert len(norms)==accepted==197
    for word in itertools.product(range(4),repeat=4):
     lw=word[1:]+word[:1];assert not W[word[0]*4+word[1]][word[2]*4+word[3]]+im*W[lw[0]*4+lw[1]][lw[2]*4+lw[3]]
    report={'status':'PASS_SEMILOCAL_GENERIC_CURVE_CONSTRUCTED_AS_MINOR_CHART','branch':branch,'n_factor_count':len(target),'n_target_degree':int(targetG.degrees()[0]),'accepted_norms':accepted,'rejected_nonunit_minors':rejected,'all_source_and_point_coefficients_regular':True,'all_inverse_norms_unit_at_all_target_roots':True,'filtration':result,'seconds':time.monotonic()-begin}
    (ROOT/'work'/('4251_'+branch+'_semilocal.json')).write_text(json.dumps(report,indent=2)+'\\n');(ROOT/'work'/('4251_'+branch+'_semilocal_literal.json.gz')).write_bytes(gzip.compress(json.dumps({'points':[[enc4(c.a)+enc4(c.b)for c in row]for row in points],'pivot_norms':[enc4(c)for c in norms],'target_n_factors':[r['polynomial']for r in target]},separators=(',',':')).encode(),mtime=0));print(report,flush=True)
'''
Path('work/4251_xy_one_semilocal_run.py').write_text(head+body+extra+"\nrun_branch(__import__('sys').argv[1])\n")
