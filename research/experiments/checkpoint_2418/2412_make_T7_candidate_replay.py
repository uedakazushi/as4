from pathlib import Path
prefix=Path('work/2411_binary_T7_finite_flags.py').read_text();prefix=prefix[:prefix.index('results=[]')]
body=Path('work/2404_binary_ramification_candidate_cover.py').read_text();body=body[body.index('from functools import lru_cache'):body.index("report={'status'")]
replacements={
 'T=K.convert(s.Rational(7,4));mu=3*tt/20':'T=K.convert(7)',
 "assert mu==mapF(ns['mu']);assert mapF(ns['lambdaF'])==17*tt/10":"assert mu==mapF(ns['mu']);lam=mapF(ns['lambdaF']);assert lam==-(mu+tt/4)",
 'Ad==K.convert(s.Rational(-75,16))and Cmu==K.convert(s.Rational(-189,64))':'Ad==K.convert(-90)and Cmu==K.convert(-378)',
 '(8*tt*Bd)**2-64*Ad*Cmu==K.zero':'(8*tt*Bd)**2-64*Ad*Cmu==K.convert(2304*63)',
 '2:17*tt/10':'2:lam',
 'for h,i in enumerate([0,4,7]):':'xi=[K.one,eta,rr,eta*rr]\nfor h,i in enumerate([0,4,7]):',
 '  if b in [1,3]:continue\n':'',
 '(K.one if b==0 else rr)':'xi[b]',
 "flag=json.loads(Path('work/2403_binary_ramification_finite_flag.json').read_text());prime,im,m5,m7,theta,tm=flag['embedding_for_pivots_only']":"flag=next(c for c in flags['results']if c['case']==label);prime,im,m2,m3,m7,theta,tm=flag['embedding_for_pivots_only']",
 'CLOSED_RAMIFICATION':'CLOSED_T7'
}
for old,new in replacements.items():assert old in body,old;body=body.replace(old,new)
prep="""
flags=json.loads(Path('work/2411_binary_T7_finite_flags.json').read_text());assert len(flags['results'])==2 and all(c['status']=='PASS'for c in flags['results'])
case_results=[]
for label,eta,rr,mu in [('eta_positive',3*tt,K.from_sympy(s.I*s.sqrt(6)/6),-tt/4),('eta_negative',-3*tt,K.from_sympy(s.I*s.sqrt(3)/5),-3*tt/20)]:
 def mapH(c):return mapB(c.a)+eta*mapB(c.b)
 def mapF(c):return mapH(c.a)+rr*mapH(c.b)
 assert mapH(ns['S'])==rr*rr
"""
after="""
 case_results.append({'case':label,'status':'PASS','normalized_closed_candidates':6,'original_closed_A_necessary_identities':3,'D_by_original_J':True,'two_variable_exact_functional':True,'two_variable_fixed_rank':rank,'two_variable_monomials':len(mons),'original_constructed_SS_P_nonzero':True,'finite_flag_dependency_nonzero_norms':flag['nonzero_pivot_norms']})
 Path('work/2412_binary_T7_candidate_cover.json').write_text(json.dumps({'status':'PARTIAL'if len(case_results)<2 else'PASS','scope':'EntireclosedT7candidatecoverwithtwoMUvalues,6pointseach;companionflagsbothASbycyclicapolarrecognition','cases':case_results,'elapsed_seconds':time.monotonic()-start},indent=2)+'\\n')
 print('PASS CLOSED_T7_SIX_CANDIDATES_IN_CASE',label,'SECONDS',time.monotonic()-start,flush=True)
print('PASS ENTIRE_CLOSED_T7_TWELVE_CANDIDATES_TWO_CLASSES',time.monotonic()-start,flush=True)
"""
Path('work/2412_binary_T7_candidate_cover.py').write_text(prefix+prep+'\n'.join(' '+line if line else''for line in body.splitlines())+'\n'+after)
print('T7_CLOSED_CANDIDATE_REPLAY_READY')
