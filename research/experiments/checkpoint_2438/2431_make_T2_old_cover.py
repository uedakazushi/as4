from pathlib import Path
flags=Path('work/2430_binary_T2_old_B_finite_flags.py').read_text();header=flags[:flags.index('results=[]')];src=Path('work/2412_binary_T7_candidate_cover.py').read_text();body=src[src.index(' from functools import lru_cache'):];body=body.replace('K.','E.').replace('T=E.convert(7)','T=E.convert(2)').replace('assert lam==-(mu+tt/4)','assert lam==4*mu+tt').replace('assert Ad==E.convert(-90)and Cmu==E.convert(-378)','assert Ad==E.convert(-10)and Cmu==E.convert(-8)').replace('assert T-2 and Ad and Cmu and T-4','assert Ad and Cmu and T-4').replace('E.convert(2304*63)','E.convert(-4608)').replace('xi=[E.one,eta,rr,eta*rr]','xi=[E.one,E(eta),rr,E(eta)*rr]');i=body.index(" flag=next(c for c in flags['results']");j=body.index(' _,rank=nmod_mat',i);body=body[:i]+''' flag=next(c for c in flags['results']if c['case']==label);prime,im,tp,theta,rm,tm=flag['embedding_for_pivots_only']
 def sampleK(co):
  out=0
  for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
 def sample(co):return(sampleK(co.a)+rm*sampleK(co.b))%prime
'''+body[j:];body=body.replace('2412_binary_T7_candidate_cover','2431_binary_T2_old_B_candidate_cover').replace('T7','T2_OLD_B').replace('EntireclosedT2_OLD_BcandidatecoverwithtwoMUvalues,6pointseach;companionflagsbothASbycyclicapolarrecognition','T2oldBcandidatecoverwithtwoMUvalues,6pointseach; extraBhandledseparately')
setup='''flags=json.loads(Path('work/2430_binary_T2_old_B_finite_flags.json').read_text());assert len(flags['results'])==2
case_results=[]
for sign in [1,-1]:
 label='eta_plus'if sign==1 else'eta_minus';eta=sign*ii*tt;S=(K.one+18*sign*ii)/25;Fr=NativeQuadraticFunctionField(Adapter(),S);rr=Fr.generator;mu=Fr(-(tt+3*eta)/20);E=Fr;E.convert=lambda v:E(K.convert(v))
 def mapH(co):return mapB(co.a)+eta*mapB(co.b)
 def mapF(co):return Fr(mapH(co.a))+rr*Fr(mapH(co.b))
 assert Fr(mapH(ns['S']))==rr*rr
'''
Path('work/2431_binary_T2_old_B_candidate_cover.py').write_text(header+setup+body)
