from pathlib import Path
src=Path('work/2412_binary_T7_candidate_cover.py').read_text();header=src[:src.index('flags=json.loads')];header=header.replace('s.I,s.sqrt(2),s.sqrt(3),s.sqrt(7)','s.I,s.sqrt(2),s.sqrt(5)').replace('K.from_sympy(s.sqrt(7))','K.from_sympy((s.sqrt(10)+s.I*s.sqrt(2))/2)').replace('K.from_sympy(s.sqrt(3))','K.from_sympy((s.sqrt(2)+s.I*s.sqrt(10))/2)').replace('s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(7)','s.I+s.sqrt(2)+s.sqrt(5)')
setup='''flags=json.loads(Path('work/2441_binary_M0_exact_flags.json').read_text());assert len(flags['results'])==2
case_results=[]
eta0=K.from_sympy(s.sqrt(10)*(5-7*s.I*s.sqrt(5))/10)
for sign,rr in [(1,K.from_sympy((1+4*s.I*s.sqrt(5))/27)),(-1,K.from_sympy(2*s.sqrt(10)/15-s.I*s.sqrt(2)/3))]:
 label='eta_positive'if sign==1 else'eta_negative';eta=sign*eta0;T=tt*tt;Ad=T*T-25*T+36;Bd=T*T-23*T+40;mu=(-tt*Bd+6*eta)/(4*Ad)
 def mapH(c):return mapB(c.a)+eta*mapB(c.b)
 def mapF(c):return mapH(c.a)+rr*mapH(c.b)
 assert mapH(ns['S'])==rr*rr
'''
body=src[src.index(' from functools import lru_cache'):];body=body.replace('T=K.convert(7)','T=tt*tt').replace('assert lam==-(mu+tt/4)','assert lam==-(T-6)*(mu+tt/4)').replace('assert Ad==K.convert(-90)and Cmu==K.convert(-378)','assert Ad and Cmu and T*T-4*T+9==K.zero').replace('K.convert(2304*63)','2304*(T-4)*(4*T-7)')
i=body.index(" flag=next(c for c in flags['results']");j=body.index(' _,rank=nmod_mat',i);body=body[:i]+''' flag=next(c for c in flags['results']if c['eta_sign']==sign);prime,im,m2,m5,theta,tm=flag['embedding']
 def sample(co):
  out=0
  for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
'''+body[j:];body=body.replace("flag['nonzero_pivot_norms']","flag['verified_nonzero_norms']").replace('2412_binary_T7_candidate_cover','2442_binary_M0_candidate_cover').replace('T7','M0')
Path('work/2442_binary_M0_candidate_cover.py').write_text(header+setup+body)
