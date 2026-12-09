from pathlib import Path
src=Path('work/2412_binary_T7_candidate_cover.py').read_text();header=src[:src.index('flags=json.loads')];header=header.replace('s.I,s.sqrt(2),s.sqrt(3),s.sqrt(7)','s.I,s.sqrt(2),s.sqrt(3),s.sqrt(5)').replace('K.from_sympy(s.sqrt(7))','K.from_sympy(s.sqrt(2)*(3+s.I)/2)').replace('K.from_sympy(s.sqrt(3))','K.from_sympy(s.sqrt(6)*(1+s.I)/2)').replace('s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(7)','s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(5)')
setup='''flags=json.loads(Path('work/2448_binary_L0_good_finite_flags.json').read_text());assert len(flags['results'])==2
case_results=[]
for sigma in [1,-1]:
 label='T_imag_plus'if sigma==1 else'T_imag_minus';tt=K.from_sympy(s.sqrt(2)*(3+sigma*s.I)/2);eta=K.from_sympy(3*s.sqrt(2)*(1+3*sigma*s.I)/2);rr=K.from_sympy(s.sqrt(15)*(4-7*sigma*s.I)/65);T=tt*tt;Ad=T*T-25*T+36;Bd=T*T-23*T+40;mu=(-tt*Bd+6*eta)/(4*Ad);memo.clear();powers={0:K.one}
 def mapH(c):return mapB(c.a)+eta*mapB(c.b)
 def mapF(c):return mapH(c.a)+rr*mapH(c.b)
 assert mapH(ns['S'])==rr*rr
'''
body=src[src.index(' from functools import lru_cache'):];body=body.replace('T=K.convert(7)','T=tt*tt').replace('assert lam==-(mu+tt/4)','assert lam==-(T-6)*(mu+tt/4)').replace('assert Ad==K.convert(-90)and Cmu==K.convert(-378)','assert Ad and Cmu and T*T-8*T+25==K.zero').replace('K.convert(2304*63)','2304*(T-4)*(4*T-7)')
i=body.index(" flag=next(c for c in flags['results']");j=body.index(' _,rank=nmod_mat',i);body=body[:i]+''' flag=next(c for c in flags['results']if c['T_imag_sign']==sigma);prime,im,m2,m3,m5,theta,tm=flag['embedding']
 def sample(co):
  out=0
  for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
'''+body[j:];body=body.replace('2412_binary_T7_candidate_cover','2450_binary_L0_good_candidate_cover').replace('T7','L0_GOOD')
Path('work/2450_binary_L0_good_candidate_cover.py').write_text(header+setup+body)
