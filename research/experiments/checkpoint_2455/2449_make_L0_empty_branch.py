from pathlib import Path
src=Path('work/2412_binary_T7_candidate_cover.py').read_text();header=src[:src.index('flags=json.loads')];header=header.replace('s.I,s.sqrt(2),s.sqrt(3),s.sqrt(7)','s.I,s.sqrt(2)').replace('K.from_sympy(s.sqrt(7))','K.from_sympy(s.sqrt(2)*(3+s.I)/2)').replace('K.from_sympy(s.sqrt(3))','K.one').replace('s.I+s.sqrt(2)+s.sqrt(3)+s.sqrt(7)','s.I+s.sqrt(2)')
setup='''case_results=[]
for sigma in [1,-1]:
 label='T_imag_plus'if sigma==1 else'T_imag_minus';tt=K.from_sympy(s.sqrt(2)*(3+sigma*s.I)/2);eta=K.from_sympy(-3*s.sqrt(2)*(1+3*sigma*s.I)/2);rr=K.zero;T=tt*tt;Ad=T*T-25*T+36;Bd=T*T-23*T+40;mu=(-tt*Bd+6*eta)/(4*Ad);memo.clear();powers={0:K.one}
 def mapH(c):return mapB(c.a)+eta*mapB(c.b)
 def mapF(c):return mapH(c.a)+rr*mapH(c.b)
 assert mapH(ns['S'])==K.zero
'''
body=src[src.index(' from functools import lru_cache'):];body=body[:body.index(' case_results.append(')];body=body.replace('T=K.convert(7)','T=tt*tt').replace('assert lam==-(mu+tt/4)','assert lam==-(T-6)*(mu+tt/4)').replace('assert Ad==K.convert(-90)and Cmu==K.convert(-378)','assert Ad and Cmu and T*T-8*T+25==K.zero').replace('K.convert(2304*63)','2304*(T-4)*(4*T-7)').replace(" assert sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),K.zero)"," assert not sum((c*ff**((a-b)//3)for(a,b),c in P2.items()),K.zero)")
i=body.index(" flag=next(c for c in flags['results']");j=body.index(' _,rank=nmod_mat',i);body=body[:i]+''' prime=1009;im=469;m2=439;theta=im+m2
 def sample(co):
  out=0
  for a in co.to_list():out=(out*theta+int(a.numerator)*pow(int(a.denominator),-1,prime))%prime
  return out
'''+body[j:];body=body.replace('T7','L0_EMPTY')
footer=''' case_results.append({'T_imag_sign':sigma,'status':'PASS','r':0,'A_necessary_identities':3,'D_by_J':True,'residual_monomials':len(mons),'residual_original_Pf_span_rank':rank,'P2_functional_value':0,'conclusion':'P2 belongs to original reduced Pf ideal, hence Punit fiber empty'})
 Path('work/2449_binary_L0_r0_empty_branch.json').write_text(json.dumps({'scope':'Exact fullr0branch Punit exclusion usingoriginalA/J/residualPfspan, bothT4±3i','cases':case_results,'seconds':time.monotonic()-start},indent=2)+'\\n');print('PASS ENTIRE_L0_R_ZERO_BRANCH_EMPTY',sigma,'SECONDS',time.monotonic()-start,flush=True)
'''
Path('work/2449_binary_L0_r0_empty_branch.py').write_text(header+setup+body+footer)
