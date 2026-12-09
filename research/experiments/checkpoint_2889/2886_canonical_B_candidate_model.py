from pathlib import Path
import json,time,sympy as s
start=time.monotonic();x,r=s.symbols('x r',real=True);xi,rho,eta,Y=s.symbols('xi rho eta Y',real=True);data=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_II_simultaneous_surface_generic_AS.json').read_text());ell=json.loads(Path('work/2840_canonical_full_kernel.json').read_text())['original_coordinate_weights_ell'];K=s.QQ.frac_field(xi,eta);Q=s.Poly(rho*rho-xi*xi+4*eta,rho,domain=K)
def descend(expr):
 pn,pd=s.cancel(expr).as_numer_denom();pn=s.Poly(pn,xi,rho,Y,domain=s.QQ);pd=s.Poly(pd,xi,rho,Y,domain=s.QQ);rn={m[-1]%3 for m,c in pn.terms()};rd={m[-1]%3 for m,c in pd.terms()};assert len(rn)==len(rd)==1 and rn==rd;(res,)=rn
 def image(pp):return sum(c*xi**a*rho**b*eta**((ey-res)//3)for(a,b,ey),c in pp.terms())
 num=s.Poly(image(pn),rho,domain=K).rem(Q);den=s.Poly(image(pd),rho,domain=K).rem(Q);answer=(num*den.invert(Q)).rem(Q);assert(num-answer*den).rem(Q).is_zero
 for co in answer.rep.to_list():assert len(co.denom)==1 and all(m[0]==0 for m in co.denom)
 return answer
values=[]
for j,co in enumerate(data['u']):
 original=s.sympify(co,locals={'x':x,'r':r});answer=descend(original.subs({x:xi/Y,r:rho/Y})*Y**(2-ell[j]));values.append(s.factor(answer.as_expr()));print('CANONICAL_NONZERO_U',j,values[-1],time.monotonic()-start,flush=True)
assert s.cancel(values[10]-eta-rho)==0 and values[11]==1
originalP=r**2*((x+3*r)*(x**2-r**2)-8)*((x+r)*(x-r)**2-8)**4/(32*(x+r)**5*(x-r)**6);PP=descend(originalP.subs({x:xi/Y,r:rho/Y})*Y**6);expected=rho*rho*(xi+3*rho-2)*(xi-rho-2)**4/(32*(xi-rho));n,d=s.fraction(s.cancel(expected));assert(s.Poly(n,rho,domain=K)-PP*s.Poly(d,rho,domain=K)).rem(Q).is_zero
out={'status':'EXACT_CANONICAL_ORIGINAL_B_FAMILY_MODEL','scope':'Constructed B-family model, not yet original nonzerochart candidate completeness.','coordinates':list(map(str,values)),'parameter_relation':'rho^2-xi^2+4*eta','V10':'eta+rho','P_compact':str(expected),'P_affine_in_rho':str(PP.as_expr()),'original_to_canonical':'xi=x*y,eta=y^3,rho=y*r; normalized V11=1 by top scalar y^2','coordinate_denominators':'powers of eta only after reduction','candidate_open':'eta*rho*(xi+3*rho-2)*(xi-rho-2) != 0','seconds':time.monotonic()-start};Path('work/2886_canonical_B_candidate_model.json').write_text(json.dumps(out,indent=2)+'\n');print('CANONICAL_B_MODEL_EXACT_DESCENT_PASS',time.monotonic()-start,flush=True)
