"""Exclude the entire adjacent-shared open set with nonzero x0*x5.
Finite exact identities, all special values retained. Independent audit pending.
"""
from pathlib import Path
import json
import sympy as s
from verify_cy_zero_commutators_four_simple_diagonal_open_complete import setup
from verify_cy_zero_commutators_four_simple_second_shared_open_complete import elimination
from verify_cy_rankthree_secant_jordan_regular import UnitLinear
from exact_multivariate_hilbert import FractionField,hilbert

def main():
 lam,x,g,U,Km,A,B,C,J,D,R=setup();p,f,u,c,b,v=x[2],x[5],x[6],x[8],x[11],x[13];d=(p-1)*f-1;delta=s.symbols('delta');ini={x[0]:1,x[1]:1,x[3]:0,x[4]:1}
 base,es,tr=elimination(D,ini,lam,[p,f,u,c,b,v],extra_units=[d]);sub,es,tr2=elimination(s.Matrix(es),{},lam,[p,f,u,c,b],extra_units=[d]);base={k:s.cancel(s.sympify(val).subs(sub,simultaneous=True)) for k,val in base.items()};base.update(sub)
 h=(lam+1)**2*b;t=h-lam**2*c;L=-(p-1)*h+lam*(lam+2)*(p-1)*c+2*lam*(lam+1)*u;P1=lam**2*(lam+1)**2+16*d*c*(h+lam**2*c);P2=P1+lam*(lam+1)**2
 K=s.QQ.frac_field(lam,p,f,c,delta);lin=UnitLinear(K,[lam,lam+1,f,d,c,delta])
 def has_unit(eqs,target):
  for e in eqs:
   ratio=s.cancel(e/target)
   if ratio and not(ratio.free_symbols-{lam,p,f,c,delta}) and lin.isunit(K.from_sympy(ratio)):return str(ratio)
  raise AssertionError(('no unit equation',target))
 units=[has_unit(es,f*t*P1),has_unit(es,L*P2)];assert s.expand(P2-P1-lam*(lam+1)**2)==0
 report={'unit_elimination':tr+tr2,'residuals':list(map(str,es)),'product_factors':list(map(str,[f*t*P1,L*P2])),'product_units':units,'incompatible_factors_difference':str(lam*(lam+1)**2)}
 # Reparameterize p=1+(delta+1)/f; f and delta are nonzero.
 newp=1+(delta+1)/f;ren=[s.cancel(e.subs(p,newp)) for e in es]
 def reduce_square(e,q):
  nn,dd=s.fraction(s.cancel(e));domain=s.QQ.frac_field(lam,p,f,delta,u);nn=s.rem(nn,c*c-q,c,domain=domain);dd=s.rem(dd,c*c-q,c,domain=domain);assert dd!=0;return s.factor(s.cancel(nn/dd))
 def has_unit_mod_linear(eqs,var,value,q):
  for e in eqs:
   coefficient=s.cancel(s.diff(e,var))
   if not coefficient or var in coefficient.free_symbols:continue
   if coefficient.free_symbols-{lam,p,f,c,delta}:continue
   if lin.isunit(K.from_sympy(coefficient)) and reduce_square(e-coefficient*(var-value),q)==0:return str(coefficient)
  raise AssertionError(('missing quotient-ring linear pivot',var,value))
 # A: t=L=0, using the verified coefficient lambda*(lambda+2).
 Avals={b:lam**2*c/(lam+1)**2,u:-(delta+1)*c/(f*(lam+1))};ea=[s.factor(s.cancel(e.subs(Avals,simultaneous=True))) for e in ren]
 report['A_zero_c_contradiction']=has_unit([s.cancel(e.subs(c,0)) for e in ea],1)
 qa=16*delta*c*c+(lam+1)**2;report['A_quadratic_unit']=has_unit(ea,qa)
 ra=[reduce_square(e,-(lam+1)**2/(16*delta)) for e in ea];report['A_delta_unit']=has_unit(ra,delta+1);report['A_final_contradiction']=has_unit([s.cancel(e.subs(delta,-1)) for e in ra],1)
 report['A_reduced_residuals']=list(map(str,ra));print('A EXCLUDED AT ALL PARAMETERS',flush=True)
 # B: t=P2=0. c^2=q is a unit, so c!=0.
 eb=[s.cancel(e.subs(b,lam**2*c/(lam+1)**2)) for e in ren];q=-(lam+1)**3/(32*delta*lam);rb=[reduce_square(e,q) for e in eb];kv=((lam-1)*f-1)/(lam*f);report['B_u_pivot_unit']=has_unit_mod_linear(rb,u,kv*c,q)
 rb=[reduce_square(e.subs(u,kv*c),q) for e in rb];dv=2*(1-(lam*lam-1)*f)/(lam*(lam+1));report['B_delta_pivot_unit']=has_unit(rb,delta-dv)
 rb2=[s.factor(s.cancel(e.subs(delta,dv))) for e in rb];obstruction=(lam*lam-1)*f-1;report['B_final_obstruction_unit']=has_unit(rb2,obstruction);assert s.cancel(dv+2*obstruction/(lam*(lam+1)))==0
 report['B_contradiction']='The last equation forces obstruction=0, hence delta=dv=0, contrary to the open-set assumption.'
 print('B EXCLUDED AT ALL PARAMETERS',flush=True)
 # C: P1=L=0. P1 forces c!=0; solve b and u using only allowed units.
 bv=-lam**2*c/(lam+1)**2-lam**2/(16*delta*c);uv=s.cancel((delta+1)*((lam+1)**2*bv-lam*(lam+2)*c)/(2*f*lam*(lam+1)));cv={b:bv,u:uv};ec=[]
 assert s.cancel(P1.subs(p,newp).subs(cv,simultaneous=True))==0 and s.cancel(L.subs(p,newp).subs(cv,simultaneous=True))==0
 for e in ren:ec.append(s.factor(s.cancel(e.subs(cv,simultaneous=True))))
 qc=16*delta*(delta+2)*c*c+(lam+1)**2;report['C_quadratic_unit']=has_unit(ec,qc)
 # This equation rules out delta=-2 and makes c a unit.
 q=-(lam+1)**2/(16*delta*(delta+2));rc=[reduce_square(e,q) for e in ec];polys=[]
 for e in rc:
  if not e:continue
  poly=s.Poly(s.together(e).as_numer_denom()[0],c);assert len(poly.terms())==1
  polys.append(poly.LC())
 sat=s.symbols('sat');satrel=sat*lam*(lam+1)*delta*f*(delta+2)-1;G=s.groebner(polys+[satrel],sat,f,delta,lam,domain=s.QQ);target=s.groebner([f-1,delta+1,satrel],sat,f,delta,lam,domain=s.QQ);assert G==target
 report['C_reduced_residuals']=list(map(str,rc));report['C_saturated_groebner']=list(map(str,G));families={}
 for eta in [-1,1]:
  cc=eta*(lam+1)/4;assert all(s.cancel(e.subs({delta:-1,f:1,c:cc},simultaneous=True))==0 for e in ec)
  values={p:1,f:1,u:0,b:0,c:cc};vv={**{k:s.cancel(s.sympify(val).subs(values,simultaneous=True)) for k,val in base.items()},**values};assert all(s.cancel(e.subs(vv,simultaneous=True))==0 for e in D);RR=R.subs(vv,simultaneous=True).applyfunc(s.cancel);field=FractionField([lam]);rels=[[(i//4,i%4,field.from_sympy(RR[i,j])) for i in range(16) if RR[i,j]] for j in range(6)];dims,rep=hilbert(rels,field,3);assert dims==[1,4,10,21];families[str(eta)]={'values':{str(k):str(val) for k,val in vv.items()},'dimensions':dims,'exact_ranks':rep}
 report['C_all_solutions_and_exclusion']=families
 out={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'x0=x1=x4=1,x3=0,x5!=0,(x2-1)*x5-1!=0 and full monomial orbit','coverage_and_exclusion':report,'conclusion':'Every D=0 solution in the stated open set belongs to one of two explicit rational one-parameter families with generic degree3 dimension21. All specializations also have degree3 dimension>=21, so no target AS-regular algebra occurs.','limitations':['The determinant-zero boundary, full shared chart, CI(2,3),CI(2,4), global classification, independent audit and novelty remain incomplete.']}
 Path('certificates/cy_zero_commutators_four_simple_adjacent_shared_nonzero_open_excluded_certificate.json').write_text(json.dumps(out,ensure_ascii=False,indent=2)+'\n');print('PASS: full adjacent shared nonzero open set excluded')

if __name__=='__main__':main()
