from pathlib import Path
import json,sympy as S,time
st=time.monotonic();fam=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));H,y,w,f=S.symbols('H y w f');xs=1/H+y*H-H*H;loc={'hh':H,'y':y,'x':xs,'t':S.Integer(0),'v4':S.Integer(1),'v5':f}
delta=S.factor(S.sympify(fam['auxiliary_denominator'].replace('^','**'),locals=loc));nums=[S.factor(S.sympify(q.replace('^','**'),locals=loc))for q in fam['auxiliary_numerators']];vals=[S.factor(q/delta)for q in nums];u,g,jj=vals;pp=S.factor(4*(xs*f+y*jj-g)/(xs*y+1))
print('DEN',delta,'C',-u,'G',g,'J',jj,'P',pp,flush=True)
# Homogeneous w: the auxiliary u has a constant term proportional to w.
C=S.factor((-u).subs(f,0).subs({},simultaneous=True));coC=S.factor(S.diff(C,w))
print('SECONDS',time.monotonic()-st)
Path('work/5209_Sunit_universal_odd_coordinates.json').write_text(json.dumps({'x':str(xs),'auxden':str(delta),'u_w1':str(u),'g':str(g),'j':str(jj),'p':str(pp)},indent=2)+'\n')
