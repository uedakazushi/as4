from pathlib import Path
import json
slug='scalar_quarter_one_point_fat_net_complete'
names=['W3_c','W3_cd','W3_ad','WS_ac','W21_ct','W21_act','WG_apcq','W21_ct_m1','W21_act_0','W21_act_1','W21_act_m1','WG_apc'];fams=[]
for name in names:
 r=json.loads(Path('work/349_'+name+'_full.json').read_text());r['name']=name
 p=Path('work/349_'+name+'_cycle.json')
 if p.exists():r['cycle']=json.loads(p.read_text())
 fams.append(r)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_plane_pencil_excluded.py').read_text();head=src[:src.index('models={')].replace('scalar_quarter_one_point_plane_pencil_excluded',slug)
models="""p0,q=s.symbols('p0 q');QG=[a*c,a*d,c*d,a*a+c*c+d*d];Q21=[a*a,c*c,d*d,a*(c+d)];Q3=[a*a,a*c,d*d,a*d-c*c];QS=[a*a,c*c,c*d,d*d]
models={
 'W3_c':([b*c]+Q3,[t],5,6,24-24*s.I),
 'W3_cd':([b*(c+d)]+Q3,[t],4,12,-192),
 'W3_ad':([b*(a+d)]+Q3,[t],4,6,-192*s.I),
 'WS_ac':([b*(a+c)]+QS,[t],4,1,-128),
 'W21_ct':([b*(c+t*d)]+Q21,[t],4,-t*t,128*s.I*t*t*(t-1)**3*(t+1)),
 'W21_act':([b*(a+c+t*d)]+Q21,[t],4,-t*t*(t-1),128*t*t*(t-1)**3*(t+1)),
 'WG_apcq':([b*(a+p0*c+q*d)]+QG,[p0,q],4,q*(p0-q)*(p0+q),-4*s.I*p0*q*q*(p0-q)*(p0+q)),
 'W21_ct_m1':([b*(c-d)]+Q21,[t],5,3,-384*s.I),
 'W21_act_0':([b*(a+c)]+Q21,[t],4,1,128),
 'W21_act_1':([b*(a+c+d)]+Q21,[t],5,1,-128),
 'W21_act_m1':([b*(a+c-d)]+Q21,[t],5,9,384),
 'WG_apc':([b*(a+p0*c)]+QG,[p0],5,p0*p0,(1-s.I)*p0**4/2)
};assert len(proof['families'])==12;hzero=[];cycles=[]
expected_cycle_det={'W3_cd':(-8*s.I,3),'W3_ad':(2*s.I,3),'WS_ac':(2*s.I,3),'W21_ct':(-2*s.I,3),'W21_act':(2*s.I,3),'WG_apcq':(8*s.I,3),'W21_act_0':(2*s.I,2)}
"""
body=src[src.index("for rec in proof['families']:"):src.index(" if tail=='C_cd00':")]
body=body.replace("tail=name.removeprefix('one_pencil_');U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);", "tail=name;U,pars,n,kdet,mdet=models[name];")
body+=''' if 'cycle'not in rec:assert HH==[0]*6;hzero.append(name);print('H_ZERO_FULL_KERNEL',name,flush=True);continue
 cr=rec['cycle'];ell=s.sympify(cr['ell']);emm=s.sympify(cr['m']);col=cr['columns'][1];F=Z*phaseinv*C0;T=s.Matrix(cr['coefficient_matrix']);aa=s.Matrix([s.Poly(ell,*Y).coeff_monomial(v)for v in Y]);bb=s.Matrix([s.Poly(emm,*Y).coeff_monomial(v)for v in Y]);P=s.Matrix.hstack(s.kronecker_product(aa,bb),s.kronecker_product(bb,aa));assert(P*T-F[:,[0,col]]).applyfunc(s.expand)==s.zeros(16,2)
 const,idx=expected_cycle_det[name];assert s.expand(T.det()-const*z[idx]**2)==0
 assert C0[0,:].subs(z[idx],0)==s.zeros(1,11)
 # If z[idx]=0, the actual symmetric projection lacks its independent b*ell generator.
 cycles.append(name);print('UNIFORM_TWO_CYCLE',name,flush=True)
assert len(hzero)==5 and len(cycles)==7
'''
tail=Path('work/349_verifier_tail.txt').read_text();Path('code/verify_'+slug+'.py').write_text(head+models+body+tail)
