import sys,json,sympy as s,re
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
u,t=s.symbols('u T');x1,x2,x3,ii=s.symbols('x1 x2 x3 ii');K=s.QQ_I.frac_field(u);loc={str(q):q for q in[u,x1,x2,x3,ii]};text=Path('work/1510_lambda3_corner_generic_pointscheme_reduced.out').read_text();gs=[s.sympify(line.split('=',1)[1].replace('^','**'),locals=loc)for line in text.splitlines()if re.match(r'G\[\d+\]=',line)];fac=json.loads(Path('work/1515_lambda3_corner_generic_point_factors_report.json').read_text());sampleT=39;prime=101;ip=10

def gf(expr):
 expr=s.cancel(expr.subs({u:1,t:sampleT},simultaneous=True));a,b=s.expand(expr).as_real_imag();return(int(a.p)*pow(int(a.q)%prime,-1,prime)+ip*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime
pts={0:s.Matrix([1,0,0,0]),9:s.Matrix([0,1,0,0]),10:s.Matrix([0,0,1,0])};oldpts=json.loads(Path('work/1502_lambda3_corner_modular_points_report.json').read_text())['points']
for record in fac:
 p=s.Poly(s.sympify(record['polynomial'],locals=loc),x3,domain=K)
 if p.degree()!=2:continue
 aa,bb,cc=[p.coeff_monomial(x3**j)for j in(2,1,0)];assert not K.from_sympy(s.cancel(s.discriminant(p.as_expr(),x3)-(8*u*u-2)/16));q=p.monic()
 def rem(expr):
  num,den=s.cancel(expr).as_numer_denom();return(s.Poly(num,x3,domain=K).rem(q)*s.Poly(den,x3,domain=K).invert(q)).rem(q)
 p2=s.Poly(gs[2],x2,domain=K.poly_ring(x3));c2=rem(-p2.coeff_monomial(1)/p2.coeff_monomial(x2));p1=s.Poly(gs[4],x1,domain=K.poly_ring(x2,x3));c1=rem(s.cancel(-p1.coeff_monomial(1)/p1.coeff_monomial(x1)).subs(x2,c2.as_expr()))
 for sign in(1,-1):
  root=s.cancel((-bb+sign*t/4)/(2*aa));point=s.Matrix([1,s.cancel(c1.as_expr().subs(x3,root)),s.cancel(c2.as_expr().subs(x3,root)),root]);sample=[gf(c)for c in point];idx=oldpts.index(sample);pts[idx]=point;print('GENERIC_QUADRATIC_POINT',idx,[str(s.factor(c))for c in point],flush=True)
assert set(pts)=={0,4,5,7,8,9,10}
base=json.loads(Path('work/1503_lambda3_onezero_corner_exact_filtration_report.json').read_text());oldkeys=base['point_original_indices'];oldtable={int(j):tuple(row)for j,row in base['filtration'].items()};keys=[0,4,5,7,8,9,10];table={j:(small,keys.index(10 if j==base['full']else oldkeys[letter]),target)for j,(small,letter,target)in oldtable.items()};spans={1:[0],5:[4],6:[5],8:[7],9:[8],55:[4,9],17:[0,5],70:[7,9],108:[0,4,7],113:[0,5,7],114:[0,5,8],283:[7,8,9]};spaces={0:s.zeros(0,4),base['full']:s.eye(4)}
for j,inds in spans.items():spaces[j]=s.Matrix([list(pts[k])for k in inds])
D=build_model(False,'simple3_lambda3');v=D['symbols'];data=json.loads(Path('work/1495_lambda3_onezero_F0_corner_1_hilbert_report.json').read_text());su={v[int(key[1:])]:s.sympify(text,locals={'u':u})for key,text in data['values'].items()};C=D['matrix'].subs(su,simultaneous=True);W=(D['frame']*C*D['frame'].T).applyfunc(s.cancel);localization=u*(4*u*u+1)*(4*u*u-1)*(8*u*u+1)*(32*u**4-8*u*u+1);inputs={'scope':'Proposeduniformcornerplusfiltration;PASSrequiresallunitnormandcolonchecks','localization':str(localization),'L':str(8*u*u-2),'point_indices':keys,'points':[[str(c)for c in pts[j]]for j in keys],'subspaces':{j:[[str(c)for c in row]for row in S.tolist()]for j,S in spaces.items()},'filtration':table,'full':base['full']};Path('work/1519_lambda3_corner_uniform_filtration_inputs.json').write_text(json.dumps(inputs,indent=2)+'\n');report=certify_quadratic_cover_filtration(list(W),u,t,8*u*u-2,spaces,[pts[j]for j in keys],table,base['full'],localization,sample_n=1,sample_t=s.Integer(sampleT),sample_prime=101,sample_i=10);Path('work/1519_lambda3_corner_uniform_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('CORNER_UNIFORM_QUADRATIC_FILTRATION_PASS',flush=True)
