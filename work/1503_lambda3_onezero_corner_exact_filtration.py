import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from scalar_quarter_finite_three_model import build_model
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
u,t,n=s.symbols('u T n');Kmod=s.GF(101);ii=10;sampleT=39;assert sampleT*sampleT%101==6;pointsrec=json.loads(Path('work/1502_lambda3_corner_modular_points_report.json').read_text());rec=json.loads(Path('work/1502_lambda3_corner_modular_filtration_report.json').read_text());table={int(j):tuple(row)for j,row in rec['filtration'].items()};keys=sorted(set(edge[1]for edge in table.values()));x=s.symbols('x1 x2 x3');loc=dict(zip(map(str,x),x));gs=[s.sympify(line.split('=',1)[1].replace('^','**'),locals=loc)for line in Path('work/1501_lambda3_onezero_corner_points0.out').read_text().splitlines()if line.startswith('G[')];Q=s.QQ_I

def red(expr):
 pp=s.Poly(s.cancel(expr),t,domain=Q);return s.expand(sum(co*6**(j//2)*t**(j%2)for(j,),co in pp.terms()))
def gf(expr):
 expr=red(expr).subs(t,sampleT);a,b=s.expand(expr).as_real_imag();return(int(a.p)*pow(int(a.q)%101,-1,101)+ii*int(b.p)*pow(int(b.q)%101,-1,101))%101
pts={0:s.Matrix([1,0,0,0]),9:s.Matrix([0,1,0,0]),10:s.Matrix([0,0,1,0]),11:s.Matrix([0,0,0,1])};factors=s.factor_list(gs[0],extension=s.I)[1]
for fac,e in factors:
 pp=s.Poly(fac,x[2],domain=Q)
 if pp.degree()!=2:continue
 bb=pp.coeff_monomial(x[2]);disc=s.factor(s.discriminant(pp.as_expr(),x[2]));co=s.sqrt(s.simplify(disc/6)).expand(complex=True);co=s.simplify(co);assert s.expand(co*co*6-disc)==0
 for sg in(1,-1):
  root=s.expand((-bb+sg*co*t)/2);modroot=gf(root);idx=next(j for j,p in enumerate(pointsrec['points'])if p[0]==1 and p[3]==modroot);p2=s.Poly(gs[1],x[1],domain=Q.poly_ring(x[2]));expr2=s.cancel(-p2.coeff_monomial(1)/(p2.coeff_monomial(x[1])));expr2=s.rem(s.together(expr2).as_numer_denom()[0],pp.as_expr(),x[2])/s.rem(s.together(expr2).as_numer_denom()[1],pp.as_expr(),x[2])if False else expr2
  # Reduce rational functions modulo the irreducible quadratic before substitution.
  def remainder(expr):
   num,den=s.cancel(expr).as_numer_denom();return s.rem(num*s.invert(den,pp.as_expr(),x[2]),pp.as_expr(),x[2],domain=Q)
  c2=remainder(expr2);p1=s.Poly(gs[3],x[0],domain=Q.poly_ring(x[1],x[2]));c1=remainder(s.cancel(-p1.coeff_monomial(1)/p1.coeff_monomial(x[0])).subs(x[1],c2));point=s.Matrix([1,red(c1.subs(x[2],root)),red(c2.subs(x[2],root)),root]);assert [gf(c)for c in point]==pointsrec['points'][idx];pts[idx]=point
assert set(pts)==set(range(12));points=[pts[j]for j in keys];table={j:(small,keys.index(letter),target)for j,(small,letter,target)in table.items()};spaces={0:s.zeros(0,4)}
for j in table:
 if j==rec['full']:spaces[j]=s.eye(4);continue
 target=DM.from_Matrix(s.Matrix(rec['subspaces'][j])).convert_to(Kmod);mr=DM.zeros((0,4),Kmod);rows=[]
 for key in keys:
  mp=DM.from_Matrix(s.Matrix([[gf(c)for c in pts[key]]])).convert_to(Kmod)
  if target.vstack(mp).rank()!=target.shape[0]or mr.vstack(mp).rank()==mr.shape[0]:continue
  rows.append(list(pts[key]));mr=mr.vstack(mp)
  if mr.shape[0]==target.shape[0]:break
 assert mr.shape[0]==target.shape[0];spaces[j]=s.Matrix(rows)
D=build_model(True,'simple3_lambda3');v=D['symbols'];data=json.loads(Path('work/1495_lambda3_onezero_F0_corner_1_hilbert_report.json').read_text());su={v[int(key[1:])]:s.cancel(s.sympify(text,locals={'u':u}).subs(u,1))for key,text in data['values'].items()};C=D['matrix'].subs(su,simultaneous=True);W=(D['frame']*C*D['frame'].T).applyfunc(s.expand);report=certify_quadratic_cover_filtration(list(W),n,t,s.Integer(6),spaces,points,table,rec['full'],s.Integer(1),sample_n=0,sample_t=s.Integer(sampleT),sample_prime=101,sample_i=10);report.update({'scope':'OneexplicitonezeroF0corneru1candidate,exactQQ(i,sqrt6)Koszulfiltration;familyregularitynotyetproved','values':{str(q):str(p)for q,p in su.items()},'point_original_indices':keys,'points':[[str(c)for c in p]for p in points],'subspaces':{j:[[str(c)for c in row]for row in S.tolist()]for j,S in spaces.items()},'filtration':table,'full':rec['full'],'W':[[str(c)for c in row]for row in W.tolist()]});Path('work/1503_lambda3_onezero_corner_exact_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('ONEZERO_CORNER_EXACT_KOSZUL_FILTRATION_PASS',flush=True)
