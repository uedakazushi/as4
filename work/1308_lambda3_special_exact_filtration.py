import sys,json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix as DM
sys.path.insert(0,'code')
from apolar_quadratic_cover_filtration import certify_quadratic_cover_filtration
# Reconstruct the actual rational Gaussian potential, before any finite-field step.
exec(Path('work/1305_lambda3_special_modular_filtration.py').read_text().split('pointsrec=')[0])
Wexact=W;w=list(Wexact);rec=json.loads(Path('work/1305_lambda3_special_modular_filtration_report.json').read_text());pr=json.loads(Path('work/1302_lambda3_special_modular_points_report.json').read_text());prime=pr['prime'];ii=pr['i'];Kmod=s.GF(prime);x=s.Symbol('x3');t=s.Symbol('T');n=s.Symbol('n');L=-s.Rational(6,5)-s.Rational(18,5)*s.I;factors=json.loads(Path('work/1307_lambda3_filtration_point_fields_report.json').read_text());b1=s.Poly(s.sympify(factors[1]['polynomial']),x,domain=s.QQ_I).coeff_monomial(x);sampleT=(2*pr['points'][2][3]+(int(s.re(b1).p)*pow(int(s.re(b1).q),-1,prime)+ii*int(s.im(b1).p)*pow(int(s.im(b1).q),-1,prime)))%prime

def gf(c):
 p=s.cancel(c.subs(t,sampleT));a,b=s.expand(p).as_real_imag();return(int(a.p)*pow(int(a.q)%prime,-1,prime)+ii*int(b.p)*pow(int(b.q)%prime,-1,prime))%prime
assert sampleT*sampleT%prime==gf(L)
lex=s.sympify('['+Path('work/1268_lambda3_special_pointscheme/patch0_basis.txt').read_text().replace('^','**')+']',locals={'x1':s.Symbol('x1'),'x2':s.Symbol('x2'),'x3':x,'ii':s.I});pts={12:s.Matrix([1,0,0,0]),13:s.Matrix([0,1,0,0])}
for factoridx,inds in((1,(2,3)),(2,(8,9))):
 q=s.Poly(s.sympify(factors[factoridx]['polynomial']),x,domain=s.QQ_I);bb=q.coeff_monomial(x);delta=s.discriminant(q.as_expr(),x);rootdiff=t if factoridx==1 else t/(4-s.I);assert s.cancel(rootdiff**2/t**2*L-delta)==0
 xy=[]
 for var,pol in [(s.Symbol('x1'),lex[2]),(s.Symbol('x2'),lex[1])]:
  co=s.diff(pol,var);assert not co.free_symbols;rest=s.Poly(s.cancel(-(pol-co*var)/co),x,domain=s.QQ_I).rem(q);xy.append(rest.as_expr())
 for sg in(1,-1):
  root=s.cancel((-bb+sg*rootdiff)/2);point=s.Matrix([1,*[s.cancel(p.subs(x,root))for p in xy],root]);numeric=[gf(co)for co in point];ind=next(j for j in inds if pr['points'][j]==numeric);pts[ind]=point;print('EXACT_POINT',ind,list(map(str,point)),flush=True)
# Replace the unused quartic point at the final full-space extension by a rational coordinate vector.
full=rec['full'];table={int(j):tuple(row)for j,row in rec['filtration'].items()};small=table[full][0];MS=DM.from_Matrix(s.Matrix(rec['subspaces'][small])).convert_to(Kmod)
for j in range(4):
 point=s.eye(4)[:,j];MP=DM.from_Matrix(point.T).convert_to(Kmod)
 if MS.vstack(MP).rank()==4:pts[15]=point;break
else:raise AssertionError('Fullspaceextensionmissing')
assert table[full][1]==0;table[full]=(table[full][0],15,table[full][2]);keys=sorted(pts);pointlist=[pts[j]for j in keys];table={j:(small,keys.index(letter),target)for j,(small,letter,target)in table.items()};spaces={0:s.zeros(0,4)}
for j in table:
 if j==full:spaces[j]=s.eye(4);continue
 rows=[];MR=DM.zeros((0,4),Kmod);target=DM.from_Matrix(s.Matrix(rec['subspaces'][j])).convert_to(Kmod)
 for key in keys:
  pp=DM.from_Matrix(s.Matrix([[gf(co)for co in pts[key]]])).convert_to(Kmod)
  if target.vstack(pp).rank()!=target.shape[0]or MR.vstack(pp).rank()==MR.shape[0]:continue
  rows.append(list(pts[key]));MR=MR.vstack(pp)
  if MR.shape[0]==target.shape[0]:break
 assert MR.shape[0]==target.shape[0],('Pointspanmissing',j);spaces[j]=s.Matrix(rows)
report=certify_quadratic_cover_filtration(w,n,t,L,spaces,pointlist,table,full,s.Integer(1),sample_n=0,sample_t=s.Integer(sampleT),sample_prime=prime,sample_i=ii);report.update({'scope':'OneexactQQIspeciallambda3candidateoverconstantquadraticextension;notuniformr,sfamilyorcoverage.','points':[[str(c)for c in p]for p in pointlist],'point_original_indices':keys,'subspaces':{j:[[str(c)for c in row]for row in S.tolist()]for j,S in spaces.items()},'W':[[str(c)for c in row]for row in Wexact.tolist()],'sample_prime':prime,'sample_i':ii,'sample_T':sampleT});Path('work/1308_lambda3_special_exact_filtration_report.json').write_text(json.dumps(report,indent=2)+'\n');print('SPECIAL_LAMBDA3_EXACT_KOSZUL_FILTRATION_PASS',flush=True)
