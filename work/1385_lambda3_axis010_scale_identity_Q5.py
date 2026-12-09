import sys,json,time,sympy as s
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.rings import ring
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_polynomial_span import certify_polynomial_span
v=s.symbols('v:15');a=s.Symbol('a');xx=s.symbols('x:12');R,u,r,t,aa,b,p,c,h,j=ring([v[0],v[1],v[6],a,v[2],v[3],v[5],v[10],v[13]],s.QQ);rv=R.gens;lv=dict(zip(map(str,v),v));lx=dict(zip(map(str,xx),xx));data=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());su={v[7]:-v[2],v[8]:2*v[10],v[4]:2*v[5]+a,v[9]:v[10]+v[13]+v[5]+a/4};images=[R.from_expr(s.expand(s.sympify(q,locals=lv).subs(su,simultaneous=True)))for q in data['new_coordinates']]
def sub(q):
 old=s.Poly(s.sympify(q,locals=lx),*xx);out=R.zero
 for mon,co in old.terms():
  term=R(co)
  for im,e in zip(images,mon):
   if e:term*=im**e
  out+=term
 return out
Q=[sub(q)for q in data['Schur_constraints']+json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text())['reduced_Q5']];L=[aa*u+2*(r-t)*b+4*u*j,aa*r+2*r*j+2*r*c-(t+u)*p,aa*(r-2*t+3*u)+4*(r+u)*(h+j)+4*(r-2*t+u)*c];Q+=L;target=aa*(aa*aa*(r-t)*(t+u)+8*t*t*(r-t-u)**2);degree=5;sources=[];labels=[]
for idx,q in enumerate(Q):
 if not q:continue
 total=max(map(sum,q.monoms()));od=max(sum(m[3:])for m in q.monoms());missing=degree-total
 for odddegree in range(min(missing,3-od)+1):
  if(odddegree+od)%2!=1:continue
  for oo in combinations_with_replacement(range(3,9),odddegree):
   for ll in combinations_with_replacement(range(3),missing-odddegree):
    mult=ll+oo;pp=q
    for k in mult:pp*=rv[k]
    sources.append(pp);labels.append({'source':idx,'multiplier':list(mult)})
mons=sorted({m for q in sources+[target]for m in q.monoms()});idx={m:j for j,m in enumerate(mons)};prime=1009
def row(q):
 ans=[0]*len(mons)
 for m,co in q.terms():co=s.QQ.to_sympy(co);ans[idx[m]]=int(co.p)*pow(int(co.q)%prime,-1,prime)%prime
 return ans
M=nmod_mat([row(q)for q in sources],prime);E,rank=M.rref();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=row(target);rem=nmod_mat([td],prime)-nmod_mat([[td[j]for j in piv]+[0]*(E.nrows()-rank)],prime)*E;member=not any(rem[0,j]for j in range(rem.ncols()));print('AXIS010_SCALE_A_R_MEMBER',member,'SHAPE',len(sources),len(mons),'RANK',rank,flush=True);rec={'scope':'HomogeneousQQalllowcoefficients,axisEzeroandflag010;A*scaleRidentity','member':member,'source_labels':labels,'target':str(target)}
if member:rec['exact_certificate']=certify_polynomial_span(sources,[target],max_primes=12);print('AXIS010_SCALE_FULL_QQ_PASS',flush=True)
Path('work/1385_lambda3_axis010_scale_identity_report.json').write_text(json.dumps(rec,indent=2)+'\n')
