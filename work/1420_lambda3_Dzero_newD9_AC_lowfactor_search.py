import sys,json,time,gc,sympy as s
from math import prod
from pathlib import Path
from itertools import combinations_with_replacement
from sympy.polys.rings import ring
from flint import nmod_mat
sys.path.insert(0,'code')
from exact_polynomial_span import certify_polynomial_span
from sympy.polys.modulargcd import _integer_rational_reconstruction
v=s.symbols('v:15');xx=s.symbols('x:12');odd=[2,3,4,5,8,9,10,13];R,*rv=ring([v[0],v[1],v[6]]+[v[j]for j in odd],s.QQ);RX,*_=ring(list(xx),s.QQ);lx=dict(zip(map(str,xx),xx));lv=dict(zip(map(str,v),v));old=json.loads(Path('work/1234_lambda3_monomial_S3_coordinates_report.json').read_text());data=json.loads(Path('work/1256_lambda3_reduced_Q5_symmetric_data_report.json').read_text());images=[R.from_expr(s.expand(s.sympify(p,locals=lv).subs(v[7],-v[2])))for p in old['new_coordinates']]
def sub(p):
 out=R.zero
 for m,c in p.terms():
  term=R(c)
  for q,e in zip(images,m):
   if e:term*=q**e
  out+=term
 return out
Q=[sub(RX.from_expr(s.sympify(p,locals=lx)))for p in data['Schur_constraints']+data['reduced_Q5']];P=sub(RX.from_expr(s.sympify(old['Pfaffian_numerator'],locals=lx)));Q.append(rv[0]*(rv[5]-2*rv[6]-rv[7]+2*rv[9]+4*rv[10])+2*(rv[1]-rv[2])*rv[3]);extra=[]
for sign in(-1,1):extra+=json.loads(Path('work/1416_lambda3_Dzero_S2_Plinear_'+str(sign)+'_D9_report.json').read_text())['candidates']
Q.extend(sub(RX.from_expr(s.sympify(q,locals=lx)))for q in extra);degree=int(sys.argv[1]);AC=(rv[5]-2*rv[6])*(rv[7]-2*rv[9]);linear=[prod([rv[j]for j in ll],start=R.one)for ll in combinations_with_replacement(range(3),degree-2)];targets=[AC*q for q in linear];sources=[];labels=[];start=time.monotonic()
for j,p in enumerate(Q):
 if not p:continue
 total=max(map(sum,p.monoms()));maxodd=max(sum(m[3:])for m in p.monoms());parity=maxodd%2;missing=degree-total
 for od in range(min(missing,2-maxodd)+1):
  if(od+parity)%2!=0:continue
  for oo in combinations_with_replacement(range(3,11),od):
   for ll in combinations_with_replacement(range(3),missing-od):
    mult=ll+oo;pp=p
    for k in mult:pp*=rv[k]
    sources.append(pp);labels.append({'constraint':j,'multiplier':list(mult)})
mons=sorted({m for p in sources+targets for m in p.monoms()});idx={m:j for j,m in enumerate(mons)};prime=1009
def row(p):
 ans=[0]*len(mons)
 for m,c in p.terms():q=s.QQ.to_sympy(c);ans[idx[m]]=int(q.p)*pow(int(q.q)%prime,-1,prime)%prime
 return ans
print('D0_P_LINEAR_MATRIX',degree,len(sources),len(mons),'TARGETS',len(targets),flush=True);M=nmod_mat([row(p)for p in sources],prime);E,rank=M.rref();del M;gc.collect();piv=[next(j for j in range(E.ncols())if E[k,j])for k in range(rank)];td=[row(p)for p in targets];rem=nmod_mat(td,prime)-nmod_mat([[rr[j]for j in piv]+[0]*(E.nrows()-rank)for rr in td],prime)*E;del E;N,dim=rem.transpose().nullspace();vectors=[[int(N[j,k])for j in range(len(targets))]for k in range(dim)];rational_vectors=[[_integer_rational_reconstruction(c,prime,s.ZZ)for c in vec]for vec in vectors];assert all(c is not None for vec in rational_vectors for c in vec);candidates=[sum((q*c for q,c in zip(linear,vec)),R.zero)for vec in rational_vectors];print('D0_P_LINEAR_NULLITY',dim,'RANK',rank,'CANDIDATES',list(map(str,candidates)),'SECONDS',time.monotonic()-start,flush=True);report={'scope':'DzeroONLY;finitefieldrestrictedspansearch,notexhaustiveidealtest.','degree':degree,'rank':rank,'shape':[len(sources),len(mons)],'candidates':list(map(str,candidates)),'source_labels':labels}
if candidates:
 report['exact_certificate']=certify_polynomial_span(sources,[AC*q for q in candidates],max_primes=12);print('D0_P_LINEAR_FULL_QQ_PASS',flush=True)
Path('work/1420_lambda3_Dzero_AC_lowfactor_D'+str(degree)+'_report.json').write_text(json.dumps(report,indent=2)+'\n')
