"""Exclude every two-coordinate transverse flag of finite three-point c1 bases."""
import json,re,sympy as s,flint
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_point_two_coordinate_transverse_flag_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;t,w,x=s.symbols('t w x');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6));families={}
def kernel(rec,U,pars,n,kfactor,mfactor):
 assert all(s.expand(s.sympify(q)-v)==0 for q,v in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);kd=s.expand(N[:,rec['kernel_pivot']].det());assert s.expand(kd-s.sympify(rec['kernel_determinant']))==0;unit=s.cancel(s.expand(kd)/kfactor);assert unit!=0 and not unit.free_symbols;assert len(rec['constraint_rows'])==len(rec['constraint_cols'])==55-n;dom=s.QQ_I.poly_ring(*pars)if pars else s.QQ_I;md=dom.to_sympy(DomainMatrix.from_Matrix(M[rec['constraint_rows'],rec['constraint_cols']]).convert_to(dom).det());assert s.expand(md-s.sympify(rec['constraint_determinant']))==0;unit=s.cancel(s.expand(md)/mfactor);assert unit!=0 and not unit.free_symbols;z=s.symbols('z:'+str(n));B=s.zeros(11)
 for co,(j,k)in zip(N.T*s.Matrix(z),ij):B[j,k]=co;B[k,j]=-co
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']);return M,N,C,z
expected=[('delta_nonzero',[a*(b-c),a*d,b*c+t*a*a,b*d+a*a+w*a*b,c*d+x*a*a+a*b],[t,w,x],(w*x-1)**3,(w*x-1)**3,155),('delta0_k1',[a*(b-c),a*d,b*c+t*a*a,b*d+w*a*a+w*a*b,c*d+a*a+a*b],[t,w],w,w**3*(t+1)**3*(w-1)*(w+1),80),('delta0_k0',[a*(b-c),a*d,b*c+a*a,b*d+w*a*b,c*d+a*b],[w],w,w**3*(w-1)*(w+1),80),('wy0_t0',[a*(b-c),a*d,b*c,b*d+a*a,c*d+x*a*a],[x],x*x,x*(x-1)*(x+1),77),('wy0_t1',[a*(b-c),a*d,b*c+a*a,b*d+a*a,c*d+x*a*a],[x],x*x,x*(x-1)*(x+1),77)];identity_count=0
for rec,(name,U,pars,kf,mf,npf)in zip(proof['families'],expected):
 assert rec['name']==name;M,N,C0,z=kernel(rec,U,pars,4,kf,mf);u=s.symbols('u:4');C=C0.subs(dict(zip(z,u)),simultaneous=True);assert C==s.Matrix(rec['Cr']);vs=pars+list(u);rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and[list(ix)for ix in indices]==rec['pf_indices'];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];fc=flint.fmpq_mpoly_ctx.get(list(map(str,vs)));positions={str(v):j for j,v in enumerate(vs)};zero=fc.constant(0)
 def fp(expr):
  expr=str(expr).replace('**','^').replace(' ','');terms={}
  if expr=='0':return zero
  for term in re.findall(r'[+-]?[^+-]+',expr):
   co=flint.fmpq(-1 if term.startswith('-')else 1);term=term.lstrip('+-');mon=[0]*len(vs)
   for token in term.split('*'):
    m=re.fullmatch(r'([A-Za-z][A-Za-z0-9]*)(?:\^(\d+))?',token)
    if m:mon[positions[m[1]]]+=int(m[2]or 1)
    else:co*=flint.fmpq(token)
   mon=tuple(mon);terms[mon]=terms.get(mon,flint.fmpq(0))+co
  return fc.from_dict(terms)
 def cv(poly):return fc.from_dict({mon:flint.fmpq(str(co))for mon,co in poly.items()})
 PI=list(map(fp,rec['pfaffians']));HI=list(map(fp,rec['H']));assert PI==list(map(cv,P))and HI==list(map(cv,H));count=6 if name=='delta_nonzero'else 3;assert rec['target_count']==count
 if count==3:assert all(h==0 for h in HI[3:])
 targets=[h*h for h in HI[:count]];actual=[zero for _ in targets]
 for j,k,q in rec['witness']:assert 0<=j<len(PI)and 0<=k<count;actual[k]+=PI[j]*fp(q)
 assert actual==targets;identity_count+=count;families[name]={'M':M,'N':N,'U':U,'rec':rec};print('FULL_FAMILY_AND_NILPOTENCE_IDENTITIES_PASS',name,count,flush=True)
assert identity_count==18
# All zero and one boundary kernels have identically zero cubic tests.
for rec in proof['boundaries']:
 name=rec['name'];extra=name=='k1_w0_t0';kind=name[:4];h=0 if extra else int(name[4:]);pars=[]
 if kind=='k1_w':U=[a*(b-c),a*d,b*c+t*a*a,b*d+h*a*a+h*a*b,c*d+a*a+a*b];pars=[t]
 elif kind=='k0_w':U=[a*(b-c),a*d,b*c+a*a,b*d+h*a*b,c*d+a*b]
 elif kind=='t0_x':U=[a*(b-c),a*d,b*c,b*d+a*a,c*d+h*a*a]
 else:assert kind=='t1_x';U=[a*(b-c),a*d,b*c+a*a,b*d+a*a,c*d+h*a*a]
 if extra:U=[s.expand(q.subs(t,0))for q in U];pars=[]
 n=4 if h==-1 else 5;kf=t if kind=='k1_w'and h==0 and not extra else 1;mf=(t+1)**3 if pars else 1;M,N,C,z=kernel(rec,U,pars,n,kf,mf)
 if h==-1:
  fname={'k1_w':'delta0_k1','k0_w':'delta0_k0','t0_x':'wy0_t0','t1_x':'wy0_t1'}[kind];case=families[fname];par=w if kind in['k1_w','k0_w']else x;Ng=case['N'].subs(par,-1);assert(case['M'].subs(par,-1)-M).applyfunc(s.expand)==s.zeros(256,55);assert(M*Ng.T).applyfunc(s.expand)==s.zeros(256,4);kd=s.expand(Ng[:,case['rec']['kernel_pivot']].det());assert kd!=0 and not kd.free_symbols
 else:
  def pf4(ix):
   j,k,l0,m=ix;return s.expand(C[j,k]*C[l0,m]-C[j,l0]*C[k,m]+C[j,m]*C[k,l0])
  rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+k]for j in range(5)))==0 for k in range(6))
 print('COMPLETE_BOUNDARY_KERNEL_PASS',name,n,flush=True)
# Every six-coefficient graph is reduced to the five-coefficient family by a shear.
al,be,ga,de,ep,ze,z0=s.symbols('al be ga de ep ze z0');U=[a*(b-c),a*d,b*c+al*a*a+be*a*b,b*d+ga*a*a+de*a*b,c*d+ep*a*a+ze*a*b];Ut=[a*(b-c),a*d,b*c+(al+be*z0+z0*z0)*a*a+(be+2*z0)*a*b,b*d+(ga+de*z0)*a*a+de*a*b,c*d+(ep+ze*z0)*a*a+ze*a*b];Zt=s.Matrix.hstack(*map(tensor_quad,Ut));Zs=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs({b:b+z0*a,c:c+z0*a},simultaneous=True)))for q in U]);rows=list(Zt.subs(dict.fromkeys([al,be,ga,de,ep,ze,z0],0)).T.rref()[1]);T=Zt[rows,:].inv()*Zs[rows,:];assert(Zt*T-Zs).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1 finite exactly three-point support b,c,d in a=0 with U intersect aV=<a(b-c),ad>.','conclusion':'The entire two-coordinate transverse flag is empty.','coverage':'One three-parameter, one two-parameter and three one-parameter projection families; thirteen boundary kernels include every exceptional parameter value.','identity_count':18,'kernel_coverage':'Both kernel and constraint minors are checked on every stated chart. At the minus-one boundary the generic polynomial kernel is proved complete using independently recomputed boundary constraint minors.','limitations':['The last square-free flag U intersect aV=<a(b-c),a(b-d)> remains, as do finite supports of size2 or1 and other global strata.','Independent audit and novelty search remain pending.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all two-coordinate transverse three-point flags excluded')
