"""Exclude the final three-point flag and close finite three-point c1 support."""
import json,gzip,re,sympy as s,flint
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.rings import ring
from sympy.polys.matrices import DomainMatrix
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_three_point_full_transverse_flag_excluded';proof=json.loads(gzip.decompress((ROOT/'research_inputs'/f'{SLUG}_witness.json.gz').read_bytes()));a,b,c,d=Y;t,v,x,w,y,k=s.symbols('t v x w y k');ij=list(combinations(range(11),2));D=s.diag(*([1]*5+[-s.I]*6));Delta=-t*w+t*y-v*y+w*x;Kap=t+k*k

def basic(rec,U,pars,n):
 assert len(rec['U'])==5 and all(s.expand(s.sympify(q)-v0)==0 for q,v0 in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,l])-s.kronecker_product(Z[:,l],Z[:,j]),s.I)for j,l in ij]);N=s.Matrix(rec['N']).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);u=s.symbols('u:'+str(n));z=s.symbols('z:'+str(n));B=s.zeros(11)
 for co,(j,l)in zip(N.T*s.Matrix(u),ij):B[j,l]=co;B[l,j]=-co
 C=(D*B*D).applyfunc(s.expand);assert C==s.Matrix(rec['C']).subs(dict(zip(z,u)),simultaneous=True).applyfunc(s.expand);return M,N,C,u

def detpoly(M,pars):
 dom=s.QQ_I.poly_ring(*pars)if pars else s.QQ_I;return dom.to_sympy(DomainMatrix.from_Matrix(M.applyfunc(s.expand)).convert_to(dom).det())

def nminor(N,rec,pars,expected):
 assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-expected)==0

def mminor(M,rec,pars,expected):
 assert len(rec['constraint_rows'])==len(rec['constraint_cols']);value=detpoly(M[rec['constraint_rows'],rec['constraint_cols']],pars);assert s.expand(value-expected)==0;return value

def pencil(tt,kk,yy):return[a*(b-c),a*(b-d),b*c+tt*a*a,b*d+(tt+kk)*a*a+a*b,c*d+(tt+kk*yy)*a*a+yy*a*b]
def zl(tt,qq):return[a*(b-c),a*(b-d),b*c+tt*a*a,b*d+(tt+1)*a*a,c*d+(tt+qq)*a*a]
models=[('ann3_normalized',[a*(b-c),a*(b-d),b*c+t*a*a,b*d+v*a*a+w*a*b,c*d+x*a*a+y*a*b],[t,v,x,w,y],Delta**3,(1+s.I)*Delta**3,163),('pencil',pencil(t,k,y),[t,k,y],256*s.I*y*y*(y-1),(-1-s.I)*y*Kap**3*(y-1)*(y+1),92),('zero_linear',zl(t,x-t),[t,x],256*s.I*(x-t)**2*(x-t-1),(-1-s.I)*(x-t)*(x-t-1)*(x-t+1),92)];cases={};identity_count=0
for rec,(name,U,pars,kdet,mdet,npf)in zip(proof['families'],models):
 assert rec['name']==name;M,N,C,u=basic(rec,U,pars,4);nminor(N,rec,pars,kdet)
 if name=='ann3_normalized':
  B=M[rec['constraint_rows'],rec['constraint_cols']];B0=B.subs({t:0,v:1,x:0,w:0,y:1}).applyfunc(s.expand);P=(B0.inv()*B).applyfunc(s.expand);blocks=P.strongly_connected_components();assert sorted(map(len,blocks))==[1]*36+[15];value=B0.det()
  for cc in blocks:value*=detpoly(P[cc,cc],pars)
  assert s.expand(value-mdet)==0;print('GENERIC_CONSTRAINT_MINOR_BY_15_DIMENSIONAL_BLOCK_PASS',flush=True)
 else:mminor(M,rec,pars,mdet)
 assert C==s.Matrix(rec['Cr']);vs=pars+list(u);rr,*_=ring(vs,s.QQ);CC=[[rr.from_expr(q)for q in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];assert len(indices)==npf and[list(ix)for ix in indices]==rec['pf_indices'];Ps=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(l for l in range(5)if l!=j))for j in range(5)];Hs=[sum((rad[j]*CC[j][5+l]for j in range(5)),rr.zero).primitive()[1]for l in range(6)];fc=flint.fmpq_mpoly_ctx.get(list(map(str,vs)));pos={str(q):j for j,q in enumerate(vs)};zero=fc.constant(0)
 def fp(expr):
  expr=str(expr).replace('**','^').replace(' ','');terms={}
  if expr=='0':return zero
  for term in re.findall(r'[+-]?[^+-]+',expr):
   co=flint.fmpq(-1 if term.startswith('-')else 1);term=term.lstrip('+-');mon=[0]*len(vs)
   for tok in term.split('*'):
    mt=re.fullmatch(r'([A-Za-z][A-Za-z0-9]*)(?:\^(\d+))?',tok)
    if mt:mon[pos[mt[1]]]+=int(mt[2]or 1)
    else:co*=flint.fmpq(tok)
   mon=tuple(mon);terms[mon]=terms.get(mon,flint.fmpq(0))+co
  return fc.from_dict(terms)
 def cv(poly):return fc.from_dict({mon:flint.fmpq(str(co))for mon,co in poly.items()})
 PP=list(map(fp,rec['pfaffians']));HH=list(map(fp,rec['H']));assert PP==list(map(cv,Ps))and HH==list(map(cv,Hs));count=6 if name=='ann3_normalized'else 3;assert rec['target_count']==count
 if count==3:assert HH[3:]==[zero]*3
 targets=[h*h for h in HH[:count]];actual=[zero for _ in targets]
 for j,l0,q in rec['witness']:assert 0<=j<len(PP)and 0<=l0<count;actual[l0]+=PP[j]*fp(q)
 assert actual==targets;identity_count+=count;cases[name]={'M':M,'N':N,'rec':rec};print('FULL_KERNEL_AND_ORIGINAL_PFAFFIAN_IDENTITIES_PASS',name,count,flush=True)
assert identity_count==12
# Two complementary constraint minors cover every value in the five-dimensional boundary kernels.
for rec in proof['zero_families']:
 name=rec['name'];isp=name=='pencil_y0';U=pencil(t,k,0)if isp else zl(t,0);pars=[t,k]if isp else[t];M,N,C,u=basic(rec,U,pars,5);patch=rec['patches'][-1];nminor(N,patch,pars,4+4*s.I)
 if isp:
  m1=mminor(M,rec,pars,(-1+s.I)*k*t*Kap**2/4);m2=mminor(M,patch,pars,s.I*Kap**2*(Kap+k*t)/4);assert s.expand(4*m2/s.I-4*m1/(-1+s.I)-Kap**3)==0
 else:
  m1=mminor(M,rec,pars,(-1+s.I)*t/4);m2=mminor(M,patch,pars,s.I*(t+1)/4);assert s.expand(4*m2/s.I-4*m1/(-1+s.I)-1)==0
 def pf4(ix):
  j,l0,r0,m=ix;return s.expand(C[j,l0]*C[r0,m]-C[j,r0]*C[l0,m]+C[j,m]*C[l0,r0])
 rad=[(-1)**j*pf4(tuple(l0 for l0 in range(5)if l0!=j))for j in range(5)];assert all(s.expand(sum(rad[j]*C[j,5+l0]for j in range(5)))==0 for l0 in range(6));print('FULL_ZERO_BOUNDARY_BEZOUT_COVER_AND_H_ZERO_PASS',name,flush=True)
# Minus-one values have no extra kernel; the polynomial nilpotence identities specialize there.
for rec in proof['minus_boundaries']:
 isp=rec['name']=='pencil_y-1';U=pencil(t,k,-1)if isp else zl(t,-1);pars=[t,k]if isp else[t];M,N,C,u=basic(rec,U,pars,4);nminor(N,rec,pars,512*s.I if isp else-512*s.I);mminor(M,rec,pars,(6+6*s.I)*(Kap**3 if isp else 1));case=cases['pencil'if isp else'zero_linear'];sub={y:-1}if isp else{x:t-1};Ng=case['N'].subs(sub,simultaneous=True);assert(case['M'].subs(sub,simultaneous=True)-M).applyfunc(s.expand)==s.zeros(256,55);assert(M*Ng.T).applyfunc(s.expand)==s.zeros(256,4);kd=s.expand(detpoly(Ng[:,case['rec']['kernel_pivot']],pars));assert kd==-512*s.I;print('MINUS_ONE_FULL_KERNEL_SPECIALIZATION_PASS',rec['name'],flush=True)
# Explicit invertible transformations identify the one-boundaries with the zero-boundaries.
G=s.Matrix([[-1,s.Rational(1,2),s.Rational(1,2),s.Rational(1,2)],[0,1,0,0],[0,0,0,1],[0,0,1,0]]);G0=s.Matrix([[s.I,0,0,0],[0,1,0,0],[0,0,0,1],[0,0,1,0]])
for U,V,P0 in[(pencil(t,k,0),pencil(t+k-s.Rational(1,4),s.Rational(1,2)-k,1),G),(zl(t,1),zl(-t-1,0),G0)]:
 Z=s.Matrix.hstack(*map(tensor_quad,U));ZT=s.Matrix.hstack(*map(tensor_quad,V));rows=list(ZT.subs({t:0,k:0}).T.rref()[1]);T=(ZT[rows,:].inv()*(s.kronecker_product(P0,P0)*Z)[rows,:]).applyfunc(s.cancel);assert(ZT*T-s.kronecker_product(P0,P0)*Z).applyfunc(s.expand)==s.zeros(16,5);dd=s.expand(T.det());assert dd!=0 and not dd.free_symbols and P0.det()!=0
assert G**2==s.eye(4);assert s.expand(t+k-s.Rational(1,4)+(s.Rational(1,2)-k)**2)==Kap
# Full six-coefficient graph normalization by the simultaneous shear.
al,be,ga,de,ep,ze,z0=s.symbols('al be ga de ep ze z0');U=[a*(b-c),a*(b-d),b*c+al*a*a+be*a*b,b*d+ga*a*a+de*a*b,c*d+ep*a*a+ze*a*b];V=[a*(b-c),a*(b-d),b*c+(al+be*z0+z0*z0)*a*a+(be+2*z0)*a*b,b*d+(ga+de*z0+z0*z0)*a*a+(de+2*z0)*a*b,c*d+(ep+ze*z0+z0*z0)*a*a+(ze+2*z0)*a*b];Z=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs({b:b+z0*a,c:c+z0*a,d:d+z0*a},simultaneous=True)))for q in U]);ZT=s.Matrix.hstack(*map(tensor_quad,V));rows=list(ZT.subs(dict.fromkeys([al,be,ga,de,ep,ze,z0],0)).T.rref()[1]);T=ZT[rows,:].inv()*Z[rows,:];assert(ZT*T-Z).applyfunc(s.expand)==s.zeros(16,5)and s.expand(T.det())==1
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i c1 finite exactly three-point support, with final flag U intersect aV=<a(b-c),a(b-d)>.','conclusion':'The full transverse flag is empty. Together with308–313 and the six-flag geometric reduction, all finite exactly three-point c1 supports give precisely the two ordinary classes Q0,Q1 of309, for each Nakayama sign.','identity_count':12,'generic_coverage':'Full five-parameter open chart has kernel minorDelta^3 and constraint minor(1+i)Delta^3, the latter computed through one15x15 block and36 scalar blocks.','boundary_coverage':'Two generic polynomial families; paired minor identities cover the full five-dimensional zero-boundaries; explicit involution and linear map cover the one-boundaries; minus-one kernels have no extra directions.','limitations':['Independent audit and novelty search remain pending.','Finite supports of size2 or1, c0, and other global spectra remain; this is not the global complete classification.']};(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: final three-point flag excluded; finite three-point c1 support classified')
