"""Exact all-parameter exclusion for scalar quarter one point double axis net square flags excluded."""
import json,sympy as s
from pathlib import Path
from itertools import combinations
from functools import lru_cache
from sympy.polys.matrices import DomainMatrix
from sympy.polys.rings import ring
from verify_scalar_large_commutators import K,cyclic
from verify_cy_three_commutators_reduction import Y,tensor_quad
ROOT=Path(__file__).resolve().parents[1];SLUG='scalar_quarter_one_point_double_axis_net_square_flags_excluded';proof=json.loads((ROOT/'research_inputs'/f'{SLUG}_witness.json').read_text());a,b,c,d=Y;q,t,u,v,w,x,y=s.symbols('q t u v w x y');ij=list(combinations(range(11),2));phase=s.diag(*([1]*5+[-s.I]*6));phaseinv=s.diag(*([1]*5+[s.I]*6))
def V(qq,tt,uu,vv,ww,xx,yy):return[a*(c-qq*b),a*d,b*c+tt*a*a+uu*a*b,d*(b-c)+vv*a*a+ww*a*b,d*d+xx*a*a+yy*a*b]
def G(qq,tt,vv,ww,xx,yy):return V(qq,tt,0,vv,ww,xx,yy)
def G0(tt,uu,vv,ww,xx,yy):return V(0,tt,uu,vv,ww,xx,yy)
def detpoly(B,pars):
 dom=s.QQ_I.poly_ring(*pars);M=DomainMatrix.from_Matrix(B.applyfunc(s.expand)).convert_to(dom).to_list();n=len(M);factor=dom.one
 while n:
  rn=[sum(bool(v)for v in row)for row in M];cn=[sum(bool(M[i][j])for i in range(n))for j in range(n)]
  choices=[((rn[i]-1)*(cn[j]-1),i,j)for i in range(n)for j in range(n)if M[i][j] and M[i][j].is_ground]
  if not choices:break
  _,i,j=min(choices)
  if i:M[0],M[i]=M[i],M[0];factor=-factor
  if j:
   for row in M:row[0],row[j]=row[j],row[0]
   factor=-factor
  p=M[0][0];factor*=p;inv=dom.exquo(dom.one,p);top=M[0];M=[[M[i][j]-M[i][0]*inv*top[j]if M[i][0]and top[j]else M[i][j]for j in range(1,n)]for i in range(1,n)];n-=1
 value=dom.one if not n else DomainMatrix(M,(n,n),dom).det();return dom.to_sympy(factor*value)
def minor(M,rec,pars,expected,n):
 rows,cols=rec['constraint_rows'],rec['constraint_cols'];assert len(rows)==len(cols)==55-n;value=detpoly(M[rows,cols],pars);assert s.expand(value-expected)==0;return s.expand(value)





from itertools import product
modeldata=[]
def add(name,U,point=0):modeldata.append((name,U,[t],{t:point}))
def SB(v,w,z):return[a*a,a*b,c*c+v*a*d,d*d+w*a*c,b*c+z*a*d]
def SC(u,v,w,z):return[a*a,a*c,c*c+u*a*b+v*a*d,d*d+w*a*b,b*c+z*a*d]
def SD(u,w,x,y):return[a*a,a*d,c*c+u*a*b,d*d+w*a*b+x*a*c,b*c+y*a*b]
def SCD(u,w,y):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*c+y*a*b]
def SBD(v,w,z):return[a*a,a*(b+d),c*c+v*a*d,d*d+w*a*c,b*c+z*a*d]
for p in product(range(2),repeat=3):add('D0_sb_'+''.join(map(str,p)),SB(*p))
for e,f in product(range(2),repeat=2):
 p=(e,1,f,0);add('D0_sc_'+''.join(map(str,p)),SC(*p))
for e,f,g in product(range(2),repeat=3):
 p=(e,0,f,g);add('D0_sc_'+''.join(map(str,p)),SC(*p))
for e,f in product(range(2),repeat=2):
 p=(1,e,f,0);add('D0_sd_'+''.join(map(str,p)),SD(*p))
for e in range(2):
 p=(0,1,0,e);add('D0_sd_'+''.join(map(str,p)),SD(*p))
for e,f in product(range(2),repeat=2):
 p=(0,0,e,f);add('D0_sd_'+''.join(map(str,p)),SD(*p))
add('D0_scd_gen',SCD(1,t,0),2)
add('D0_scd_gen0',SCD(1,0,0))
add('D0_scd_gen1',SCD(1,1,0))
for e,f in product(range(2),repeat=2):add('D0_scd_0'+str(e)+str(f),SCD(0,e,f))
add('D0_sbd_gen',SBD(1,1,t),2)
for e,f in [(1,0),(0,1),(0,0)]:
 for g in range(2):add('D0_sbd_'+str(e)+str(f)+str(g),SBD(e,f,g))
assert len(modeldata)==44

metadata={'D0_sb_000': (5, '1', '16'), 'D0_sb_001': (3, '1', '64 + 64*I'), 'D0_sb_010': (5, '1', '8'), 'D0_sb_011': (3, '1', '-64*I'), 'D0_sb_100': (5, '2', '4*I'), 'D0_sb_101': (3, '1', '32 + 32*I'), 'D0_sb_110': (5, '2', '2 - 2*I'), 'D0_sb_111': (3, '1', '-32 - 32*I'), 'D0_sbd_000': (2, '1', '-256 + 256*I'), 'D0_sbd_001': (2, '1', '-256 + 256*I'), 'D0_sbd_010': (2, '1', '-256 + 256*I'), 'D0_sbd_011': (2, '1', '-256 + 256*I'), 'D0_sbd_100': (1, '1', '-512 - 512*I'), 'D0_sbd_101': (1, '1', '-512 - 512*I'), 'D0_sbd_gen': (1, '1', '-512 - 512*I'), 'D0_sc_0000': (7, '1', '8 - 8*I'), 'D0_sc_0001': (7, '4', '32*I'), 'D0_sc_0010': (7, '1', '4*I'), 'D0_sc_0011': (7, '4', '-8'), 'D0_sc_0100': (5, '6', '-24 + 24*I'), 'D0_sc_0110': (5, '6', '-12 - 12*I'), 'D0_sc_1000': (5, '4', '-16*I'), 'D0_sc_1001': (5, '4', '-16*I'), 'D0_sc_1010': (5, '4', '16'), 'D0_sc_1011': (5, '4', '16'), 'D0_sc_1100': (5, '6', '-24'), 'D0_sc_1110': (5, '6', '-24*I'), 'D0_scd_000': (4, '1', '128'), 'D0_scd_001': (4, '1', '-128'), 'D0_scd_010': (4, '4', '64*I'), 'D0_scd_011': (4, '4', '64'), 'D0_scd_gen0': (3, '4', '-256*I'), 'D0_scd_gen1': (3, '1', '128 + 128*I'), 'D0_scd_gen': (3, '1', '-256*I*t*(t - 1)'), 'D0_sd_0000': (4, '1', '128'), 'D0_sd_0001': (4, '1', '-128'), 'D0_sd_0010': (4, '6', '-192*I'), 'D0_sd_0011': (4, '6', '192*I'), 'D0_sd_0100': (4, '6', '96'), 'D0_sd_0101': (4, '6', '-96*I'), 'D0_sd_1000': (3, '1', '-128 - 128*I'), 'D0_sd_1010': (3, '6', '-192 - 192*I'), 'D0_sd_1100': (3, '6', '384'), 'D0_sd_1110': (3, '6', '384')}
models={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U,pars,sample in modeldata}
assert len(proof['families'])==44
for name,(U,n,kd,md)in models.items():
 if name=='D0_scd_gen':assert s.expand(md+256*s.I*t*(t-1))==0 and kd==1
 else:assert kd!=0 and md!=0 and not kd.free_symbols and not md.free_symbols
identity_count=0;pf_counts={};hzero=[];checked=[];squares=[]
for rec in proof['families']:
 name=rec['name'];tail=name;U,n,kdet,mdet=models[tail];pars=[t];checked.append(tail);assert rec['name']==name and all(s.expand(s.sympify(e)-f)==0 for e,f in zip(rec['U'],U));Z=s.Matrix.hstack(*map(tensor_quad,U),*K);M=s.Matrix.hstack(*[cyclic(s.kronecker_product(Z[:,j],Z[:,k])-s.kronecker_product(Z[:,k],Z[:,j]),s.I)for j,k in ij]);N=s.Matrix(rec['N']).applyfunc(s.cancel).applyfunc(s.expand);assert N.shape==(n,55)and(M*N.T).applyfunc(s.expand)==s.zeros(256,n);assert s.expand(detpoly(N[:,rec['kernel_pivot']],pars)-kdet)==0;minor(M,rec,pars,mdet,n)
 z=s.symbols('z:'+str(n));T=s.zeros(11)
 for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val
 C0=(phase*T*phase).applyfunc(s.expand);assert C0==s.Matrix(rec['C']).applyfunc(s.expand)
 def pf4(ix):
  j,k,l,m=ix;return s.expand(C0[j,k]*C0[l,m]-C0[j,l]*C0[k,m]+C0[j,m]*C0[k,l])
 rad=[(-1)**j*pf4(tuple(k for k in range(5)if k!=j))for j in range(5)];HH=[s.expand(sum(rad[j]*C0[j,5+k]for j in range(5)))for k in range(6)]
 if name in ['D0_sd_0000','D0_sd_0010','D0_sd_0100','D0_scd_000','D0_scd_010']:
  F=(Z*phaseinv*C0).applyfunc(s.expand);target=-s.I*(z[2]if name.startswith('D0_sd')else z[1]);assert all(s.rem(h,target,*z)==0 for h in HH)
  column=F[:,8]-F[:,9]if name=='D0_scd_010'else F[:,8]
  assert column==target*tensor_quad(c*c);squares.append(name);print('ACTUAL_SQUARE_PASS',name,flush=True);continue
 if 'pf'not in rec:assert HH==[0]*6;hzero.append(name);print('ALL_H_ZERO_PASS',name,flush=True);continue
 pfrec=rec['pf'];vv=s.symbols('xi:'+str(n));Tr=s.Matrix(pfrec['variable_transform']);td=s.factor(Tr.det());assert td!=0 and not td.free_symbols;C=C0.subs(dict(zip(z,Tr*s.Matrix(vv))),simultaneous=True).applyfunc(s.expand);assert C==s.Matrix(pfrec['Cr']).applyfunc(s.expand);rr,*_=ring(pars+list(vv),s.QQ);CC=[[rr.from_expr(v)for v in row]for row in C.tolist()]
 @lru_cache(None)
 def pf(ix):
  if not ix:return rr.one
  return sum(((-1)**j*CC[ix[0]][ix[j]]*pf(ix[1:j]+ix[j+1:])for j in range(1,len(ix))),rr.zero)
 indices=[ix for ix in combinations(range(11),8)if pf(ix)];P=[pf(ix).primitive()[1]for ix in indices];rad=[(-1)**j*pf(tuple(k for k in range(5)if k!=j))for j in range(5)];H=[sum((rad[j]*CC[j][5+k]for j in range(5)),rr.zero).primitive()[1]for k in range(6)];assert [list(ix)for ix in indices]==pfrec['pf_indices'];assert P==[rr.from_expr(s.sympify(v))for v in pfrec['pfaffians']]and H==[rr.from_expr(s.sympify(v))for v in pfrec['H']];pf_counts[name]=len(P);hs=[v.as_expr()for v in H];F=(Z*phaseinv*C).applyfunc(s.expand)




 for ident in [j for j in proof['identities']if j['family']==name]:
  local={'H'+str(j+1):H[j].as_expr()for j in range(6)};bases=[rr.from_expr(s.sympify(e,locals=local))for e in ident['bases']];targets=[v**e for v,e in zip(bases,ident['exponents'])];actual=[rr.zero for _ in targets]
  for j,k,e in ident['witness']:assert 0<=j<len(P)and 0<=k<len(targets);actual[k]+=P[j]*rr.from_expr(s.sympify(e.replace('^','**')))
  assert actual==targets;identity_count+=len(targets);print('IDENTITIES_PASS',name,len(targets),flush=True)
 indices=[j+1 for j,h in enumerate(H)if h];ident=[i for i in proof['identities']if i['family']==name];assert len(ident)==1 and ident[0]['bases']==['H'+str(j)for j in indices]
assert identity_count==16 and len(hzero)==34 and len(squares)==5 and set(checked)==set(models)
a,b,c,d=Y;t,u,v,w,x,y,z,X,A,B,C,D=s.symbols('t u v w x y z X A B C D')
def SB(v,w,z):return[a*a,a*b,c*c+v*a*d,d*d+w*a*c,b*c+z*a*d]
def SC(u,v,w,z):return[a*a,a*c,c*c+u*a*b+v*a*d,d*d+w*a*b,b*c+z*a*d]
def SD(u,w,x,y):return[a*a,a*d,c*c+u*a*b,d*d+w*a*b+x*a*c,b*c+y*a*b]
def SCD(u,w,y):return[a*a,a*(c+d),c*c+u*a*b,d*d+w*a*b,b*c+y*a*b]
def SBD(v,w,z):return[a*a,a*(b+d),c*c+v*a*d,d*d+w*a*c,b*c+z*a*d]
def space(src,tgt,ch):
 P=s.Matrix.hstack(*[tensor_quad(s.expand(q.subs(ch,simultaneous=True)))for q in src]);Q=s.Matrix.hstack(*map(tensor_quad,tgt));rows=list(Q.T.rref()[1]);T=(Q[rows,:].inv()*P[rows,:]).applyfunc(s.cancel);assert(Q*T-P).applyfunc(s.expand)==s.zeros(16,5);assert s.cancel(T.det())!=0;return s.factor(T.det())
full1=lambda ell:[a*a,a*ell,c*c+u*a*c+v*a*d,d*d+w*a*c+x*a*d,b*c+y*a*c+z*a*d]
full2=lambda ell:[a*a,a*ell,c*c+u*a*b+v*a*d,d*d+w*a*b+x*a*d,b*c+y*a*b+z*a*d]
full3=lambda ell:[a*a,a*ell,c*c+u*a*b+v*a*c,d*d+w*a*b+x*a*c,b*c+y*a*b+z*a*c]
for src,tgt,ch in [(full1(b),SB(v,w,z),{c:c-u*a/2,d:d-x*a/2,b:b-y*a}),(full2(c),SC(u,v,w,z),{c:c-y*a,d:d-x*a/2}),(full3(d),SD(u,w,x,y-v/2),{c:c-v*a/2,b:b-z*a}),(full3(c+d),SCD(u,w,y-v/2),{c:c-v*a/2,d:d+x*a/2,b:b-z*a}),(full1(b+d),SBD(v,w,z+u/2),{c:c-u*a/2,d:d-x*a/2,b:b-y*a})]:assert space(src,tgt,ch)==1
assert space(SC(u,v,w,z),SC(u,v,w,z-X*v),{b:b+X*c,c:c+X*u*a})==1
ch={c:c-u*X*a/2,b:b+X*c+(u*X*X/2-y*X)*a};assert space(SD(u,w,x,y),SD(u,w,x+w*X,y-3*u*X/2),ch)==1
ch[d]=d+w*X*a/2;assert space(SCD(u,w,y),SCD(u,w,y-3*u*X/2),ch)==1
for src,tgt,ch in [(SB(v,w,z),SB(A*D*v/C**2,A*C*w/D**2,A*D*z/(B*C)),{a:A*a,b:B*b,c:C*c,d:D*d}),(SC(u,v,w,z),SC(A*B*u/C**2,A*D*v/C**2,A*B*w/D**2,A*D*z/(B*C)),{a:A*a,b:B*b,c:C*c,d:D*d}),(SD(u,w,x,y),SD(A*B*u/C**2,A*B*w/D**2,A*C*x/D**2,A*y/C),{a:A*a,b:B*b,c:C*c,d:D*d}),(SCD(u,w,y),SCD(A*B*u/C**2,A*B*w/C**2,A*y/C),{a:A*a,b:B*b,c:C*c,d:C*d}),(SBD(v,w,z),SBD(A*B*v/C**2,A*C*w/B**2,A*z/C),{a:A*a,b:B*b,c:C*c,d:B*d})]:space(src,tgt,ch)
# The diagonal characters used to set any indicated nonzero entries equal to one.
weights={'SB':[[1,0,-2,1],[1,0,1,-2],[1,-1,-1,1]],'SC':[[1,1,-2,0],[1,0,-2,1],[1,1,0,-2],[1,-1,-1,1]],'SD':[[1,1,-2,0],[1,1,0,-2],[1,0,1,-2],[1,0,-1,0]],'SCD':[[1,1,-2],[1,1,-2],[1,0,-1]],'SBD':[[1,1,-2],[1,-2,1],[1,0,-1]]}
for name,choices in [('SB',[(0,1,2)]),('SC',[(0,1,2),(0,2,3)]),('SD',[(0,1,2),(1,3),(2,3)]),('SCD',[(0,),(1,2)]),('SBD',[(0,1),(0,2),(1,2)])]:
 for ix in choices:assert s.Matrix([weights[name][j]for j in ix]).rank()==len(ix)
print('ALL_GRAPH_TRANSFORMS_AND_TORUS_COVER_PASS')

report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,plane net D0=<c²,d²,bc>,square-containing flags.','full_kernel_count':44,'all_H_zero_count':34,'actual_square_count':5,'membership_identity_count':16,'conclusion':'Every graph coefficient and every boundary of the five square flags is excluded.','limitations':['Square-free D0 flags and D1,R0,R1 lifts remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print('PASS: all square flags of the one-point double-axis plane net are excluded')
