from pathlib import Path
exec(compile(Path('work/3299_formIII_involution_candidates.py').read_text().split('normals=[]')[0],'original_models_and_frame','exec'))
from sympy.polys.matrices import DomainMatrix
field=s.QQ.frac_field(ell)
def mm(A,B):return (DomainMatrix.from_Matrix(A).convert_to(field)*DomainMatrix.from_Matrix(B).convert_to(field)).to_Matrix()
D=json.loads(Path('work/3339_formIII_pair_kernel_geometry.json').read_text());Ks=[s.Matrix([[s.sympify(c,locals={'ell':ell})for c in row]for row in K])for K in D['kernel_graphs']];R=Ks[1].row_join(Ks[0]);C0=s.zeros(12);C1=s.zeros(12)
for v,C in [(v0,C0),(v1,C1)]:
 for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
A0=mm(mm(R.T,C0),R);A1=mm(mm(R.T,C1),R);assert A0[6:,:]==s.zeros(6,12)and A0[:,6:]==s.zeros(12,6);assert A1[:6,:]==s.zeros(6,12)and A1[:,:6]==s.zeros(12,6)
def isunit(p):
 num,den=s.fraction(s.cancel(p));poly=s.Poly(num,ell,domain=s.QQ)
 for f in [s.Poly(ell,ell),s.Poly(ell-1,ell),s.Poly(ell+1,ell)]:
  while poly.degree()>0:
   q,r=divmod(poly,f)
   if r:break
   poly=q
 return poly.degree()==0
def darboux(A):
 n=A.rows;remaining=[s.eye(n)[:,j]for j in range(n)];chosen=[];pivots=[]
 while remaining:
  opts=[]
  for i in range(len(remaining)):
   for j in range(i+1,len(remaining)):
    p=s.cancel((remaining[i].T*A*remaining[j])[0])
    if p!=0:opts.append((not isunit(p),s.count_ops(p),i,j,p))
  assert opts;_,_,i,j,p=min(opts,key=lambda r:r[:4]);a=remaining[i];b=(remaining[j]/p).applyfunc(s.cancel);chosen.extend([a,b]);pivots.append({'pivot':str(s.factor(p)),'unit_on_declared_open':isunit(p)});nr=[]
  for k,x in enumerate(remaining):
   if k in [i,j]:continue
   ax=s.cancel((a.T*A*x)[0]);bx=s.cancel((b.T*A*x)[0]);nr.append((x-ax*b+bx*a).applyfunc(s.cancel))
  remaining=nr
 S=s.Matrix.hstack(*chosen);J=s.diag(*[s.Matrix([[0,1],[-1,0]])for _ in range(n//2)]);assert(S.T*A*S-J).applyfunc(s.cancel)==s.zeros(n);return S,pivots
S0,p0=darboux(A0[:6,:6]);S1,p1=darboux(A1[6:,6:]);RT=mm(R,s.diag(S0,S1));print('PAIR_DARBOUX_PIVOTS',p0,p1,'detRT',s.factor(RT.det()),flush=True)
Z=s.eye(12);Z[:,10]=v0;Z[:,11]=v1;assert s.factor(Z.det())==-ell;NB=N*Z;cols=[]
for k in range(12):
 C=s.zeros(12)
 for co,(i,j)in zip(NB[:,k],PAIRS):C[i,j]=co;C[j,i]=-co
 Cp=mm(mm(RT.T,C),RT);cols.append(s.Matrix([Cp[i,j]for i,j in PAIRS]))
B=s.Matrix.hstack(*cols);scales=[]
for j in range(12):
 den=s.factor(s.lcm([s.denom(c)for c in B[:,j]]));num=(B[:,j]*den).applyfunc(s.cancel);gg=s.factor(s.gcd_list(list(num)));f=s.cancel(den/gg);scales.append(f);B[:,j]=(B[:,j]*f).applyfunc(s.cancel)
assert all(s.denom(c)==1 for c in B);print('PAIR_ADAPTED_KERNEL','nonzero',sum(c!=0 for c in B),'coefficient_terms',sum(len(s.Poly(c,ell).terms())for c in B if c!=0),'maxparamdegree',max(s.degree(c,ell)for c in B if c!=0),'scales',list(map(str,scales)),time.monotonic()-start,flush=True)
rec={'status':'EXACT_GLOBAL_PAIR_DARBOUX_DISCOVERY_NOT_NECESSITY','pair_graph_det':D['graph_difference_determinant'],'Darboux_pivots':[p0,p1],'all_Darboux_pivots_units':all(r['unit_on_declared_open']for r in p0+p1),'RT':[[str(c)for c in row]for row in RT.tolist()],'RT_det':str(s.factor(RT.det())),'compact_Z':[[str(c)for c in row]for row in Z.tolist()],'compact_column_scales':list(map(str,scales)),'kernel_polynomial':[[str(c)for c in row]for row in B.tolist()],'seconds':time.monotonic()-start};Path('work/3342_formIII_pair_Darboux_field.json').write_text(json.dumps(rec,indent=2,default=int)+'\n')
