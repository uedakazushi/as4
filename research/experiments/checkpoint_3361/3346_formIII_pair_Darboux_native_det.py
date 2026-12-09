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
exec(compile(Path('work/3345_field_schur_darboux.py').read_text(),'field_gram','exec'))
darboux=lambda A:field_darboux(A,ell)
print('PAIR_BLOCKS_READY',time.monotonic()-start,flush=True)
S0,p0=darboux(C0[:6,:6]);S1,p1=darboux(C1[:6,:6]);Delta=(Ks[1][:6,:]-Ks[0][:6,:]).applyfunc(s.cancel);Di=DomainMatrix.from_Matrix(Delta).convert_to(field).inv().to_Matrix();RT=mm(Ks[1],mm(Di,S0)).row_join(mm(Ks[0],mm(Di,S1)));print('PAIR_DARBOUX_PIVOTS',p0,p1,'detRT',s.factor(field.to_sympy(DomainMatrix.from_Matrix(RT).convert_to(field).det())),flush=True)
Z=s.eye(12);Z[:,10]=v0;Z[:,11]=v1;assert s.factor(Z.det())==-ell;NB=N*Z;cols=[]
for k in range(12):
 C=s.zeros(12)
 for co,(i,j)in zip(NB[:,k],PAIRS):C[i,j]=co;C[j,i]=-co
 Cp=mm(mm(RT.T,C),RT);cols.append(s.Matrix([Cp[i,j]for i,j in PAIRS]))
B=s.Matrix.hstack(*cols);scales=[]
for j in range(12):
 den=s.factor(s.lcm([s.denom(c)for c in B[:,j]]));num=(B[:,j]*den).applyfunc(s.cancel);gg=s.factor(s.gcd_list(list(num)));f=s.cancel(den/gg);scales.append(f);B[:,j]=(B[:,j]*f).applyfunc(s.cancel)
assert all(s.denom(c)==1 for c in B);print('PAIR_ADAPTED_KERNEL','nonzero',sum(c!=0 for c in B),'coefficient_terms',sum(len(s.Poly(c,ell).terms())for c in B if c!=0),'maxparamdegree',max(s.degree(c,ell)for c in B if c!=0),'scales',list(map(str,scales)),time.monotonic()-start,flush=True)
rec={'status':'EXACT_GLOBAL_PAIR_DARBOUX_DISCOVERY_NOT_NECESSITY','pair_graph_det':D['graph_difference_determinant'],'Darboux_pivots':[p0,p1],'all_Darboux_pivots_units':all(r['unit_on_declared_open']for r in p0+p1),'RT':[[str(c)for c in row]for row in RT.tolist()],'RT_det':str(s.factor(field.to_sympy(DomainMatrix.from_Matrix(RT).convert_to(field).det()))),'compact_Z':[[str(c)for c in row]for row in Z.tolist()],'compact_column_scales':list(map(str,scales)),'kernel_polynomial':[[str(c)for c in row]for row in B.tolist()],'seconds':time.monotonic()-start};Path('work/3346_formIII_pair_Darboux_native_det.json').write_text(json.dumps(rec,indent=2,default=int)+'\n')
