from pathlib import Path
exec(compile(Path('work/3299_formIII_involution_candidates.py').read_text().split('normals=[]')[0],'original_models','exec'))
from sympy.polys.matrices import DomainMatrix
field=s.QQ.frac_field(ell)
def dm(A):return DomainMatrix.from_Matrix(A).convert_to(field)
def mm(A,B):return(dm(A)*dm(B)).to_Matrix()
def isunit(p):
 for a in [s.fraction(s.cancel(p))[0],s.fraction(s.cancel(p))[1]]:
  poly=s.Poly(a,ell,domain=s.QQ)
  for f in [s.Poly(ell,ell),s.Poly(ell-1,ell),s.Poly(ell+1,ell)]:
   while poly.degree()>0:
    q,r=divmod(poly,f)
    if r:break
    poly=q
  if poly.degree()>0:return False
 return p!=0
exec(compile(Path('work/3345_field_schur_darboux.py').read_text(),'field_gram','exec'))
d=json.loads(Path('work/3323_formIII_double_parity_sparse.json').read_text());Q=s.Matrix([[s.sympify(c,locals={'ell':ell})for c in row]for row in d['frame_Q']]);order=[i for i,sg in enumerate(d['frame_sign'])if sg==1]+[i for i,sg in enumerate(d['frame_sign'])if sg==-1];Q=Q.extract(order,range(12));C0=s.zeros(12);C1=s.zeros(12)
for v,C in [(v0,C0),(v1,C1)]:
 for co,(i,j)in zip(N*v,PAIRS):C[i,j]=co;C[j,i]=-co
D0=mm(mm(Q,C0),Q.T);D1=mm(mm(Q,C1),Q.T);A=D0[:6,:6];B=D0[:6,6:];detA=s.factor(field.to_sympy(dm(A).det()));detB=s.factor(field.to_sympy(dm(B).det()));print('PARITY_PAIR_BLOCKS','detA',detA,'detB',detB,'Anonzero',sum(c!=0 for c in A),'Bnonzero',sum(c!=0 for c in B),flush=True)
P,pivs=field_darboux(A,ell);Sm=(dm(B).inv()*dm(P).inv().transpose()).to_Matrix();Qnew=mm(s.diag(P.T,Sm.T),Q);J=s.diag(*[s.Matrix([[0,1],[-1,0]])for _ in range(3)]);const=s.BlockMatrix([[J,s.eye(6)],[-s.eye(6),J]]).as_explicit();assert mm(mm(Qnew,C0),Qnew.T)==const;sg=s.diag(*([1]*6+[-1]*6));assert mm(mm(Qnew,C1),Qnew.T)==-sg*const*sg;print('CONSTANT_MODEL_PAIR_VERIFIED','pivots',pivs,'Qnewdet',s.factor(field.to_sympy(dm(Qnew).det())),time.monotonic()-start,flush=True)
E=s.Matrix([[s.sympify(c,locals={'ell':ell})for c in row]for row in d['compact_E']]);NB=mm(N,dm(E).inv().to_Matrix());cols=[]
for k in range(12):
 C=s.zeros(12)
 for co,(i,j)in zip(NB[:,k],PAIRS):C[i,j]=co;C[j,i]=-co
 Cp=mm(mm(Qnew,C),Qnew.T);cols.append(s.Matrix([Cp[i,j]for i,j in PAIRS]))
K=s.Matrix.hstack(*cols);scales=[]
for j in range(12):
 den=s.factor(s.lcm([s.denom(c)for c in K[:,j]]));vv=(K[:,j]*den).applyfunc(s.cancel);gg=s.factor(s.gcd_list(list(vv)));fac=s.cancel(den/gg);scales.append(fac);K[:,j]=(K[:,j]*fac).applyfunc(s.cancel)
print('PARITY_PAIR_KERNEL','nonzeros',sum(c!=0 for c in K),'coefficient_terms',sum(len(s.Poly(c,ell).terms())for c in K if c!=0),'maxparamdegree',max(s.degree(c,ell)for c in K if c!=0),time.monotonic()-start,flush=True)
rec={'status':'EXACT_GLOBAL_CONSTANT_MODEL_PAIR_PARITY_PRESERVING_DISCOVERY_NOT_NECESSITY','detA':str(detA),'detB':str(detB),'Darboux_pivots':pivs,'Qnew':[[str(c)for c in row]for row in Qnew.tolist()],'Qnew_det':str(s.factor(field.to_sympy(dm(Qnew).det()))),'compact_E':d['compact_E'],'column_scales':list(map(str,scales)),'kernel_polynomial':[[str(c)for c in row]for row in K.tolist()],'seconds':time.monotonic()-start};Path('work/3347_formIII_parity_pair_normalization.json').write_text(json.dumps(rec,indent=2,default=int)+'\n')
