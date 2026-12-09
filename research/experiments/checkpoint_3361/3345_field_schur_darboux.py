from sympy.polys.matrices import DomainMatrix

def field_darboux(A,ell):
 F=s.QQ.frac_field(ell);aa=DomainMatrix.from_Matrix(A).convert_to(F).to_list();n=A.rows;zero=F.zero;one=F.one;xx=F.gens[0].numer;factors=[xx,xx-1,xx+1]
 def fu(p):
  for poly in [p.numer,p.denom]:
   for f in factors:
    while poly.degree()>0:
     q,r=poly.div(f)
     if r:break
     poly=q
   if poly.degree()>0:return False
  return bool(p)
 basis=[[one if i==j else zero for i in range(n)]for j in range(n)];chosen=[];pivots=[];E=aa
 while E:
  opts=[]
  for i in range(len(E)):
   for j in range(i+1,len(E)):
    p=E[i][j]
    if p:opts.append((not fu(p),p.numer.degree()+p.denom.degree(),len(p.numer)+len(p.denom),i,j,p))
  assert opts;_,_,_,i,j,p=min(opts,key=lambda r:r[:5]);a=basis[i];b=[x/p for x in basis[j]];chosen.extend([a,b]);pivots.append({'pivot':str(s.factor(F.to_sympy(p))),'unit_on_declared_open':fu(p)});rem=[k for k in range(len(E))if k not in [i,j]];nb=[]
  for k in rem:nb.append([x-E[i][k]*bb+(E[j][k]/p)*av for x,bb,av in zip(basis[k],b,a)])
  E=[[E[k][l]+(E[j][k]*E[i][l]-E[i][k]*E[j][l])/p for l in rem]for k in rem];basis=nb;print('DARBOUX_FIELD_PIVOT',len(chosen)//2,pivots[-1],flush=True)
 S=s.Matrix.hstack(*[s.Matrix([F.to_sympy(c)for c in v])for v in chosen]);J=s.diag(*[s.Matrix([[0,1],[-1,0]])for _ in range(n//2)]);assert mm(mm(S.T,A),S)==J;return S,pivots
