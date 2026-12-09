from sympy.polys.matrices import DomainMatrix

def field_darboux(A,ell):
 F=s.QQ.frac_field(ell);aa=DomainMatrix.from_Matrix(A).convert_to(F).to_list();n=A.rows;zero=F.zero;one=F.one
 def bil(a,b):return sum((a[i]*aa[i][j]*b[j]for i in range(n)for j in range(n)if a[i]and aa[i][j]and b[j]),zero)
 remaining=[[one if i==j else zero for i in range(n)]for j in range(n)];chosen=[];pivots=[]
 while remaining:
  opts=[]
  for i in range(len(remaining)):
   for j in range(i+1,len(remaining)):
    p=bil(remaining[i],remaining[j])
    if p:
     ps=F.to_sympy(p);opts.append((not isunit(ps),s.count_ops(ps),i,j,p,ps))
  assert opts;_,_,i,j,p,ps=min(opts,key=lambda r:r[:4]);a=remaining[i];b=[x/p for x in remaining[j]];chosen.extend([a,b]);pivots.append({'pivot':str(s.factor(ps)),'unit_on_declared_open':isunit(ps)});nr=[]
  for k,x in enumerate(remaining):
   if k in [i,j]:continue
   ax=bil(a,x);bx=bil(b,x);nr.append([xx-ax*bb+bx*av for xx,bb,av in zip(x,b,a)])
  remaining=nr
 S=s.Matrix.hstack(*[s.Matrix([F.to_sympy(c)for c in v])for v in chosen]);J=s.diag(*[s.Matrix([[0,1],[-1,0]])for _ in range(n//2)]);assert mm(mm(S.T,A),S)==J;return S,pivots
