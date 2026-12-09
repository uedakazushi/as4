import sympy as s,json
from pathlib import Path
from itertools import combinations
from sympy.polys.matrices import DomainMatrix
D=json.loads(Path('certificates/scalar_quarter_zero_commutator_multilinear_certificate.json').read_text());N=s.Matrix([[s.Rational(v)for v in row]for row in D['kernel']]);z=s.symbols('z0:18');pairs=list(combinations(range(4),2));ix=list(combinations(range(12),2));C=s.zeros(12)
for(a,b),v in zip(ix,N.T*s.Matrix(z)):C[a,b]=v;C[b,a]=-v
T=s.zeros(12);perm=[1,2,0,3]
for j,(a,b)in enumerate(pairs):
 aa,bb=perm[a],perm[b];k=pairs.index(tuple(sorted((aa,bb))));T[k,j]=1;T[k+6,j+6]=1 if aa<bb else-1
CP=T*C*T.T;vals=[CP[a,b]for a,b in ix];A=s.Matrix([vals[j]for j in D['free']]).jacobian(z);b=s.symbols('b0:6');w,h,g=s.symbols('w h g');F=s.QQ.alg_field_from_poly(s.Poly(w*w+w+1,w),alias='omega');omega=F.unit
for case,lam in enumerate([F.one,omega,omega*omega]):
 AF=DomainMatrix.from_Matrix(A).convert_to(F)-DomainMatrix.eye(18,F).scalarmul(lam);ker=AF.nullspace().to_list();print('CASE',case,'DIM',len(ker),flush=True)
 assert len(ker)==6
 def expr(c):
  ls=c.to_list();return sum(s.Rational(v)*w**(len(ls)-j-1)for j,v in enumerate(ls))
 zz=[sum(expr(ker[k][j])*b[k]for k in range(6))for j in range(18)];j=next(k for k in range(6)if zz[0].coeff(b[k])!=0);c=zz[0].coeff(b[j]);inv=s.invert(c,w*w+w+1,w);su={b[j]:s.expand((1-zz[0]+c*b[j])*inv)};variables=[v for k,v in enumerate(b)if k!=j]
 red=lambda e:s.rem(s.expand(e),w*w+w+1,w)
 zz=[red(e.subs(su))for e in zz];CC=s.zeros(12)
 for(aa,bb),v in zip(ix,N.T*s.Matrix(zz)):CC[aa,bb]=red(v);CC[bb,aa]=-CC[aa,bb]
 def pf(ids):
  if not ids:return s.Integer(1)
  return red(sum((-1)**(k+1)*CC[ids[0],ids[k]]*pf(ids[1:k]+ids[k+1:])for k in range(1,len(ids))))
 p=pf(list(range(6)));adj=s.zeros(6)
 for a,c in combinations(range(6),2):adj[a,c]=(-1)**(a+c)*pf([k for k in range(6)if k not in[a,c]]);adj[c,a]=-adj[a,c]
 B=CC[:6,6:];ES=(p*CC[6:,6:]+B.T*adj*B).applyfunc(red);roots=[zz[j]for j,ww in enumerate(D['weights'])if ww!=[1,1,1,1]];units=[]
 for root in roots:
  poly=s.Poly(root,*variables);lc=poly.LC();normal=red(root*s.invert(lc,w*w+w+1,w))
  if normal!=1 and normal not in units:units.append(normal)
 prod=red(s.prod(units));print('UNIT_FACTORS',case,list(map(str,units)),flush=True)
 def fmt(e):
  pol=s.Poly(red(e),*variables,h,g);parts=[]
  for ex,co in pol.terms():
   mon='*'.join(str(v)+('^'+str(k)if k>1 else'')for v,k in zip(variables+[h,g],ex)if k);parts.append('('+str(co).replace('**','^')+')'+('*'+mon if mon else''))
  return'+'.join(parts).replace('+-','-')
 qs=[ES[j,k]for j,k in combinations(range(6),2)if ES[j,k]!=0]+[h*p-1,g*prod-1];script='ring r=(0,w),('+','.join(map(str,variables+[h,g]))+'),dp;\nminpoly=w^2+w+1;\nideal J='+','.join(map(fmt,qs))+';\nideal G=slimgb(J);\nprint("SIZE");size(G);print("DIM");dim(G);\nwrite("work/532_'+str(case)+'_basis.txt",string(G));\nquit;\n';Path('work/532_'+str(case)+'.sing').write_text(script);Path('work/532_'+str(case)+'_coordinates.json').write_text(json.dumps({'z':list(map(str,zz)),'p':str(p)},indent=2)+'\n')
