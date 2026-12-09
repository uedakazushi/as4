import json,sympy as s
from pathlib import Path
from sympy.polys.matrices import DomainMatrix
x=s.Symbol('x');field=s.QQ_I.frac_field(x);src=json.load(open('work/284_six_line_family.json'));B=s.Matrix(src['B']).subs(x,s.I);Z=s.Matrix(src['Z']).subs(x,s.I);w=s.Matrix(list(Z*B*Z.T)).applyfunc(s.cancel);records=[];extra=set()
def reduced(M):return M.applyfunc(s.cancel)
def allowed(poly):
 P=s.Poly(poly,x,extension=s.I)
 if P.is_zero:return False
 for q in[x,x-1,x+1]:
  Q=s.Poly(q,x,extension=s.I)
  while P.degree()>0 and P.rem(Q).is_zero:P=P.exquo(Q)
 if P.degree()>0:extra.add(str(s.factor(P.as_expr())))
 return P.degree()==0

def unit(value):
 n,d=s.fraction(s.cancel(value));assert n!=0;allowed(n);allowed(d)
def dm(M):return DomainMatrix.from_Matrix(reduced(M)).convert_to(field)
def rank_data(M):
 R,piv=dm(M).rref();rows=list(dm(M[:,piv].T).rref()[1])if piv else [];det=s.factor(M.extract(rows,piv).det());unit(det);records.append({'shape':M.shape,'rows':rows,'cols':list(piv),'minor':str(det)});return R.to_Matrix(),list(piv),rows

def basis(M):
 if M.rows==0:return M
 _,piv,rows=rank_data(M);return M[rows,:]
def kernel(M):
 R,piv,_=rank_data(M);free=[i for i in range(M.cols)if i not in piv];N=s.zeros(M.cols,len(free))
 for k,j in enumerate(free):
  N[j,k]=1
  for r,i in enumerate(piv):N[i,k]=-R[r,j]
 assert reduced(M*N)==s.zeros(M.rows,len(free));return N
coords={0:s.ones(1)};words={0:[0]};dims=[1]
for n in range(1,5):
 M=s.Matrix(4**n,4**(4-n),list(w));rows=list(DomainMatrix.from_Matrix(M.subs(x,2).T.applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);cols=list(DomainMatrix.from_Matrix(M[rows,:].subs(x,2).applyfunc(s.expand)).convert_to(s.QQ_I).rref()[1]);det=s.factor(M.extract(rows,cols).det());unit(det);C=reduced(M[:,cols]*M.extract(rows,cols).inv());assert reduced(C*M[rows,:]-M)==s.zeros(*M.shape);coords[n]=C;words[n]=rows;dims.append(len(rows));print('flatten',n,'minor',det,flush=True)
assert dims==[1,4,6,4,1]
a,b,c,d=[s.eye(4)[i,:]for i in range(4)];u=s.Matrix([[1,0,1,x]]);v=s.Matrix([[0,1,1,1]]);q=s.Matrix([[1,1,1-s.I,0]]);ww=s.Matrix([[0,1,s.I,s.I]])
spaces={'0':s.zeros(0,4),'C':c,'D':d,'CD':c.col_join(d),'ACD':a.col_join(c).col_join(d),'ALL':s.eye(4),'L':q.col_join(d),'UV':u.col_join(v),'U':u,'V':v,'UW':u.col_join(ww),'M':s.Matrix([[1,0,0,0],[0,1,0,1-x],[0,0,1,x]])};spaces={k:S.subs(x,s.I)for k,S in spaces.items()};ideals={}
for name,S in spaces.items():
 ideals[name]={0:s.zeros(0,1)}
 for n in range(1,5):
  products=[sum((S[row,k]*coords[n][4*word+k,:]for k in range(4)),s.zeros(1,dims[n]))for word in words[n-1]for row in range(S.rows)];ideals[name][n]=basis(reduced(s.Matrix.vstack(*products)))if products else s.zeros(0,dims[n])
steps=[('C','0',c,'C'),('D','0',d,'D'),('CD','C',d,'L'),('ACD','CD',a,'M'),('ALL','ACD',b,'ALL'),('L','D',q,'UV'),('UV','U',v,'UW'),('U','0',u,'V'),('V','0',v,'U'),('UW','U',ww,'CD'),('M','UV',a,'ACD')]
steps=[(I,J,ell.subs(x,s.I),K)for I,J,ell,K in steps]
for I,J,ell,K in steps:
 assert spaces[I].rows==spaces[J].rows+1;assert reduced(spaces[J]*kernel(spaces[I]))==s.zeros(spaces[J].rows,4-spaces[I].rows)
 assert len(rank_data(spaces[J].col_join(ell))[1])==spaces[I].rows and reduced(ell*kernel(spaces[I]))==s.zeros(1,4-spaces[I].rows)
 for n in range(4):
  mul=s.Matrix.vstack(*[sum((ell[k]*coords[n+1][4*word+k,:]for k in range(4)),s.zeros(1,dims[n+1]))for word in words[n]]);E=reduced(mul*kernel(ideals[J][n+1]));rank=len(rank_data(E)[1]);T=ideals[K][n];assert T.rows==dims[n]-rank and reduced(T*E)==s.zeros(T.rows,E.cols)
 assert ideals[K][4].rows==1;print('COLON_PASS',I,J,K,flush=True)
print('EXTRA_FACTORS',sorted(extra),flush=True)
Path('work/284_six_i_filtration.json').write_text(json.dumps({'dimensions':dims,'basis_words':words,'coordinates':{n:C.tolist()for n,C in coords.items()},'spaces':{k:S.tolist()for k,S in spaces.items()},'steps':[{'I':I,'J':J,'ell':list(ell),'K':K}for I,J,ell,K in steps],'unit_minors':records,'extra_factors':sorted(extra)},indent=2,default=str)+'\n')
assert not extra;print('X_I_FILTRATION_PASS',flush=True)
