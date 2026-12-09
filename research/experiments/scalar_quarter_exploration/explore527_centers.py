exec(open('work/513_normal_quadrics.py').read().split('uv=1')[0])
uv=1;R=[]
for row in RR:
 vals=[]
 for v in row:
  a,b=s.expand(v.subs(u,uv)).as_real_imag();q=s.cancel(a+ii*b);num,den=q.as_numer_denom();vals.append(int(num)%p*pow(int(den)%p,-1,p)%p)
 R.append(vals)
bases=[{():0},{(j,):j for j in range(4)}];dims=[1,4];trans=[None,[[int(k==j)for j in range(4)]for k in range(4)]]
for deg in range(2,8):
 width=dims[-1]*4;rows=[]
 for q in range(dims[-2]):
  for rel in R:
   row=[0]*width
   for a in range(4):
    for b in range(4):
     c=rel[4*a+b]
     if c:
      for k,vv in enumerate(trans[-1][q*4+a]):row[4*k+b]=(row[4*k+b]+c*vv)%p
   rows.append(row)
 red,rank=nmod_mat(rows,p).rref();pivs=[next(k for k in range(width)if red[j,k])for j in range(rank)];free=[k for k in range(width)if k not in pivs];pos={k:j for j,k in enumerate(free)};TT=[[0]*len(free)for _ in range(width)]
 for k in free:TT[k][pos[k]]=1
 for j,k in enumerate(pivs):
  for ell in free:TT[k][pos[ell]]=-int(red[j,ell])%p
 prev=list(bases[-1]);bases.append({prev[k//4]+(k%4,):j for j,k in enumerate(free)});dims.append(len(free));trans.append(TT)
 if deg<3:continue
 n=deg-1;words=list(bases[n]);left={}
 for j in range(4):
  for k,w in enumerate(words):
   coeffs=[int(a==j)for a in range(4)]
   for a,letter in enumerate(w,2):
    new=[0]*dims[a]
    for index,c0 in enumerate(coeffs):
     if c0:
      for ell,d0 in enumerate(trans[a][4*index+letter]):new[ell]=(new[ell]+c0*d0)%p
    coeffs=new
   left[j,k]=coeffs
 roots=[a for a in range(1,p)if pow(a,n,p)==1]
 for lam in roots:
  eq=[[ (trans[deg][4*k+j][ell]-lam*left[j,k][ell])%p for k in range(dims[n])]for j in range(4)for ell in range(dims[deg])];_,rk=nmod_mat(eq,p).rref();dim=dims[n]-rk
  if dim:print('NORMAL',n,'LAMBDA',lam,'DIM',dim,flush=True)
 print('DEGREE',n,'ALL_ROOTS_TESTED',roots,flush=True)
