from pathlib import Path
src=Path('work/4110_u_seven_exact_setup.py').read_text();exec(compile(src,'axis_setup','exec'))
zero_m=(0,0)
def add(a,b):
 out=dict(a)
 for m,c in b.items():
  z=out.get(m,zero)+c
  if z:out[m]=z
  elif m in out:del out[m]
 return out
def mul(a,b):
 out={}
 for ma,ca in a.items():
  for mb,cb in b.items():
   m=tuple(a+b for a,b in zip(ma,mb));z=out.get(m,zero)+ca*cb
   if z:out[m]=z
   elif m in out:del out[m]
 return out
def sc(a,c):return{m:v*c for m,v in a.items()if v*c}
point=[{zero_m:rho if use_d_chart else one},{(1,0):one},{(0,1):one},{zero_m:one if use_d_chart else rho}];M=[[{}for j in range(6)]for i in range(4)]
for i in range(4):
 for j in range(6):
  for k in range(4):
   if R[4*i+k][j]:M[i][j]=add(M[i][j],sc(point[k],R[4*i+k][j]))
def comps(c):
 if isinstance(c,NativeQuadraticFraction):return comps(c.a)+comps(c.b)
 return[c]
def primitive(q):
 den=B.polynomial_one
 for c in q.values():
  for b in comps(c):den=den*(b.den//den.gcd(b.den))
 common=B.polynomial_zero
 for c in q.values():
  for b in comps(c):common=common.gcd(b.real*(den//b.den));common=common.gcd(b.imag*(den//b.den))
 if not common:return q
 scale=lbF(GaussianMultivariateFraction(B,den,B.polynomial_zero,common));return sc(q,scale)
wedge={():{zero_m:one}}
for i in range(4):
 out={}
 for cc in itertools.combinations(range(6),i+1):
  q={}
  for k,j in enumerate(cc):
   if wedge.get(cc[:k]+cc[k+1:])and M[i][j]:q=add(q,sc(mul(wedge[cc[:k]+cc[k+1:]],M[i][j]),F(-1 if(i+k)%2 else 1)))
  if q:out[cc]=q
 wedge=out;print('EXACT_T_AXIS_POINT_EXTERIOR_ROW',i+1,len(wedge),time.monotonic()-begin,flush=True)
polys=[primitive(q)for q in wedge.values()];mons=sorted({m for q in polys for m in q},key=lambda m:(-sum(m),-m[0],-m[1]));EE,rank=nmod_mat([[sample(q.get(m,zero))for m in mons]for q in polys],prime).transpose().rref();selected=[next(j for j in range(EE.ncols())if EE[k,j])for k in range(rank)];print('PLANE_POINT_RANK',rank,'MONS',len(mons),'SELECTED',selected,flush=True);rows=[dict(polys[j])for j in selected]
def cost(c):return sum(len(q.to_dict())for b in comps(c)for q in[b.real,b.imag,b.den])
pivots=[]
for k in range(rank):
 m=next(m for m in mons if any(q.get(m)for q in rows[k:]));i=min((j for j in range(k,rank)if rows[j].get(m)),key=lambda j:cost(rows[j][m]));rows[k],rows[i]=rows[i],rows[k];iv=one/rows[k][m];rows[k]={mm:c*iv for mm,c in rows[k].items()};pivots.append(m)
 for j in range(k+1,rank):
  co=rows[j].get(m)
  if not co:continue
  for mm,c in rows[k].items():
   z=rows[j].get(mm,zero)-co*c
   if z:rows[j][mm]=z
   elif mm in rows[j]:del rows[j][mm]
 print('T_AXIS_PLANE_POINT_ELIM',k,m,time.monotonic()-begin,flush=True)
line=next(q for q in rows if q.get((1,0))and all(sum(m)<=1 for m in q));ell0=-line.get((0,0),zero)/line[(1,0)];ell1=-line.get((0,1),zero)/line[(1,0)];quad=next(q for q in rows if q.get((0,2))and all(sum(m)<=2 for m in q)and not q.get((2,0))and not q.get((1,1)));lead=quad[(0,2)];bq=(quad.get((0,1),zero)+quad.get((1,0),zero)*ell1)/lead;cq=(quad.get((0,0),zero)+quad.get((1,0),zero)*ell0)/lead
Q=NativeQuadraticFunctionField(F,bq*bq-4*cq)
def lq(c):return NativeQuadraticFraction(Q,c,F.zero)
qq=(-lq(bq)+Q.generator)/2;psi0=[lq(rho)if use_d_chart else Q.one,lq(ell0)+lq(ell1)*qq,qq,Q.one if use_d_chart else lq(rho)]
for k,q in enumerate(polys):assert not sum((lq(c)*psi0[1]**m[0]*psi0[2]**m[1]for m,c in q.items()),Q.zero)
print('PASS_EXACT_T_AXIS_ORIGINAL15_POINT_MINORS_ON_AUXILIARY_QUADRATIC',time.monotonic()-begin,flush=True)
rep={'status':'EXACT_T_AXIS_POINT_QUADRATIC_NOT_YET_CYCLE_OR_FILTRATION','ell0':enc4(ell0),'ell1':enc4(ell1),'b':enc4(bq),'c':enc4(cq),'selected':selected,'pivots':pivots,'seconds':time.monotonic()-begin};Path('work/4110_branch'+str(branch)+'_point_quadratic.json').write_text(json.dumps(rep,separators=(',',':'))+'\n')
