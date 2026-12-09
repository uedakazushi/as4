exec(open('work/5095_third_S_coordinate_and_even_Y_gcd.py').read().split('gcd=None')[0])
from first_I_resonant_third_degree40_open import leafpoly
from exact_gaussian_number_field import Field,Wrapped,tt as number_t,ii as number_i
from exact_iterated_quadratic_algebra import full_norm
from first_I_resonant_third_all_finite_Punit_AS import separate_graphs
_,graphs=separate_graphs(P,E.square)
def run(name,pol,rg,ug,zg,expected=None):
 base=Wrapped(Field([(str(co),'0')for co in pol.coeffs()]));nt=base(number_t);im=base(number_i)
 def vp(p,at):
  out=base.zero
  for co in reversed(p.coeffs()):out=out*at+base(co)
  return out
 rr=vp(rg,nt);at=vp(ug,nt);zz=vp(zg,nt);assert rr*rr==base(2)
 dd=3-2*rr;bb=dd**3;t=rr/(2*dd**2);YY=zz/(t*(1-bb/at**2));cache={}
 def leaf(v):
  key=(str(v.real),str(v.imag),str(v.den))
  if key not in cache:cache[key]=(vp(leafpoly(v.real),at)+im*vp(leafpoly(v.imag),at))/vp(leafpoly(v.den),at)
  return cache[key]
 def kv(v):return leaf(v.a)+rr*leaf(v.b)
 def ev(v):return kv(v.a)+YY*kv(v.b)
 assert YY*YY==kv(E.square);sq=ev(F.square)
 if sq:J=IteratedQuadraticAlgebra(base,sq);eta=J.generator
 else:J=base;eta=J.zero
 def fv(v):return J(ev(v.a))+eta*J(ev(v.b))
 ww=[fv(v)for v in W];cc=[[fv(v)for v in row]for row in C]
 assert not fv(P);print('PZERO_EVALUATED',name,'eta0',not sq,time.monotonic()-st,flush=True)
 def rref(rows):
  a=[list(row)for row in rows];nr,nc=len(a),len(a[0]);rank=0;piv=[]
  for j in range(nc):
   idx=next((i for i in range(rank,nr)if full_norm(a[i][j])),None)
   if idx is None:
    assert all(not a[i][j]for i in range(rank,nr)),('NONUNIT',name,rank,j);continue
   a[rank],a[idx]=a[idx],a[rank];iv=J.one/a[rank][j];a[rank]=[v*iv for v in a[rank]]
   for i in range(nr):
    if i!=rank and a[i][j]:
     v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[rank])]
   piv.append(j);rank+=1
   if rank==nr:break
  assert all(not v for row in a[rank:]for v in row)
  return rank,piv
 ranks=[];pivots=[]
 for d in[1,2,3,4]:
  rows=[[ww[i*4**(4-d)+j]for j in range(4**(4-d))]for i in range(4**d)]
  rank,piv=rref(rows);ranks.append(rank);pivots.append(piv)
 cr,cp=rref(cc);print('EXACT_PZERO_RANKS',name,ranks,'C',cr,time.monotonic()-st,flush=True)

 if name=='X17_Zminus34r':
  cols=pivots[1];rel=[[ww[16*i+j]for j in cols]for i in range(16)]
  sym=[[rel[4*i+j][q]+rel[4*j+i][q]if i!=j else rel[4*i+i][q]for q in range(6)]for i in range(4)for j in range(i,4)]
  def echelon(rows):
   a=[list(row)for row in rows];nr,nc=len(a),len(a[0]);rank=0;piv=[]
   for j in range(nc):
    idx=next((i for i in range(rank,nr)if full_norm(a[i][j])),None)
    if idx is None:assert all(not a[i][j]for i in range(rank,nr));continue
    a[rank],a[idx]=a[idx],a[rank];iv=J.one/a[rank][j];a[rank]=[v*iv for v in a[rank]]
    for i in range(nr):
     if i!=rank and a[i][j]:
      v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[rank])]
    piv.append(j);rank+=1
    if rank==nr:break
   return a[:rank],piv
  red,pc=echelon(sym);assert len(pc)==5;free=next(j for j in range(6)if j not in pc);v=[J.zero]*6;v[free]=J.one
  for row,j in zip(red,pc):v[j]=-row[free]
  comm=[sum((rr*vv for rr,vv in zip(row,v)),J.zero)for row in rel]
  assert all(comm[4*i+j]==-comm[4*j+i]for i in range(4)for j in range(4))
  fs=[comm[4*i+j]for i in range(4)for j in range(i+1,4)];pf=fs[0]*fs[5]-fs[1]*fs[4]+fs[2]*fs[3]
  print('X17_SYMPROJ_DIM',len(pc),'COMM_DECOMPOSABLE',not pf,'COMM',[str(v)for v in fs],flush=True)
  # Preserve all exact constant values in the finite algebra basis.
  def enc(v):
   if hasattr(v,'p'):return[str(c)for c in base.K.vec(v.p)]
   return[enc(v.a),enc(v.b)]
  Path('work/5112_X17_exact_relations.json').write_text(json.dumps({'eta_square':enc(sq),'r_graph':str(rg),'u_modulus':str(pol),'full_W':[enc(v)for v in ww],'relation_columns':cols,'relation_frame':[[enc(v)for v in row]for row in rel],'symmetric_rank':len(pc),'unique_commutator':[enc(v)for v in comm],'commutator_decomposable':not pf},indent=2)+'\n')
 return {'name':name,'eta_zero':not sq,'top_flattening_ranks':ranks,'pivot_columns':pivots,'compact_C_rank':cr}
out=[];p2=qqpoly('u^2-2');rg=qqpoly('u');delta=qqpoly('3-2*u')
for sign in[1,-1]:out.append(run('X9_Z'+str(sign)+'6r',p2,rg,delta,qqpoly(str(sign*6)+'*u')))
out.append(run('X1_Zminus2r',p2,rg,-delta,qqpoly('-2*u')))
b4=qqpoly('u^4-120*u^3+270*u^2-120*u+1');rr=qqpoly(graphs[str('u^4-120*u^3+270*u^2-120*u+1')]['critical_r_graph'])
out.append(run('X17_Zminus34r',b4,rr,qqpoly('u'),-34*rr))
Path('work/5112_third_Pzero_extra_structure.json').write_text(json.dumps({'status':'PASS_EXACT_FOUR_THIRD_PZERO_CLASS_TOP_RANKS','cases':out,'seconds':time.monotonic()-st},indent=2)+'\n')
