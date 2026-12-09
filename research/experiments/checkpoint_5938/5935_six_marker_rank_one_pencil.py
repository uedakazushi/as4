from pathlib import Path
import json,itertools,time,sys
import sympy as S
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
st=time.monotonic();d=json.load(open('work/5906_conditional_six_free_model.json'));lm=json.load(open('work/5907_six_free_marker_tests.json'));cx=fmpq_mpoly_ctx.get(tuple('v'+str(i)for i in range(6))+('k','tau'));Q=[fmpq_mpoly(p,cx)for p in d['quadrics']];P=fmpq_mpoly(d['P'],cx);L=[fmpq_mpoly(p,cx)for p in lm['marker_linears']];ks,ts=S.symbols('k tau');F=GaussianMultivariateFunctionField(ks,ts);pc=F.context;z,o=F.zero,F.one;mons=sorted({tuple(w.count(i)for i in range(6))for w in itertools.combinations_with_replacement(range(6),2)});wh={e:i for i,e in enumerate(mons)};prime=1009

def ff(p):return GaussianMultivariateFraction(F,p,pc.constant(0),pc.constant(1),False)
def pv(p):
 dd=[{}for ex in mons]
 for ex,c in p.to_dict().items():dd[wh[ex[:6]]][ex[6:]]=c
 return[ff(pc.from_dict(x))for x in dd]
def ev(x):
 def ep(p):return sum(int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)*pow(8,int(a),prime)*pow(9,int(b),prime)for(a,b),c in p.to_dict().items())%prime
 return ep(x.real)*pow(ep(x.den),-1,prime)%prime
A=list(map(pv,Q));AA=[[ev(c)for c in row]for row in A];RR,rank=nmod_mat([[AA[i][j]for i in range(15)]for j in range(21)],prime).rref();assert rank==10;ids=[next(j for j in range(15)if RR[i,j])for i in range(10)];RR,rr=nmod_mat([AA[i]for i in ids],prime).rref();assert rr==10;piv=[next(j for j in range(21)if RR[i,j])for i in range(10)];free=[j for j in range(21)if j not in piv];rows=[A[j]+[o if i==h else z for h in range(10)]for i,j in enumerate(ids)]
for i,col in enumerate(piv):
 hit=next(h for h in range(i,10)if rows[h][col]);rows[i],rows[hit]=rows[hit],rows[i];dd=rows[i][col];rows[i]=[c/dd for c in rows[i]]
 for h in range(10):
  if h!=i and rows[h][col]:c=rows[h][col];rows[h]=[a-c*b for a,b in zip(rows[h],rows[i])]
 print('QUAD_SMALL_RREF_PIVOT',i,'SEC',time.monotonic()-st,flush=True)
def reduce(row):
 out=row[:];co=[z for h in range(10)]
 for i,col in enumerate(piv):
  c=out[col]
  if c:
   out=[a-c*b for a,b in zip(out,rows[i][:21])];co=[a+c*b for a,b in zip(co,rows[i][21:])]
 return[out[j]for j in free],co
for row in A:assert not any(reduce(row)[0])
V=cx.gens()[:6];B=[]
for ll in L:
 projs=[reduce(pv(ll*v))[0]for v in V];B.append([[projs[c][r]for c in range(6)]for r in range(11)])
print('QUAD_QUOTIENT_BILINEAR_PENCIL_READY',time.monotonic()-st,flush=True);BG=[[[ev(c)for c in row]for row in b]for b in B];pairs=list(itertools.combinations_with_replacement(range(3),2));selected=[];eqgf=[]
def minors(matrix,r,s,c,t):
 out=[]
 for i,j in pairs:
  a=matrix[i][r][c]*matrix[j][s][t]-matrix[i][r][t]*matrix[j][s][c]
  if i!=j:a+=matrix[j][r][c]*matrix[i][s][t]-matrix[j][r][t]*matrix[i][s][c]
  out.append(a)
 return out
for r,s in itertools.combinations(range(11),2):
 for c,t in itertools.combinations(range(6),2):
  eq=[x%prime for x in minors(BG,r,s,c,t)];old=len(eqgf)
  if nmod_mat(eqgf+[eq],prime).rank()>old:eqgf.append(eq);selected.append([r,s,c,t])
  if len(selected)==5:break
 if len(selected)==5:break
assert len(selected)==5;eqs=[minors(B,*x)for x in selected];GG,rr=nmod_mat(eqgf,prime).rref();assert rr==5;epiv=[next(j for j in range(6)if GG[i,j])for i in range(5)];efree=next(j for j in range(6)if j not in epiv)
for i,col in enumerate(epiv):
 hit=next(h for h in range(i,5)if eqs[h][col]);eqs[i],eqs[hit]=eqs[hit],eqs[i];dd=eqs[i][col];eqs[i]=[a/dd for a in eqs[i]]
 for h in range(5):
  if h!=i and eqs[h][col]:cc=eqs[h][col];eqs[h]=[a-cc*b for a,b in zip(eqs[h],eqs[i])]
 print('RANK1_PENCIL_MINOR_RREF_PIVOT',i,'SEC',time.monotonic()-st,flush=True)
nu=[z]*6;nu[efree]=o
for i,col in enumerate(epiv):nu[col]=-eqs[i][efree]
if nu[0]:co=[nu[0],nu[1],nu[2]]
elif nu[3]:co=[nu[1],nu[3],nu[4]]
else:co=[nu[2],nu[4],nu[5]]
dd=next(c for c in co if c);co=[c/dd for c in co];M=[[sum((co[j]*B[j][r][c]for j in range(3)),z)for c in range(6)]for r in range(11)];r,c=next((r,c)for r in range(11)for c in range(6)if M[r][c]);assert all(M[a][b]*M[r][c]==M[a][c]*M[r][b]for a in range(11)for b in range(6));q=[M[r][j]/M[r][c]for j in range(6)];Kcoeff=[z]*6
for jj,ll in enumerate(L):
 for ex,value in ll.to_dict().items():j=next(i for i in range(6)if ex[i]);Kcoeff[j]+=co[jj]*ff(pc.from_dict({ex[6:]:value}))
Knormal=next(v for v in Kcoeff if v);Kcoeff=[v/Knormal for v in Kcoeff];check=z
for ex,value in P.to_dict().items():
 term=ff(pc.from_dict({ex[6:]:value}))
 for j in range(6):term*=q[j]**int(ex[j])
 check+=term
assert not check;identities=[]
for j in range(6):
 if j==c:continue
 coeff=[z]*6;coeff[j]=o;coeff[c]=-q[j];vec=[z]*21
 for a in range(6):
  for b in range(6):
   ee=[0]*6;ee[a]+=1;ee[b]+=1;vec[wh[tuple(ee)]]+=Kcoeff[a]*coeff[b]
 residual,lift=reduce(vec);assert not any(residual)
 assert all(sum((lift[h]*A[ids[h]][k]for h in range(10)),z)==vec[k]for k in range(21));identities.append({'linear_index':j,'lift':lift})
def enc(v):assert not v.imag;return {'n':str(v.real),'d':str(v.den)}
report={'status':'PASS_EXACT_CONDITIONAL_SIX_MODEL_ONE_MARKER_LINEAR_NECESSITY_VIA_RANK1_PENCIL','conditional_on_first_unproven_three_additional_L':True,'source_quadric_rank':10,'source_quadric_indices':ids,'pivot_monomials':piv,'minor_indices':selected,'marker_combination':list(map(enc,co)),'K_coefficients':list(map(enc,Kcoeff)),'bad_Pzero_point':list(map(enc,q)),'bad_point_P_zero':True,'kernel_pivot':c,'K_times_five_linear_identities':[{'linear_index':d['linear_index'],'lift':list(map(enc,d['lift']))}for d in identities],'all_five_QQ_parameter_degree2_identities_all21_rows_checked':True,'seconds':time.monotonic()-st};Path('work/5935_six_marker_rank_one_pencil.json').write_text(json.dumps(report,indent=2)+'\n');print('RANK_ONE_NATIVE_CONDITIONAL_P_LINEAR_PASS',time.monotonic()-st,flush=True)
