from pathlib import Path
import json,sys,time,itertools,math
import sympy as S
from flint import fmpq,fmpq_poly,fmpq_mpoly_ctx,fmpq_mpoly,nmod_mat
sys.path.insert(0,'code');sys.path.insert(0,'work');from importlib import import_module
m=import_module('5793_fixed_xy_original_model').build_fixed_xy_original_model('.',-1,-1)
cx=fmpq_mpoly_ctx.get(('u','f','w','tau'));ss,ff,ww,tt=cx.gens();tau,lam=S.symbols('tau lam');plane=json.load(open('work/5801_minusone_simple_plane_flat_limit.json'))['weighted_plane_coefficients'];images=[]
for row in plane:
 images.append(sum((sum((cx.constant(fmpq(c))*tt**i for i,c in enumerate(cs)),cx.constant(0))*v for cs,v in zip(row,[ss,ff,ww])),cx.constant(0)))
qs=[p.compose(*(images+[tt]))for p in m['normalized_Q']];aux=[fmpq_mpoly(p,cx)for p in json.load(open('work/5804_minusone_limit_auxiliary_conics.json'))['weighted_limit_quadrics']]
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
start=time.monotonic();ixs=[i for i,ix in enumerate(itertools.combinations(range(12),8))if set(range(6))<=set(ix)];phis=[m['normalized_sources'][1170+i].compose(*(images+[tt]))for i in ixs];P=m['normalized_P'].compose(*(images+[tt]));cubs=[ss**i*ff**j*ww**(3-i-j)for i in range(4)for j in range(4-i)];sources=[q*c for q in qs for c in cubs]+[p*v for p in phis for v in [ss,ff,ww]];targets=[P*q for q in aux];mons=sorted({tuple(w.count(i)for i in range(3))for w in itertools.combinations_with_replacement(range(3),5)});wh={ex:i for i,ex in enumerate(mons)}
def vector(p):
 dd={}
 for ex,c in p.to_dict().items():dd.setdefault(wh[ex[:3]],{})[ex[3]]=c
 return {i:fmpq_poly([v.get(j,0)for j in range(max(v)+1)])for i,v in dd.items()}
sv=[vector(p)for p in sources];bv=[vector(p)for p in targets];prime=1009;at=9

def md(c):return int(c.numerator)%prime*pow(int(c.denominator)%prime,-1,prime)%prime
AM=nmod_mat([[md(v.get(i,fmpq_poly([]))(at))for i in range(21)]for v in sv],prime);R,rank=AM.rref();rows=[next(j for j in range(21)if R[i,j])for i in range(rank)];RT,rt=AM.transpose().rref();cols=[next(j for j in range(195)if RT[i,j])for i in range(rt)];assert rank==rt
print('PLANE_DEGREE5_GENERIC_SELECTION',rank,len(cols),time.monotonic()-start,flush=True);F=GaussianMultivariateFunctionField(tau);fc=F.context;zero,one=F.zero,F.one

def ffld(p):return GaussianMultivariateFraction(F,fc.from_dict({(i,):c for i,c in enumerate(p.coeffs())if c}),fc.constant(0),fc.constant(1),False)
A=[[ffld(sv[k].get(i,fmpq_poly([])))for k in cols]+[ffld(v.get(i,fmpq_poly([])))for v in bv]for i in rows]
for j in range(rank):
 k=next(i for i in range(j,rank)if A[i][j]);A[j],A[k]=A[k],A[j];p=A[j][j];A[j]=[v/p for v in A[j]]
 for i in range(j+1,rank):
  a=A[i][j]
  if a:A[i]=[v-a*w for v,w in zip(A[i],A[j])]
 print('PLANE_FIELD_PIVOT',j,time.monotonic()-start,flush=True)
Y=[[zero]*2 for i in range(rank)]
for i in range(rank-1,-1,-1):
 for j in range(2):Y[i][j]=A[i][rank+j]-sum((A[i][k]*Y[k][j]for k in range(i+1,rank)),zero)
for i in range(21):
 for j in range(2):assert sum((ffld(sv[k].get(i,fmpq_poly([])))*Y[a][j]for a,k in enumerate(cols)),zero)==ffld(bv[j].get(i,fmpq_poly([])))
D=fc.constant(1)
for row in Y:
 for v in row:assert not v.imag;D=D//D.gcd(v.den)*v.den
nums=[[str(v.real*(D//v.den))for v in row]for row in Y];out={'status':'PASS_EXACT_PLANE_P_TIMES_BOTH_AUX_QUADRICS_MEMBERSHIP','source_count':len(sources),'degree5_rows':21,'selected_source_indices':cols,'generic_selected_rank':rank,'all21_polynomial_rows_exactly_verified':True,'common_denominator':str(D),'numerators':nums,'seconds':time.monotonic()-start};Path('work/5805_minusone_plane_P_aux_membership.json').write_text(json.dumps(out,indent=2)+'\n');print('PASS_PLANE_BOTH_AUX_MEMBERSHIP','rank',rank,'D',S.factor(str(D).replace('^','**')),'seconds',time.monotonic()-start,flush=True)
