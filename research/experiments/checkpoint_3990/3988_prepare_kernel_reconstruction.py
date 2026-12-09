from pathlib import Path
import json,gzip,itertools,struct,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_poly,fmpq
st=time.monotonic();ns={};s=Path('work/3962_rebuild_compact_sources.py').read_text();s=s[:s.index('@functools.cache')];exec(compile(s,'fresh_C_for_kernel','exec'),ns);pc=fmpq_mpoly_ctx.get(('x','y','t'));free=[0,1,3,4,5,6,8,9,11];coeff=[]
for i,j in itertools.combinations(range(12),2):
 d=[{}for _ in range(9)]
 for e,c in ns['C'][i][j].to_dict().items():
  ix=next(k for k in range(9)if e[free[k]]);assert sum(e[:12])==1;d[ix][tuple(int(a)for a in e[12:])]=c
 coeff.extend([pc.from_dict(a)for a in d])
a=[int(s)for s in Path('work/3965_trace_probe.txt').read_text().splitlines()];p=1009;F=nmod_poly(a[:6]+[1],p);A=[nmod_poly(a[6+6*i:12+6*i],p)for i in range(8)]+[nmod_poly([1],p)];z=nmod_poly([],p);CC=[[z for _ in range(12)]for _ in range(12)];pt=[2,3,7]
def ev(q):
 c=0
 for e,v in q.to_dict().items():
  vv=int(v.numerator)*pow(int(v.denominator),-1,p)%p
  for i,n in enumerate(e):vv=vv*pow(pt[i],int(n),p)%p
  c=(c+vv)%p
 return c
for k,(i,j)in enumerate(itertools.combinations(range(12),2)):
 q=sum((ev(co)*AA for co,AA in zip(coeff[9*k:9*k+9],A)),z)%F;CC[i][j]=q;CC[j][i]=-q
rem=list(range(12));R=[];mat=[r[:]for r in CC]
for step in range(2):
 pair=next((i,j)for ii,i in enumerate(rem)for j in rem[ii+1:]if mat[i][j].gcd(F).degree()==0);i,j=pair;R.extend(pair);aa=mat[i][j];gg,iv,_=aa.xgcd(F);assert gg.degree()==0;iv=iv*pow(int(gg[0]),-1,p)%F;nr=[k for k in rem if k not in pair]
 for k in nr:
  for l in nr:mat[k][l]=(mat[k][l]+(mat[k][i]*mat[j][l]-mat[k][j]*mat[i][l])*iv)%F
 rem=nr
assert all(not mat[i][j]for i in rem for j in rem);raw=Path('work/3965_reconstructed_trace.txt').read_text()+Path('work/3981_reconstructed_tangent.txt').read_text()+''.join(str(q)+';\n'for q in coeff);Path('work/3988_kernel_functions.txt').write_text(raw);Path('work/3988_kernel_pivot.txt').write_text(' '.join(map(str,R))+'\n');Path('work/3988_kernel_setup.json').write_text(json.dumps({'status':'GF_PIVOT_CONTROL_ONLY','pivot_four':R,'complement_eight':rem,'coefficient_order':'upper_pairs_12_each9unit_free','C_coefficients':list(map(str,coeff)),'prime':p,'point':pt,'seconds':time.monotonic()-st},indent=2)+'\n');print('GF_PIVOT_FOUR',R,'COMPLEMENT',rem,'C_SCHUR_ZERO',time.monotonic()-st)
