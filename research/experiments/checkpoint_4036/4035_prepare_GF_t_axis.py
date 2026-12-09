from pathlib import Path
src=Path('work/3676_construct_GF_point_scheme.py').read_text()
head='''from pathlib import Path
import json,itertools,subprocess,os,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));p=1009;h=1;x=y=0;t=3;k=845;e=93
pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
def num(c):return int(c.numerator)*pow(int(c.denominator)%p,-1,p)%p
def ev(q,vs):return sum(num(c)*__import__('functools').reduce(lambda a,b:a*b%p,(pow(v,int(e),p)for v,e in zip(vs,m)),1)for m,c in q.to_dict().items())%p
assert (2*k*k+39*k+27)%p==0 and(e*e-10-15*k)%p==0
s=(e-t)*pow(2,-1,p)%p;f=1;r=(k-2*e)%p;half=pow(2,-1,p)
V=[-2*s*t+(3-t*t)*f-t*r,3*s+2*t*f+r,(6-t*t)*f,-9*s-4*t*f-r,s,f,-7*s*half-t*f-r*half,s*t+(t*t-1)*f*half+t*r*half,7*s*half+2*t*f+r*half,s*t+(t*t*half+1)*f,-6*s*t+3*(1-t*t)*f-t*r,r];V=[v%p for v in V];sol=[[s,f]];squares={}
for a in range(p):squares.setdefault(a*a%p,[]).append(a)
'''
body=src[src.index('C=[[0]*12'):].replace('3676_generic_GF','4035_t_axis_GF')
body=body.replace("print(r.stdout,r.stderr,flush=True)","print('SINGULAR_LOG_SAVED',flush=True)")
Path('work/4035_t_axis_GF_point_scheme.py').write_text(head+body)
