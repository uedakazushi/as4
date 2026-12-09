from pathlib import Path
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
C=[[0]*12 for _ in range(12)]
for row,(i,j)in zip(D['global_kernel_numerator'],itertools.combinations(range(12),2)):
 c=sum(ev(fmpq_mpoly(z,pc),[x,y,t])*v for z,v in zip(row,V))%p;C[i][j]=c;C[j][i]=-c%p
assert nmod_mat(C,p).rank()==6;assert nmod_mat([r[:6]for r in C[:6]],p).det();ii=squares[p-1][0];half=pow(2,-1,p)
frame=[[0]*12 for _ in range(16)]
for col,terms in enumerate([[(1,half),(4,half)],[(3,half),(12,half)],[(7,half),(13,half),(0,-1)],[(11,half),(14,half)],[(15,1),(2,-half),(8,-half)],[(5,1),(10,1),(0,x),(2,y*half),(8,y*half),(6,t*half),(9,t*half)]]):
 for row,c in terms:frame[row][col]=c%p
for col,(i,j)in enumerate(itertools.combinations(range(4),2),6):frame[4*i+j][col]=ii;frame[4*j+i][col]=-ii%p
R=(nmod_mat(frame,p)*nmod_mat(C,p)).tolist();ctx=nmod_mpoly_ctx.get(('a','b','c','d'),p,ordering='lex');vs=ctx.gens();M=[[sum((R[4*i+j][col]*vs[i]for i in range(4)),ctx.constant(0))for j in range(4)]for col in range(6)]
perms=[(pm,(-1)**sum(pm[a]>pm[b]for a in range(4)for b in range(a+1,4)))for pm in itertools.permutations(range(4))];polys=[]
for rows in itertools.combinations(range(6),4):
 q=ctx.constant(0)
 for pm,sg in perms:
  z=ctx.constant(sg%p)
  for a,b in enumerate(pm):z*=M[rows[a]][b]
  q+=z
 polys.append(q)
base=['ring r='+str(p)+',(a,b,c,d),dp;','short=0;','ideal I='+','.join(map(str,polys))+';','ideal G=std(I);','print("HOM_DIM="+string(dim(G)));','degree(G);']
for j,v in enumerate(vs):
 sub=[ctx.constant(0)if k<j else ctx.constant(1)if k==j else z for k,z in enumerate(vs)];qs=[q.compose(*sub)for q in polys];base+=['ideal J'+str(j)+'='+','.join(str(q)for q in qs if q)+','+','.join(str(vs[k])for k in range(j))+(','if j else'')+str(vs[j])+';','ideal B'+str(j)+'=std(J'+str(j)+');','print("DISJOINT_PATCH_'+str(j)+'="+string(vdim(B'+str(j)+')));']
base+=['print("GF_POINT_SCHEME_DONE");','quit;'];path=Path('work/4035_t_axis_GF_point_scheme.sing');path.write_text('\n'.join(base)+'\n');rep={'status':'GF_EXPLORATION_ONLY','p':p,'hyt':[h,y,t],'x':x,'V':V,'R':R,'i':ii,'solutions':sol};Path('work/4035_t_axis_GF_point_scheme_input.json').write_text(json.dumps(rep,indent=2,default=int)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=45);Path('work/4035_t_axis_GF_point_scheme.txt').write_text(r.stdout+r.stderr);print('SINGULAR_LOG_SAVED',flush=True);assert r.returncode==0 and'?'not in r.stdout and'GF_POINT_SCHEME_DONE'in r.stdout
print('SECONDS',time.monotonic()-st,flush=True)
