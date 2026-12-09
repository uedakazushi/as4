from pathlib import Path
import json,itertools,subprocess,os,time
from flint import fmpq_mpoly_ctx,fmpq_mpoly,nmod_mpoly_ctx,nmod_mat
st=time.monotonic();D=json.load(open('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'));p=1009;h=2;y=3;t=5;x=(pow(h,-1,p)+y*h-h*h)%p
qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex');ac=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');pc=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex')
def num(c):return int(c.numerator)*pow(int(c.denominator)%p,-1,p)%p
def ev(q,vs):return sum(num(c)*__import__('functools').reduce(lambda a,b:a*b%p,(pow(v,e,p)for v,e in zip(vs,m)),1)for m,c in q.to_dict().items())%p
quads=[fmpq_mpoly(z,qc)for z in D['quadrics']];squares={}
for a in range(p):squares.setdefault(a*a%p,[]).append(a)
sol=[]
for s in range(p):
 aa=ev(quads[1],[s,0,h,y,t]);bb=(ev(quads[1],[s,1,h,y,t])-ev(quads[1],[s,p-1,h,y,t]))*pow(2,-1,p)%p;cc=(ev(quads[1],[s,1,h,y,t])+ev(quads[1],[s,p-1,h,y,t])-2*aa)*pow(2,-1,p)%p
 if not cc:continue
 for rt in squares.get((bb*bb-4*aa*cc)%p,[]):
  f=(-bb+rt)*pow(2*cc,-1,p)%p
  if not ev(quads[0],[s,f,h,y,t]):sol.append([s,f])
print('SOLUTIONS',sol,flush=True);assert sol
s,f=sol[0];den=ev(fmpq_mpoly(D['auxiliary_denominator'],ac),[h,s,f,x,y,t]);aux=[ev(fmpq_mpoly(z,ac),[h,s,f,x,y,t])*pow(den,-1,p)%p for z in D['auxiliary_numerators']];uu,g,j=aux
V=[0]*12;V[4]=s;V[5]=f;V[7]=g;V[9]=j;V[1]=2*h*((y-2*h)*s-t*f+uu)%p;V[3]=((y-2*h)*s-2*uu)%p;V[6]=(t*f-uu)%p;V[8]=h*uu%p;V[11]=1
for jj,row in zip(D['linear_solved_coordinates'],D['linear_rows']):
 cs=[ev(fmpq_mpoly(z,pc),[x,y,t])for z in row];V[jj]=-sum(cs[k]*V[k]for k in range(12)if k!=jj)*pow(cs[jj],-1,p)%p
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
base+=['print("GF_POINT_SCHEME_DONE");','quit;'];path=Path('work/3676_generic_GF_point_scheme.sing');path.write_text('\n'.join(base)+'\n');rep={'status':'GF_EXPLORATION_ONLY','p':p,'hyt':[h,y,t],'x':x,'V':V,'R':R,'i':ii,'solutions':sol};Path('work/3676_generic_GF_point_scheme_input.json').write_text(json.dumps(rep,indent=2,default=int)+'\n');env=os.environ.copy();env['LD_LIBRARY_PATH']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu';env['SINGULAR_PROCS_DIR']='/workspace/as4-cas/root/usr/lib/x86_64-linux-gnu/singular/MOD'
r=subprocess.run(['/workspace/as4-cas/root/usr/bin/Singular','-q',str(path)],env=env,capture_output=True,text=True,timeout=45);Path('work/3676_generic_GF_point_scheme.txt').write_text(r.stdout+r.stderr);print(r.stdout,r.stderr,flush=True);assert r.returncode==0 and'?'not in r.stdout and'GF_POINT_SCHEME_DONE'in r.stdout
print('SECONDS',time.monotonic()-st,flush=True)
