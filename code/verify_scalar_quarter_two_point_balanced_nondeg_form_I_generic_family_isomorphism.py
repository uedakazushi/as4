"""Exact normalizer action and complete orbit criterion for the constructed family."""
from pathlib import Path
import hashlib,itertools,json,os,re,shutil,subprocess,sys,time
from flint import fmpq,fmpq_mat,fmpq_mpoly,fmpq_mpoly_ctx
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'code'))
from scalar_quarter_fixed_projection_kernel import PAIRS
SLUG='scalar_quarter_two_point_balanced_nondeg_form_I_generic_family_isomorphism'
st=time.monotonic();ip=ROOT/'research_inputs'/(SLUG+'.json');inp=json.loads(ip.read_text())
for key in ['family_input','family_proof','normalizer_proof']:assert hashlib.sha256((ROOT/inp[key]).read_bytes()).hexdigest()==inp[key+'_sha256']
D=json.loads((ROOT/inp['family_input']).read_text());ctx=fmpq_mpoly_ctx.get(('x','y','t'),ordering='lex');x,y,t=ctx.gens();zero=ctx.constant(0);one=ctx.constant(1);half=fmpq(1,2);N=[[fmpq_mpoly(c,ctx)for c in row]for row in D['global_kernel_numerator']]
B=[[zero for _ in range(12)]for _ in range(12)]
for source,target,scale in [(0,3,1),(1,1,1),(2,4,-1),(3,0,1),(4,2,-1),(5,5,1),(6,11,-1),(7,10,-1),(8,8,-1),(9,9,-1),(10,7,-1),(11,6,-1)]:B[target][source]=ctx.constant(scale)
B[4][5]=x;B[2][5]=y
# Verify this matrix on the actual sixteen tensor-square components.
frame=[[(1,one*half),(4,one*half)],[(3,one*half),(12,one*half)],[(7,one*half),(13,one*half),(0,-one)],[(11,one*half),(14,one*half)],[(15,one),(2,-one*half),(8,-one*half)],[(5,one),(10,one),(0,x),(2,y*half),(8,y*half),(6,t*half),(9,t*half)]]
for i,j in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:frame.append([(4*i+j,one),(4*j+i,-one)])
F=[[zero for _ in range(12)]for _ in range(16)]
for j,row in enumerate(frame):
 for i,c in row:F[i][j]+=c
perm=inp['reflection_generator_permutation']
for i in range(16):
 for j in range(12):assert F[4*perm[i//4]+perm[i%4]][j]==sum((F[i][k].compose(y,x,t)*B[k][j]for k in range(12)),zero)
transformed=[]
for col in range(12):
 C=[[zero for _ in range(12)]for _ in range(12)]
 for row,(i,j)in enumerate(PAIRS):C[i][j]=N[row][col];C[j][i]=-C[i][j]
 CC=[[sum((B[i][k]*C[k][l]*B[j][l]for k in range(12)for l in range(12)if B[i][k]and B[j][l]and C[k][l]),zero)for j in range(12)]for i in range(12)];transformed.append([CC[i][j]for i,j in PAIRS])
T=[[transformed[col][row]for col in range(12)]for row in D['compact_free_rows']];NT=[[c.compose(y,x,t)for c in row]for row in N]
assert all(sum((NT[row][j]*T[j][col]for j in range(12)),zero)==transformed[col][row]for row in range(66)for col in range(12))
assert all(sum((T[i][k].compose(y,x,t)*T[k][j]for k in range(12)),zero)==(one if i==j else zero)for i in range(12)for j in range(12))
fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[PAIRS[i][0]]+fw[PAIRS[i][1]])%6 for i in D['compact_free_rows']]
for row,(i,j)in enumerate(PAIRS):
 for col in range(12):
  for(a,b,c),co in N[row][col].to_dict().items():assert(fw[i]+fw[j]-vc[col]-2*a-4*b-3*c)%6==0
assert(vc[4]-vc[11])%6==0 and(vc[5]-vc[11])%6==1
qc=fmpq_mpoly_ctx.get(('v4','v5','hh','y','t'),ordering='lex')
for q,w in zip(D['quadrics'],[2,0]):assert all((b+4*c+4*d+3*e-w)%6==0 for a,b,c,d,e in fmpq_mpoly(q,qc).monoms())
gw=[0,5,2,1];assert all((gw[perm[i]]+gw[i]-1)%6==0 for i in range(4))
# The projective reflection denominator is a unit on all four seed points.
sc=fmpq_mpoly_ctx.get(('sv','fv'),ordering='lex');sv,fv=sc.gens();seed=[3*fv,1+3*sv,6*fv,-1-9*sv,sv,fv,-(7*sv+1)/2,-fv/2,(7*sv+1)/2,fv,3*fv,sc.constant(1)]
z0=sum((fmpq_mpoly(str(c),ctx).to_dict().get((0,0,0),0)*seed[j]for j,c in enumerate(T[11])),sc.constant(0));assert z0==-8*sv-1
assert fmpq_mat([[-1,fmpq(40,89)],[-8,fmpq(231,89)]]).det()==1
print('PASS_ACTUAL_J_FRAME192_KERNEL792_INVOLUTION144_TORUS_WEIGHTS_SEED_Z_UNIT',time.monotonic()-st,flush=True)
# Strict QQ(h,y,t) replay: the reflection preserves the complete affine plane
# for each cubic root, and both defining quadrics vanish after normalization.
lines=['ring r=(0,hh,y,t),(v4,v5),dp;','option(redSB);','number x=('+D['parameter_x']+');','number den=('+D['auxiliary_denominator']+');']
for name,q in zip(D['auxiliary_coordinates'],D['auxiliary_numerators']):lines.append('poly '+name+'=('+q+')/den;')
lines+=['poly v1=2*hh*((y-2*hh)*v4-t*v5+uu);','poly v3=(y-2*hh)*v4-2*uu;','poly v6=t*v5-uu;','poly v8=hh*uu;','poly v11=1;']
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):lines.append('poly v'+str(j)+'=-('+'+'.join('('+c+')*v'+str(k)for k,c in enumerate(row)if k!=j and c!='0')+')/('+row[j]+');')
lines+=['ideal I='+','.join(D['quadrics'])+';','if(size(I)!=2){print("ERROR_INPUT_SIZE");quit;}','ideal G=std(I);','if(vdim(G)!=4){print("ERROR_QUOTIENT_DIM");quit;}']
for j,row in enumerate(T):lines.append('poly w'+str(j)+'='+'+'.join('('+str(c)+')*v'+str(k)for k,c in enumerate(row)if c)+';')
lines+=['if(w4!=hh*v4+t*v5){print("ERROR_S_RAW");quit;}','if(w5!=-v0/2-v7){print("ERROR_F_RAW");quit;}','number hp=1/hh;number xp=y;number yp=x;number tp=t;']
def target(q):return re.sub(r'\b(hh|x|y|t)\b',lambda m:{'hh':'hp','x':'xp','y':'yp','t':'tp'}[m.group()],q)
lc=fmpq_mpoly_ctx.get(('hh','v4','v5','x','y','t'),ordering='lex');pc=fmpq_mpoly_ctx.get(('hh','x','y','t'),ordering='lex');lines.append('number denp='+target(D['auxiliary_denominator'])+';')
for name,q in zip(['up','gp','jp'],D['auxiliary_numerators']):
 co={m:{}for m in [(1,0),(0,1),(0,0)]}
 for m,c in fmpq_mpoly(q,lc).to_dict().items():assert m[1:3]in co;co[m[1:3]][(m[0],)+m[3:]]=c
 parts=['('+target(str(pc.from_dict(co[m])))+')*'+alias for m,alias in [((1,0),'w4'),((0,1),'w5'),((0,0),'w11')]];lines.append('poly '+name+'=('+'+'.join(parts)+')/denp;')
lines+=['poly z4=w4;poly z5=w5;poly z7=gp;poly z9=jp;poly z11=w11;','poly z1=2*hp*((yp-2*hp)*z4-tp*z5+up);','poly z3=(yp-2*hp)*z4-2*up;poly z6=tp*z5-up;poly z8=hp*up;']
for j,row in zip(D['linear_solved_coordinates'],D['linear_rows']):lines.append('poly z'+str(j)+'=-('+'+'.join('('+target(c)+')*z'+str(k)for k,c in enumerate(row)if k!=j and c!='0')+')/('+target(row[j])+');')
lines+=['int bad=0;poly remp;']
for j in range(12):lines.append('if(w'+str(j)+'!=z'+str(j)+'){bad++;print("ERROR_PLANE_'+str(j)+'");}')
lines.append('if(bad==0){print("PASS_ALL12_REFLECTION_PLANE_IDENTITIES");}')
tc=fmpq_mpoly_ctx.get(('hh','y','t'),ordering='lex')
for j,q in enumerate(D['quadrics']):
 co={}
 for m,c in fmpq_mpoly(q,qc).to_dict().items():co.setdefault(m[:2],{})[m[2:]]=c
 terms=['('+target(str(tc.from_dict(dic)))+')*w4^'+str(a)+'*w5^'+str(b)+'*w11^'+str(2-a-b)for(a,b),dic in co.items()];lines+=['poly H'+str(j)+'='+'+'.join(terms)+';','remp=reduce(H'+str(j)+',G);','if(remp!=0){bad++;print("ERROR_QUAD_'+str(j)+'");}else{print("PASS_REFLECTION_QUAD_'+str(j)+'");}']
lines+=['if(bad==0){print("PASS_REFLECTION_COMPLETE");}','quit;'];work=ROOT/'work'/SLUG;work.mkdir(parents=True,exist_ok=True);source=work/'replay.sing';source.write_text('\n'.join(lines)+'\n')
singular=os.environ.get('AS4_SINGULAR')or shutil.which('Singular')or'/workspace/as4-cas/root/usr/bin/Singular';assert Path(singular).is_file();env=os.environ.copy();lib=Path(singular).resolve().parent.parent/'lib/x86_64-linux-gnu'
if lib.exists():env['LD_LIBRARY_PATH']=str(lib)+(':'+env['LD_LIBRARY_PATH']if env.get('LD_LIBRARY_PATH')else'');env['SINGULAR_PROCS_DIR']=str(lib/'singular/MOD')
run=subprocess.run([singular,'-q',str(source)],cwd=ROOT,env=env,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=120);(work/'replay.txt').write_text(run.stdout);assert run.returncode==0 and '?'not in run.stdout and not re.search(r'error|undefined|not defined',run.stdout,re.I),run.stdout
assert all(marker in run.stdout for marker in ['PASS_ALL12_REFLECTION_PLANE_IDENTITIES','PASS_REFLECTION_QUAD_0','PASS_REFLECTION_QUAD_1','PASS_REFLECTION_COMPLETE'])
report={'status':'PASS_CONSTRUCTED_GENERIC_FIRST_I_COMPLETE_DIHEDRAL_ISOMORPHISM_CRITERION','input_sha256':hashlib.sha256(ip.read_bytes()).hexdigest(),'scope':inp['scope'],'proof_status':'proof_written','audit_status':'pending','novelty_status':'search_performed_priority_unconfirmed','actual_tensor_frame_components':192,'global_kernel_congruence_identities':792,'global_involution_identities':144,'all_mu6_kernel_and_quadric_weights':True,'reflection_all12_plane_identities':True,'reflection_both_original_defining_quadrics':True,'seed_reflection_Z_norm':1,'dihedral_order':12,'complete_invariant':inp['complete_invariant'],'generic_graded_Aut':'Gm','limitations':['Constructed geometric-generic family only; ambient exhaustion and allclosedAS not asserted.','GlobalAS4classification, independentaudit, novelty remainopen.'],'strict_Singular_source_sha256':hashlib.sha256(source.read_bytes()).hexdigest(),'strict_Singular_stdout_sha256':hashlib.sha256(run.stdout.encode()).hexdigest(),'seconds':time.monotonic()-st};(ROOT/'certificates'/(SLUG+'_certificate.json')).write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n');print(report['status'],time.monotonic()-st,flush=True)
