from pathlib import Path
import json,sympy as s
from itertools import combinations
slug='scalar_quarter_one_point_cubic_net_squarefree_flags_excluded'
paths=[]
for num in [388,391,392,393]:paths.extend(sorted(Path('work').glob(str(num)+'*_full.json')))
paths=[f for f in paths if not any(t in f.name for t in ['bfull_L0','bB_p0q1_hr1'])];assert len(paths)==35,len(paths)
records=[]
for f in paths:
 rec=json.loads(f.read_text());N=s.Matrix(json.loads(f.with_name(f.name.replace('_full.json','_raw.json')).read_text())['N']);free=[j for j in range(55)if j not in rec['real_constraint_cols']];NN=(N[:,free].inv(method='DM')*N).applyfunc(s.cancel);den=s.factor(s.lcm_list([s.denom(v)for v in NN]));NN=(den*NN).applyfunc(s.cancel).applyfunc(s.expand);n=NN.rows;A=s.zeros(11);co=s.symbols('z0:'+str(n))
 for val,(j,l)in zip(NN.T*s.Matrix(co),combinations(range(11),2)):A[j,l]=val;A[l,j]=-val
 D=s.diag(*([1]*5+[-s.I]*6));rec.update(name=f.stem.removesuffix('_full'),N=[[str(v)for v in row]for row in NN.tolist()],kernel_pivot=free,kernel_determinant=str(s.factor(NN[:,free].det())),C=[[str(v)for v in row]for row in(D*A*D).applyfunc(s.expand).tolist()]);records.append(rec);print('IMPROVED',rec['name'],n,den,flush=True)
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':records},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_ramified_net_squarefree_flags_excluded.py').read_text();header=src[:src.index('p,q,r,k,t,u,v,w,x,y,L,A0=')].replace('scalar_quarter_one_point_ramified_net_squarefree_flags_excluded',slug)
body='''
p,q,r,k,h,t,u,v,w,x,y,L,A0=s.symbols('p q r k h t u v w x y L A0');pars=[p,q,r,k,h,t,u,v,w,x,y];P=[c*d,b*c+d*d,b*d+c*c]
ij=list(combinations(range(11),2));perm=[INDEX[(word[::-1])[1:]+(word[::-1])[:1]]for word in WORDS];phaseinv=[s.Integer(1)]*5+[s.I]*6;colphase=s.diag(*[phaseinv[j]*phaseinv[l]for j,l in ij]);D=s.diag(*([1]*5+[-s.I]*6))
flags={'b':([c-k*b,d-h*b],b,[k*h,k+h*h,h+k*k],[1,k,h]),'c':([b,d-k*c],c,[k,k*k,1],[0,1,k]),'cd':([c,d],b,[0,0,0],[1,0,0])}
def F(flag,T,B):
 W,comp,alpha,delta=flags[flag];return[a*W[0],a*W[1]]+[s.expand(f+tv*a*a+bv*a*comp)for f,tv,bv in zip(P,T,B)]
alpha=flags['b'][2];ac=flags['c'][2];models={}
for name,flag in [('bchart','b'),('cchart','c')]:
 aa=flags[flag][2]
 for tag,T,B in [('full',[t,v,x],[u,w,y]),('A',aa,[p,q,r]),('B',[p,q,r],[0,0,0])]:models['388_R1_free_'+name+'_'+tag]=F(flag,T,B)
models['388_R1_free_cd']=F('cd',[t,v,x],[u,w,y])
def add(num,name,U):models[str(num)+'_R1_'+name]=U
for tag,ch in [('A_g0',{q:k*k*r}),('A_f0',{q:k*p})]:add(391,'c_'+tag,[s.expand(f.subs(ch,simultaneous=True))for f in F('c',ac,[p,q,r])])
for tag,ch in [('B_f0',{p:k*r}),('B_g0',{q:k*k*r})]:add(391,'c_'+tag,[s.expand(f.subs(ch,simultaneous=True))for f in F('c',[p,q,r],[0,0,0])])
add(391,'bA_L1',F('b',alpha,[k*h*p,(k+h*h)*p,r]));add(391,'bA_L2',F('b',alpha,[p,(k+h*h)*q,(h+k*k)*q]));add(391,'bA_V0q0',[s.expand(f.subs(k,-h*h))for f in F('b',alpha,[p,0,r])]);add(391,'bA_exception',[s.expand(f.subs({k:-1,h:-1},simultaneous=True))for f in F('b',alpha,[p,q,r])])
add(391,'bB_p0q1',F('b',[0,1,r],[0,0,0]));add(391,'bB_p0q0r1',F('b',[0,0,1],[0,0,0]));add(391,'bB_L3',F('b',[k*h*p,q,(h+k*k)*p],[0,0,0]))
add(391,'cd_A',F('cd',[0,0,p],[1,q,r]));add(391,'cd_B',F('cd',[1,q,r],[0,0,p]));add(391,'cd_C',F('cd',[0,v,x],[0,w,y]));add(391,'cd_D',F('cd',[t,v,x],[0,0,0]))
add(392,'cB_k0p0',[f.subs(k,0)for f in F('c',[0,q,r],[0,0,0])]);add(392,'bA_L1_k0',[s.expand(f.subs(k,0))for f in F('b',alpha,[0,h*h*p,r])]);add(392,'bA_V0_extra',[s.expand(f.subs(k,-h*h))for f in F('b',alpha,[p,0,-h*p])])
for name,B in [('q0',[p,0,r]),('r0',[p,q,0])]:add(392,'bA_exception_'+name,[s.expand(f.subs({k:-1,h:-1},simultaneous=True))for f in F('b',alpha,B)])
add(392,'bB_p0q1_rk',F('b',[0,1,k],[0,0,0]));add(392,'bB_p0q1_k0',[s.expand(f.subs(k,0))for f in F('b',[0,1,r],[0,0,0])]);add(392,'bB_p0q0r1_k0',[s.expand(f.subs(k,0))for f in F('b',[0,0,1],[0,0,0])]);add(392,'bB_p0q0r1_V0',[s.expand(f.subs(k,-h*h))for f in F('b',[0,0,1],[0,0,0])]);add(392,'cd_D_t0',F('cd',[0,p,1],[0,0,0]));add(392,'cd_D_vx0',F('cd',[1,0,0],[0,0,0]))
add(393,'bB_hk1',[a*(c-k*b),a*(k*d-b),c*d,b*c+d*d+a*a,b*d+c*c+k*a*a]);add(393,'bB_k0r0',[a*c,a*(d-h*b),c*d,b*c+d*d+a*a,b*d+c*c])
'''
metadata={rec['name']:(len(rec['N']),rec['real_constraint_determinant'])for rec in records};body+='metadata='+repr(metadata)+'\n'
loop=src[src.index("proof=json.loads"):src.index('# Universal point-line equations')];loop=loop.replace("==39","==35");body+=loop
body+='''
# Universal point-line translation and scaling, now for both R1 flag families and cd.
zz=s.Symbol('zz');T=s.Matrix([t,v,x]);B=s.Matrix([u,w,y])
for name,(W,comp,aa,delta)in flags.items():
 U=F(name,T,B);alpha0=s.Matrix(aa);point={a:1,b:delta[0]*zz,c:delta[1]*zz,d:delta[2]*zz};assert all(s.expand(f.subs(point,simultaneous=True)-g)==0 for f,g in zip(U[2:],list(alpha0*zz**2+B*zz+T)))
 assert space(U,F(name,T+L*B+L*L*alpha0,B+2*L*alpha0),{b:b+delta[0]*L*a,c:c+delta[1]*L*a,d:d+delta[2]*L*a})==1
 space(U,F(name,A0*A0*T,A0*B),{a:A0*a});print('POINT_LINE_ACTIONS',name,flush=True)
# The only additional generic b-chart factor is avoidable by three exact translates.
alpha0=s.Matrix(flags['b'][2]);det0=s.expand(s.Matrix.hstack(alpha0,B,T).det());linear=h*t-k*v+x;assert s.expand(s.sympify(metadata['388_R1_free_bchart_full'][1])+linear*det0**2/32768)==0
TT=T+L*B+L*L*alpha0;BB=B+2*L*alpha0;assert s.expand(s.Matrix.hstack(alpha0,BB,TT).det()-det0)==0
ll=s.expand(h*TT[0]-k*TT[1]+TT[2]);assert s.expand(ll.subs(L,1)+ll.subs(L,-1)-2*ll.subs(L,0)-2*h)==0
alpha0=s.Matrix(flags['c'][2]);det0=s.expand(s.Matrix.hstack(alpha0,B,T).det());assert s.expand(s.sympify(metadata['388_R1_free_cchart_full'][1])+det0**2/16384)==0
# Exchange c,d: flag parameters k,h and the second/third quadrics exchange exactly.
for flag in ['b','cd']:
 target=F(flag,[t,x,v],[u,y,w]);target=[f.subs({k:h,h:k},simultaneous=True)for f in target]if flag=='b'else target
 assert space(F(flag,T,B),target,{c:d,d:c})==1
# Exact cubic rotation, reduced in Q[zz]/(zz²+zz+1), for the exceptional V=W=0 flag orbit.
def red(e):return s.rem(s.expand(e),zz*zz+zz+1,zz)
source=s.Matrix.hstack(*[tensor_quad(s.expand(f.subs({c:zz*c,d:zz*zz*d},simultaneous=True)))for f in F('b',T,B)]);target=F('b',[t,zz*zz*v,zz*x],[u,zz*zz*w,zz*y]);target=[f.subs({k:zz*zz*k,h:zz*h},simultaneous=True)for f in target];Q=s.Matrix.hstack(*map(tensor_quad,target));assert(source-Q*s.diag(zz,zz*zz,1,zz,zz*zz)).applyfunc(red)==s.zeros(16,5)
# Algebraic boundary identities used in the cover proof.
V0=k+h*h;W0=h+k*k;a1=k*h;pv,qv,rv=s.symbols('pv qv rv');cross=s.Matrix([a1,V0,W0]).cross(s.Matrix([pv,qv,rv]));L1=V0*pv-a1*qv;L2=W0*qv-V0*rv;L3=W0*pv-a1*rv
assert cross==s.Matrix([-L2,L3,-L1]);assert s.expand((V0*L3-W0*L1-a1*L2))==0
J=(1+h**3)*p+h*h*r;assert s.expand(L3.subs({k:-h*h,pv:p,rv:r},simultaneous=True)-h*J)==0;assert s.expand(J.subs(r,-h*p)-p)==0
assert s.expand((k+h*h).subs(k,-h*h))==0 and s.factor((h+k*k).subs(k,-h*h))==h*(h**3+1)
# cd-rank-two boundary normalizations; b-translation eliminates t when u nonzero.
assert space(F('cd',[t,0,x],[u,w,y]),F('cd',[0,-t*w/u,x-t*y/u],[u,w,y]),{b:b-t*a/u})==1
for dep in ['scalar_quarter_one_point_remaining_net_stabilizers','scalar_quarter_one_point_cubic_net_square_flags_excluded','scalar_quarter_one_point_ramified_net_squarefree_flags_excluded']:assert json.loads((ROOT/'certificates'/f'{dep}_certificate.json').read_text())['status']=='PASS'
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,R1=<cd,bc+d²,bd+c²>,every square-free flag and all admissible lift coefficients.','full_kernel_charts':35,'all_H_zero_count':35,'flag_cover':['W=<c-kb,d-hb>,all k,h; k=h=0 is cd','W=<b,d-kc>,all k; remaining axis by exchange'],'conclusion':'Every square-free R1 lift is excluded, including all flags and all boundary parameters.','limitations':['All-plane restriction dimensions4,5, independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: all R1 square-free flags excluded')
'''
Path('code/verify_'+slug+'.py').write_text(header+body)

# Determinant verification uses the division-free subset expansion recorded in the final verifier.
