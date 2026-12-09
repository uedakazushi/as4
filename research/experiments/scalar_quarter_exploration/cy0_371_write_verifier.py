from pathlib import Path
import json
slug='scalar_quarter_one_point_mixed_axis_net_direction_squarefree_flags_excluded'
initial=['A','B','C','D','E','F','G','H','I','J','K'];boundary=['Bkm1','N0','N1','P','Q','Jkm1','Kkm1','Bk1','Gk0','AF1','AF2','DF','DT','ET1','ET-1','AF2k0','DT0','DTk1','Gcurve','AF2k0rhalf'];fams=[]
for name in initial+boundary:
 f=Path('work/371_D1_dir_'+name+('_normalized_full.json'if name in initial+['AF1','DF']else'_full.json'));r=json.loads(f.read_text());r['name']='D1_dir_'+name;fams.append(r)
assert len(fams)==31
Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps({'families':fams},indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_double_axis_net_transverse_bd_excluded.py').read_text();head=src[:src.index('modeldata=[]')].replace('scalar_quarter_one_point_double_axis_net_transverse_bd_excluded',slug);ex=Path('code/verify_scalar_quarter_one_point_mixed_axis_net_generic_square_flags_excluded.py').read_text();head+=ex[ex.index('from verify_scalar_large_commutators import INDEX,WORDS'):ex.index('def L(')]
modelsrc='''p0,q0,r0,h0=s.symbols('p0 q0 r0 h0')
def V(k,t,u,v,x,y):return[a*b,a*(c+k*d),c*c+t*a*a+u*a*d,d*d+v*a*a,b*(c+d)+x*a*a+y*a*d]
modeldata=[]
def add(name,p):modeldata.append(('D1_dir_'+name,V(*p)))
add('A',(k,p0,1,q0,r0,1));add('B',(k,p0,1,q0,1,0));add('C',(k,p0,1,q0,0,0));add('D',(k,1,0,p0,q0,1));add('E',(k,1,0,p0,1,0));add('F',(k,1,0,p0,0,0));add('G',(k,0,0,1,p0,1));add('H',(k,0,0,1,1,0));add('I',(k,0,0,1,0,0));add('J',(k,0,0,0,1,1));add('K',(k,0,0,0,1,0))
add('Bkm1',(-1,p0,1,q0,1,0));add('N0',(-1,p0,0,p0+1,0,0));add('N1',(-1,p0,0,p0+1,0,1));add('P',(-1,1,0,1,p0,1));add('Q',(-1,1,0,1,1,0));add('Jkm1',(-1,0,0,0,1,1));add('Kkm1',(-1,0,0,0,1,0));add('Bk1',(1,p0,1,q0,1,0));add('Gk0',(0,0,0,1,p0,1))
add('AF1',(k,p0,1,q0,p0-k*k*q0,1));add('AF2',(k,(1-k*k)*r0*r0+q0+r0,1,q0,r0,1));add('DF',(k,1,0,1+(k*k-1)*q0*q0,q0,1))
modeldata.append(('D1_dir_DT',[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+q0*a*a+a*d]))
for e in [1,-1]:modeldata.append(('D1_dir_ET'+str(e),[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+e*a*a,b*(c+d)+a*a]))
add('AF2k0',(0,r0*r0+q0+r0,1,q0,r0,1));modeldata.append(('D1_dir_DT0',[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+a*d]));add('DTk1',(1,1,0,1,p0,1));modeldata.append(('D1_dir_Gcurve',[a*b,a*((h0*h0-1)*c+(h0*h0+1)*d),c*c,d*d+a*a,2*h0*b*(c+d)+(h0*h0-1)*a*a+2*h0*a*d]));add('AF2k0rhalf',(0,q0-s.Rational(1,4),1,q0,-s.Rational(1,2),1))
'''
meta={r['name']:(len(r['N']),r['kernel_determinant'],r['real_constraint_determinant'])for r in fams};modelsrc+='metadata='+repr(meta)+'''\nmodels={name:(U,metadata[name][0],s.sympify(metadata[name][1]),s.sympify(metadata[name][2]))for name,U in modeldata}
assert len(proof['families'])==31
hzero=[];checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index('assert len(hzero)==26')].replace('pars=[t,x];checked','pars=[k,p0,q0,r0,h0];checked').replace('minor(M,rec,pars,mdet,n)','constraint_minor(M,rec,pars,mdet,n)').replace('for val,(j,k)in zip(N.T*s.Matrix(z),ij):T[j,k]=val;T[k,j]=-val','for val,(j,l)in zip(N.T*s.Matrix(z),ij):T[j,l]=val;T[l,j]=-val');body+="assert len(hzero)==31 and set(checked)==set(models)\n"
trans=Path('work/cy0_371_transform.py').read_text();trans=trans[trans.index('a,b,c,d=Y;'):];cover=Path('work/cy0_371_kminus1_cover.py').read_text();cover=cover[cover.index("X=s.Symbol"):];body+=trans+cover+'''
p0,q0,r0,h0=s.symbols('p0 q0 r0 h0')
T=p0-k*k*q0;FA=T-r0;FB=(k*k-1)*r0*r0+p0-q0-r0;JA=T*T+q0
assert s.expand(FB.subs(p0,k*k*q0+r0)-(k*k-1)*(q0+r0*r0))==0
assert s.expand(FB.subs(p0,(1-k*k)*r0*r0+q0+r0))==0
assert s.expand(JA.subs(p0,(1-k*k)*r0*r0+q0+r0).subs(q0,-r0*r0))==0
TD=1-k*k*p0;FD=p0+(1-k*k)*q0*q0-1
assert s.expand(k*k*FD+TD-(1-k*k)*(1+k*k*q0*q0))==0
assert s.expand(TD.subs(p0,1+(k*k-1)*q0*q0)-(1-k*k)*(1+k*k*q0*q0))==0
# Rational parametrization covers the G boundary (k²-1)p²=1.
f=(k*k-1)*p0*p0-1;hh=(k+1)*p0
assert s.expand(hh*hh-1-2*hh*p0-f)==0
assert s.expand((hh*hh+1)-k*(hh*hh-1)+(k+1)*f)==0
kk=(h0*h0+1)/(h0*h0-1);pp=(h0*h0-1)/(2*h0)
assert s.cancel((kk*kk-1)*pp*pp-1)==0
GG=[a*b,a*((h0*h0-1)*c+(h0*h0+1)*d),c*c,d*d+a*a,2*h0*b*(c+d)+(h0*h0-1)*a*a+2*h0*a*d]
PP=s.Matrix.hstack(*map(tensor_quad,GG));QQ=s.Matrix.hstack(*map(tensor_quad,V(kk,0,0,1,pp,1)));assert(PP-QQ*s.diag(1,h0*h0-1,1,1,2*h0)).applyfunc(s.cancel)==s.zeros(16,5)
# At h²+1=0, an explicit extra base point contradicts one-support admissibility.
for poly in GG:
 val=s.cancel(poly.subs({a:1,b:0,c:0,d:-pp},simultaneous=True));num=s.fraction(val)[0];assert s.rem(num,h0*h0+1,h0)==0
# The remaining denominator-free rescalings used in DT/ET preserve quadratic spaces.
for yv in [q0,0]:
 sc=[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+q0*a*a+a*d]if yv==q0 else[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+a*a,b*(c+d)+a*d]
 vv=V(k,1,0,1/(k*k),q0 if yv==q0 else 0,1)
 assert(s.Matrix.hstack(*map(tensor_quad,sc))-s.Matrix.hstack(*map(tensor_quad,vv))*s.diag(1,1,1,k*k,1)).applyfunc(s.cancel)==s.zeros(16,5)
for ev in [1,-1]:
 sc=[a*b,a*(c+k*d),c*c+a*a,k*k*d*d+ev*a*a,b*(c+d)+a*a];vv=V(k,1,0,ev/(k*k),1,0);assert(s.Matrix.hstack(*map(tensor_quad,sc))-s.Matrix.hstack(*map(tensor_quad,vv))*s.diag(1,1,1,k*k,1)).applyfunc(s.cancel)==s.zeros(16,5)
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,finite one-point support,D1 plane net,square-free direction family U cap aV=<ab,a(c+kd)>;the d-axis is included by c,d exchange.','normal_model_count':11,'full_kernel_chart_count':31,'all_H_zero_count':31,'conclusion':'All direction parameters,all graph coefficients and every admissible boundary are excluded.','boundary_cover':['k=-1:seven full normal forms plus global C','k=1:B full kernel,A_F1,D_T and E planeD0','A two hypersurfaces and k0 half-value boundary','D two hypersurfaces,q0 and k1 intersections','E two reciprocal curves','G hyperbola parametrization and k0 inadmissible points'],'limitations':['Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: every square-free direction flag of the mixed-axis net is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body)
