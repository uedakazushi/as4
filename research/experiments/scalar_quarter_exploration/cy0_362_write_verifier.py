from pathlib import Path
import json
slug='scalar_quarter_one_point_mixed_axis_net_exceptional_model_excluded'
r=json.load(open('work/361_D1_sq_Kz_full.json'));r['name']='D1_sq_Kz';r['pf']=json.load(open('work/361_D1_sq_Kz_pf.json'));w=json.load(open('work/362_Kz_membership.json'));Path('research_inputs/'+slug+'_witness.json').write_text(json.dumps(dict(families=[r],membership=w),indent=2)+'\n')
src=Path('code/verify_scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded.py').read_text();head=src[:src.index('def BC(')].replace('scalar_quarter_one_point_curvilinear_net_transverse_bc_excluded',slug)
modelsrc='''models={'D1_sq_Kz':([a*a,a*(c+d),c*c,d*d,b*(c+d)+a*d],7,1,32-32*s.I)};pf_counts={};checked=[]
'''
body=src[src.index("for rec in proof['families']:"):src.index(" for ident in [j for j in proof['identities']",src.index("for rec in proof['families']:"))];body=body[:body.index(" if 'pf'not in rec:")]+body[body.index(" pfrec=rec['pf'];"):]
body+=''' targets=[rr.from_expr(s.sympify(e))for e in proof['membership']['targets']];actual=[rr.zero for _ in targets]
 for j,k,e in proof['membership']['witness']:actual[k]+=P[j]*rr.from_expr(s.sympify(e))
 assert actual==targets and len(targets)==5
 u0,u1,u2,u3,u4,u5,u6=vv
 expected=[u6**3*(u3-u4),u6**2*((u3-u4)*u5+2*u4*u6),u6**2*(u0*u6+u1*u5-u2*u4-u4*u4),2*u0*u1*u6*u6+2*u1*u1*u5*u6-2*u1*u2*u4*u6-2*u1*u4*u4*u6+u3**4-u4**4,3*u0*u1*u6*u6+3*u1*u1*u5*u6-3*u1*u2*u4*u6-3*u1*u4*u4*u6+2*u3**3*u4-2*u4**4]
 assert targets==[rr.from_expr(s.expand(e))for e in expected]
 assert s.expand(expected[3].subs(u6,0))==u3**4-u4**4 and s.expand(expected[4].subs(u6,0)-2*u4*(u3**3-u4**3))==0
 assert all(s.expand(h.subs({u6:0,u3:u4},simultaneous=True))==0 for h in hs)
 p,q,h,A,Cc,R,X=s.symbols('p q h A Cc R X');sub={u6:1,u3:0,u4:0,u1:p,u2:q,u5:h,u0:-p*h};Cb=C.subs(sub,simultaneous=True).applyfunc(s.expand);Hb=[s.expand(e.subs(sub,simultaneous=True))for e in hs]
 assert all(s.expand(e.subs({p:0,q:0}))==0 for e in Hb)
 assert s.Poly(Hb[3],p,q,h).monoms()==[(1,0,0)] and s.Poly(Hb[5],p,q,h).monoms()==[(0,1,0)]
 assert all(s.expand(e.as_expr().subs(sub,simultaneous=True))==0 for e in P)
 # Stabilizer action on the top, not merely on a parameter sample.
 B=Z*phaseinv;rows=list(B.T.rref()[1]);left=B[rows,:].inv();T=s.Matrix([[A,R,0,0],[0,A,0,0],[0,X,Cc,0],[0,-X,0,Cc]]);assert T.det()==A*A*Cc*Cc;QB=s.kronecker_product(T,T)*B;G=left*QB[rows,:];assert(B*G-QB).applyfunc(s.expand)==s.zeros(16,11)
 Ct=(G*Cb*G.T).applyfunc(s.expand);xi=[s.expand(Ct[j,k])for j,k in pfrec['real_coordinate_indices']];scale=A*Cc**3;pn=A*A*p/Cc**2;qn=A*(Cc*q+2*X*p)/Cc**2;hn=h+R/A;Cn=Cb.subs({p:pn,q:qn,h:hn},simultaneous=True)
 assert(Ct-scale*Cn).applyfunc(s.cancel)==s.zeros(11)
 # q,h are removed when p!=0; a square root sets p to one.
 assert s.cancel(qn.subs(X,-Cc*q/(2*p)))==0 and s.cancel(hn.subs(R,-A*h))==0
 # When p=0,q!=0 the diagonal ratio normalizes q, and the same h shear applies.
 assert s.cancel(qn.subs({p:0,A:Cc/q},simultaneous=True))==1
 from verify_x_full22 import exact_hilbert_from_coefficients
 def hilb(F,last):
  dom=s.QQ_I;cols=list(DomainMatrix.from_Matrix(F).convert_to(dom).rref()[1]);assert len(cols)==6;RR=F[:,cols];rels=[[(j//4,j%4,dom.from_sympy(RR[j,k]))for j in range(16)if RR[j,k]]for k in range(6)];return exact_hilbert_from_coefficients(rels,dom,last)[0]
 Fb=(B*Cb).applyfunc(s.expand)
 assert hilb(Fb.subs({p:0,q:1,h:0}),3)==[1,4,10,21]
 assert hilb(Fb.subs({p:1,q:0,h:0}),5)==[1,4,10,20,35,62]
 print('FIVE_IDENTITIES_TOP_ACTION_AND_TWO_HILBERT_OBSTRUCTIONS_PASS')
report={'status':'PASS','claim_status':'proof_written; independent audit pending; novelty unsearched','scope':'Scalar Nakayama +/-i,c1,exact symmetric projection U=<a²,a(c+d),c²,d²,b(c+d)+ad>.','full_kernel_count':1,'pfaffian_count':142,'membership_identity_count':5,'quartic_membership_terms':31,'orbit_reduction':'Every rank-six,H!=0 candidate reduces to (p,q,h)=(0,1,0) or(1,0,0).','hilbert_obstructions':{'p_zero':[1,4,10,21],'p_nonzero':[1,4,10,20,35,62]},'conclusion':'All candidate tensors for this exact U are excluded.','limitations':['Other D1 square-flag boundary models and square-free flags remain.','Independent audit,novelty and global classification remain incomplete.']}
(ROOT/'certificates'/f'{SLUG}_certificate.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\\n');print('PASS: the exceptional mixed-axis one-point model is excluded')
'''
Path('code/verify_'+slug+'.py').write_text(head+modelsrc+body)
