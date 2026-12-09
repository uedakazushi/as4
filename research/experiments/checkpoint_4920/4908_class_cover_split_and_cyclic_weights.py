from pathlib import Path
import runpy,json,itertools
D=runpy.run_path('work/4906_resonant_reflection_class_cover.py');globals().update({k:v for k,v in D.items()if not k.startswith('__')});Z=K.zero
pairs=list(itertools.combinations(range(12),2));fw=[5,1,0,3,2,4,5,2,1,1,0,3];vc=[(fw[pairs[i][0]]+fw[pairs[i][1]])%6 for i in family['compact_free_rows']]
for row,(i,j) in zip(family['global_kernel_numerator'],pairs):
 for col,text in enumerate(row):
  for(a,b,t),co in fmpq_mpoly(text,pc).to_dict().items():assert (fw[i]+fw[j]-vc[col]-2*a-4*b-3*t)%6==0
assert(vc[4]-vc[11])%6==0 and(vc[5]-vc[11])%6==1
# Weight is expressed as the exponent of zeta, for h -> zeta^2*h.
def base_weight(v):
 if not v:return None
 den={int(e[0])%3 for e in v.den.monoms()};num={int(e[0])%3 for q in [v.real,v.imag]for e in q.monoms()};assert len(den)==len(num)==1,('NOT_HOMOGENEOUS',str(v))
 return 2*(next(iter(num))-next(iter(den)))%3
splits=[]
for rec in models['models']:
 Et=IteratedQuadraticAlgebra(K,decode(rec['monic_s_quadratic_discriminant'],K));F=IteratedQuadraticAlgebra(Et,decode(rec['f_square_in_full_rank2_s_algebra'],Et));V=[decode(q,F)for q in rec['V']]
 for q in [Et.square.a,Et.square.b]:assert base_weight(q)in [None,0]
 for j,v in enumerate(V):
  for fp,q in enumerate([v.a,v.b]):
   for zp,p in enumerate([q.a,q.b]):
    for rp,leaf in enumerate([p.a,p.b]):
     w=base_weight(leaf)
     if w is not None:assert(w+2*fp-2*(vc[j]-vc[11]))%3==0,('BAD_ACTUAL_CYCLIC_V_WEIGHT',rec['root_index'],j,fp,zp,rp)
 if rec['root_index']<2:
  j=rec['root_index'];H=[h,alpha*h][j];rj=[r,-r][j];s0=lambda H,R:4*H**3/((64+44*R)*H**6+4*H**3+20*R-28);s=s0(H,rj);A,B,C=coefficients(H,y);z0=2*A*s+B;assert z0 and z0*z0==Et.square and not(A*s*s+B*s+C)
  w=F.square;assert not(w.a+w.b*z0) and full_norm(w.a-w.b*z0)
  new_s=decode(records[j]['new_s'],Et);target=s0(1/H,-rj);assert new_s.a+new_s.b*z0==target
  splits.append({'root_index':j,'quadratic_etale_algebra_split_over_k_h':True,'discriminant_square_root':encode(z0),'f_zero_s':encode(s),'other_s':encode(-B/A-s),'reflection_sends_f_zero_point_to_other_marked_branch':True,'other_s_f_square_unit':True})
print('PASS_ALL_ACTUAL_CYCLIC_WEIGHTS_AND_FIRST_TWO_SPLIT_CLASS_COVERS',flush=True)
Path('work/4908_class_cover_split_and_cyclic_weights_verified.json').write_text(json.dumps({'status':'PASS_FIRST_TWO_RATIONAL_CLASS_COMPONENTS_AND_ACTUAL_MU3_WEIGHTS','splits':splits,'global_kernel_all_mu6_monomial_weights':True,'all_original_normalized_V_actual_mu3_weights_verified':True,'z_discriminant_fixed_by_mu3':True,'h_cyclic_action':'h->zeta^2*h','s_fixed_by_mu3':True,'f_cyclic_action':'f->zeta^2*f','invariant_of_each_swapped_rational_pair':'u=h^3'},indent=2)+'\n')
