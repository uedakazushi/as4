from pathlib import Path
s=Path('work/3808_x2_direct_P_L_v11_QQ_identity.py').read_text();s=s[:s.index("sources=[q*vj for q in pfs")];exec(compile(s,'x2_source_original_Pf','exec'))
from exact_polynomial_span_blocks import modular_members_by_blocks
Qd=json.loads(Path('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json').read_text());src=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));qq=[convert(fmpq_mpoly(q,src).compose(*v,qc.constant(2),qc.constant(0),qc.constant(0)))for q in Qd['known_six_quadrics']+[r['quadric']for r in Qd['records']]+[Qd['reflected_quadric']]]
pfs=[q.subs(vv[11],0)for q in pfs];qq=[q.subs(vv[11],0)for q in qq];P=P.subs(vv[11],0);sources3=[q*vj for q in qq for vj in vv[:11]];targets3=[P];m3,r3=modular_members_by_blocks(sources3,targets3);print('BOUNDARY_P_DEGREE3_MEMBERS',m3,flush=True)
if m3:
 cert=certify_polynomial_span_blocks(sources3,targets3,max_primes=24);Path('work/3811_boundary_P_QQ_certificate.json').write_text(json.dumps(cert,indent=2)+'\n');print('PASS_BOUNDARY_P_IN_QQ_Q_TIMES_V',flush=True)
else:
 mons2=[vv[i]*vv[j]for i in range(11)for j in range(i,11)];sources4=[q*m for q in qq for m in mons2]+pfs;targets4=[P*vj for vj in vv[:11]];m4,r4=modular_members_by_blocks(sources4,targets4);Path('work/3809_boundary_degree4_GF_members.json').write_text(json.dumps({'members':m4,'reports':r4},indent=2)+'\n');print('BOUNDARY_P_TIMES_V_DEGREE4_MEMBERS',m4,flush=True)
 if len(m4)==11:
  cert=certify_polynomial_span_blocks(sources4,targets4,max_primes=24);Path('work/3811_boundary_P_V_QQ_certificate.json').write_text(json.dumps(cert,indent=2)+'\n');print('PASS_BOUNDARY_ALL11_P_V_IN_QQ_Q_V2_AND_PF',flush=True)
