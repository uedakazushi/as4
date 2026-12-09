"""Original necessary quadratic source on the now-proved ThreeL kernel: finite only."""
import itertools,json,time
from flint import fmpq,fmpq_mpoly,fmpq_mpoly_ctx,nmod_mpoly,nmod_mpoly_ctx,nmod_mat
from first_I_reflected_regular_points import ROOT,archive

def run(rv=2,sv=4,yv=2):
 st=time.monotonic();p=1009;d=json.load(open(ROOT/f'work/plus_i_after_threeL_recognition_r{rv}_s{sv}.json'));src=archive('certificates/first_I_diagonal_general_quadratic_parent_J_quotient_global_polynomial_seven_and_full495_source.json.gz');l=src['fresh_original_threeL_even_odd_reduction_to_two_targets'];T=src['fresh_actual_J_quotient_original_source']['actual_global_phase_T_even_y_odd'];B=l['actual_scaled_basis_B'];C=nmod_mpoly_ctx.get(names=('x0','x1','x2','x3'),modulus=p);z=[nmod_mpoly(a,C)for a in d['actual_phase_affine_map']];zero=C.constant(0);xs=C.gens();n=(3+rv*rv*sv)*pow((1-rv*rv*sv)%p,-1,p)%p;t=2*(1+sv)*pow((1-sv)%p,-1,p)%p
 def rational(v):v=fmpq(v);return int(v.numerator)%p*pow(int(v.denominator)%p,-1,p)%p
 def ev(co):
  assert not co['imag'];pp=lambda row:sum(rational(c)*pow(rv,m[0],p)*pow(sv,m[1],p)for m,c in row)%p;return pp(co['real'])*pow(pp(co['den']),-1,p)%p
 raw=[sum((sum((ev(pair[0])+yv*ev(pair[1]))*ev(B[j][k])for j,pair in enumerate(row))%p*z[k]for k in range(7)),zero)for row in T];qd=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_fifteen_necessary_quadrics.json');qc=fmpq_mpoly_ctx.get(tuple('v'+str(j)for j in range(12))+('x','y','t'));texts=qd['known_six_quadrics']+[a['quadric']for a in qd['records']]+[qd['reflected_quadric']];Q=[]
 for text in texts:
  poly=zero
  for m,c in fmpq_mpoly(text,qc).to_dict().items():
   ix=[j for j in range(12)for _ in range(m[j])];assert len(ix)==2;poly+=rational(c)*pow(n,m[12]+m[13],p)*pow(t,m[14],p)*raw[ix[0]]*raw[ix[1]]
  Q.append(poly)
 ann=json.load(open(ROOT/f'work/plus_i_after_threeL_P_linear_span_P2_w3_r{rv}_s{sv}.json'))['relations'];L=[C.constant(a['linear_coefficients_constant_x0_x1_x2_x3'][0])+sum((c*x for c,x in zip(a['linear_coefficients_constant_x0_x1_x2_x3'][1:],xs)),zero)for a in ann];P=nmod_mpoly(d['actual_mainP'],C)
 def rank(rows,targets):
  mons=sorted({m for f in rows+targets for m in f.to_dict()});dd=[f.to_dict()for f in rows+targets];aa=[[v.get(m,0)for m in mons]for v in dd];rk=nmod_mat(aa[:len(rows)],p).rank();return rk,[nmod_mat(aa[:len(rows)]+[v],p).rank()for v in aa[len(rows):]]
 checks={'linear_squares':rank(Q,[L[0]*L[0],L[0]*L[1],L[1]*L[1]])}
 for degree in[0,1,2]:
  wm=[C.constant(1)]
  for de in range(1,degree+1):
   for ids in itertools.combinations_with_replacement(range(4),de):
    term=C.constant(1)
    for j in ids:term*=xs[j]
    wm.append(term)
  rows=[q*w for q in Q for w in wm];checks[f'P_L_Q_weight{degree}']=rank(rows,[P*f for f in L])
 out={'status':'FINITE_ONLY_ACTUAL_ORIGINAL15Q_AFTER_THREEL_RECOGNITION_GUIDE','p':p,'point':[rv,sv,yv],'actual_original15Q':list(map(str,Q)),'actual_two_plane_linear_forms':list(map(str,L)),'actual_P':str(P),'checks':checks,'seconds':time.monotonic()-st};(ROOT/f'work/after_threeL_original15Q_finite_r{rv}_s{sv}.json').write_text(json.dumps(out,indent=2)+'\n');print('FINITE_ORIGINAL15Q_RECOGNITION',checks,'seconds',time.monotonic()-st,flush=True)
if __name__=='__main__':run()
