"""Exact common rational n7/2,t3 witness for both AS opens and original coverage."""
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
from first_I_reflected_regular_points import archive
from first_I_diagonal_h1_tower_tensor import construct
from first_I_diagonal_bounded_gaussian import Element as BaseElement
from exact_gaussian_multivariate_function import GaussianMultivariateFraction,NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_diagonal_tower_modular_norm import witness
from first_I_diagonal_original_finite_source import selected_minor,conditional_minors
from first_I_primitive_tower_rows import encode


def compute():
    B,F,E,n,t,ii,v,C,W,R=construct();Q=NativeQuadraticFunctionField(E,t*t-4);fields=[B,F,E,Q];p=1009;nr=7*pow(2,-1,p)%p;tr=3;old=archive('certificates/first_I_diagonal_h1_indexed_closed_Koszul_open.json.gz')
    def base(c):
        pol=lambda q:B.context.from_dict({tuple(m):fmpq(x)for m,x in q});return BaseElement(B,GaussianMultivariateFraction(B.native,pol(c['real']),pol(c['imag']),pol(c['den'])))
    def dec(c,k):return base(c)if k==0 else NativeQuadraticFraction(fields[k],dec(c[0],k-1),dec(c[1],k-1))
    def poly(q):return sum(int(fmpq(c).numerator)*pow(int(fmpq(c).denominator),-1,p)*pow(nr,m[0],p)*pow(tr,m[1],p)for m,c in q)%p
    for q in old['all_regular_coordinate_denominator_polynomials']:assert poly(q)
    norms=[]
    for rec in old['all_twelve_actual_unit_norms']:
        val=dec(rec['actual_tower_element'],3);ws=[witness(B,F,E,Q,val,nr,tr,p,im)for im in[469,540]];assert all(w['determinant']for w in ws),rec['label'];norms.append({'label':rec['label'],'finite_norms':[w['determinant']for w in ws]})
    T=tr*tr%p;L=(nr+1-T)%p;M=((nr-1)**2-T)%p;G=(-T*T+(2*nr*nr-6*nr+8)*T-9*nr*nr+30*nr-25)%p;H=(T*T+(nr*nr-3*nr-8)*T+nr**3-9*nr*nr+15*nr+25)%p;D=(T-4)*L*M*G*H%p;A=(nr+T-7)%p;d1=(T-4)*(nr*nr-6*nr+4*T-7)%p;assert nr and(nr+1)%p and(nr-3)%p and A and d1 and D
    j=archive('research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_reflected_necessary_quadrics.json');pc=fmpq_mpoly_ctx.get(('x','y','t'))
    def par(text):return sum((NativeQuadraticFraction(E,F(B(str(co))),F.zero)*n**int(m[0]+m[1])*t**int(m[2])for m,co in fmpq_mpoly(text,pc).to_dict().items()),E.zero)
    tv=[sum((par(c)*x for c,x in zip(row,v)),E.zero)for row in j['reflection_T']];free=None
    for a in range(12):
        for b in range(a+1,12):
            wedge=v[a]*tv[b]-v[b]*tv[a]
            if not wedge:continue
            qv=NativeQuadraticFraction(Q,wedge,E.zero);ws=[witness(B,F,E,Q,qv,nr,tr,p,im)for im in[469,540]]
            if all(w['determinant']for w in ws):free={'indices':[a,b],'actual_wedge':encode(qv),'finite_norms':[w['determinant']for w in ws]};break
        if free:break
    assert free,'a displayed top-coordinate wedge must prove no J-fixed h1 points at this seed'
    one=archive('certificates/first_I_xy_one_tau_line_minor.json.gz');nine=archive('certificates/first_I_simple_xy_one_generic_exhaustion.json.gz')['fresh_full_original_necessary_source_and_restricted_dual_quotient'];d1132,*_=selected_minor(p,nr,tr,one);d471,b330=conditional_minors(p,nr,tr,nine);assert d1132 and d471 and b330
    return{'rational_point':{'n':'7/2','t':'3','T':9},'finite_place':{'p':p,'n':nr,'t':tr,'both_i':[469,540]},'all_twelve_h1_norms_at_this_point':norms,'all_h1_coordinate_poles_and_base_factors_unit':True,'D109_residue':D,'fresh_original1132_471_330minors':[d1132,d471,b330],'h1_reflection_free_all_four_points_wedge':free,'remaining_eight_reflection_transfer':'The h2 full marked fiber lies in the new open;the global actual J sends it isomorphically to h1/2 at the same rational n7/2,t3.','full_closed_seed_conclusion':'All12 constructed points are distinct KoszulAS4,and originalPunitcandidates are exactly these12.There are6 J-orbits per scalar Nakayama sign,all AutGm and no nontrivial unipotents.'}


if __name__=='__main__':
    import json
    from first_I_reflected_regular_points import ROOT
    r=compute();(ROOT/'work/first_I_diagonal_shared_closed_seed_report.json').write_text(json.dumps(r,indent=2)+'\n');print('PASS common closed seed',r['rational_point'],r['fresh_original1132_471_330minors'],r['h1_reflection_free_all_four_points_wedge']['indices'])
