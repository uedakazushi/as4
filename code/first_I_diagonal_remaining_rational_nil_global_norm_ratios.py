"""Exact factor ledgers for global homogeneous rank/pairing norm ratios.

The ordinary ratios D/P, det(pair_hom)/P2, and the secondary minor/P2
are defined on the ORIGINAL projective cover. E/F chart poles are not
discarded by fiat: their exponents must cancel in every exact norm.
Only scalar factored formulas,1600degree/250000bits,120s/600s/2GiB.
"""
import json,signal,time,resource
import sympy as sp
from flint import fmpq,fmpq_mpoly
from exact_gaussian_multivariate_function import GaussianMultivariateFraction
from first_I_diagonal_L_zero_remaining_raw_norms import ScalarField
from first_I_reflected_regular_points import ROOT,archive


def run():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120);h,u=sp.symbols('h u');K=ScalarField(h,u)
    class Ledger:
        def __init__(self):self.unit=fmpq(1);self.powers={}
        def unit_power(self,c,e):
            self.unit*=fmpq(c)**int(e);assert max(abs(int(self.unit.numerator)).bit_length(),int(self.unit.denominator).bit_length())<=250000
        def factor(self,text,e):
            p=fmpq_mpoly(text,K.context);data=p.to_dict();lc=data[max(data)];p=(1/lc)*p;self.unit_power(lc,e);key=str(p);self.powers[key]=self.powers.get(key,0)+int(e)
            if not self.powers[key]:del self.powers[key]
        def record(self,r,m):
            self.unit_power(r['unit'],m)
            for f in r['factors']:
                if isinstance(f,dict):self.factor(f['polynomial'],m*f['powers'])
                else:self.factor(f[0],m*f[1])
        def add(self,r,m=1):
            self.unit_power(r.unit,m)
            for p,e in r.powers.items():self.factor(p,m*e)
            return self
        def value(self):return{'unit':str(self.unit),'irreducible_factor_powers':sorted(self.powers.items())}
    def probe_norm(report):
        out=Ledger();m={'norm_QQ_primitive_numerator':1,'norm_Gaussian_content':2,'norm_den':-2,'common_scale_QQ_primitive_numerator':4,'common_scale_Gaussian_content':8,'common_scale_den':-8}
        for r in report['factorizations']:out.record(r,m[r['name']])
        return out
    def scalar(c,power):
        pol=lambda data:K.context.from_dict({tuple(m):fmpq(v)for m,v in data});z=K(GaussianMultivariateFraction(K.native,pol(c['real']),pol(c['imag']),pol(c['den'])));assert not z.imag;out=Ledger()
        for p,sgn in[(z.real,1),(z.den,-1)]:
            unit,ff=p.factor();out.record({'unit':str(unit),'factors':[[str(f),int(e)]for f,e in ff]},power*sgn)
        return out
    load=lambda name:json.loads((ROOT/f'work/{name}.json').read_text());pn=load('first_I_diagonal_remaining_rational_nil_actual_P_norm');intr=load('first_I_diagonal_remaining_rational_nil_intrinsic_rank_probe');raw=load('first_I_diagonal_remaining_rational_nil_intrinsic_raw_planes');sec=load('first_I_diagonal_remaining_rational_nil_parent_rank_factored_norm_rows02_probe');lam=load('first_I_diagonal_remaining_rational_nil_mixed_ann_chart0_norm_probe');old=archive('certificates/first_I_diagonal_remaining_finite_pairing_obstruction.json.gz');whole=archive('certificates/first_I_diagonal_remaining_all_pairings_in_actual_mixed_chart.json.gz')
    P=Ledger()
    for r in pn['factorizations']:P.record(r,(-1 if r['part']=='den'else 1)*(8 if r['name']=='P_coordinate_scale'else 2))
    Lambda=probe_norm(lam);nil=Ledger().add(Lambda).add(scalar(intr['nil3_over_lambda'],8)).add(P,-1)
    S=Ledger()
    for r in sec['all_factorizations']:
        power=4 if r['name']=='source_z_scale'else 1;m={'Gaussian_content':2,'QQ_primitive':1,'denominator':-2}[r['part']];S.record(r,m*power)
    qq={1:old['two_actual_quartic_pairing_QQ_norms']['1'],3:old['two_actual_quartic_pairing_QQ_norms']['3'],4:whole['third_actual_quartic_QQ_pairing_norm']};functional={1:old['fresh_two_original_four_plane_and_intrinsic_pairing_charts']['1']['functional'],3:old['fresh_two_original_four_plane_and_intrinsic_pairing_charts']['3']['functional'],4:whole['third_original_functional_and_exact_kernel_products']['functional']};chosen={1:[1,3],3:[0,3],4:[0,'1+3']};pairs={};secondary={}
    for chart in[1,3,4]:
        assert intr['three_actual_pairing_primitive_functionals'][str(chart)]==functional[chart]
        pair=Ledger().add(probe_norm(qq[chart])).add(scalar(intr['three_actual_pairing_cofactor_primitive_scalars'][str(chart)],16)).add(P,-2);pairs[str(chart)]=pair
        rr=next(z for z in raw['candidates']if z['source_K_columns']==chosen[chart]);chi=Ledger()
        for r in rr['a0_QQ_factored_norm']:chi.record(r,{'Gaussian_content':2,'QQ_primitive':1,'den':-2}[r['name']])
        secondary[str(chart)]=Ledger().add(S).add(chi,2).add(scalar(rr['preprimitive_base_scale'],16)).add(Lambda,-2).add(P,-2)
    hh,uu=K(h),K(u);n=hh+1+1/hh;t=uu+1/uu;T=t*t;L=n+1-T;M=(n-1)**2-T;H=T*T+(n*n-3*n-8)*T+(n-5)**2*(n+1);known=hh*(hh*hh-1)*uu*(uu**4-1)*L*M*H;support=known.real*known.den*hh.real*uu.real
    def extra(r):
        out=[]
        for f,e in r.powers.items():
            p=fmpq_mpoly(f,K.context);g=p.gcd(support)
            if(p//g).total_degree()>0:out.append([f,e,list(map(int,p.degrees()))])
        return out
    ex=extra(nil);assert len(ex)==1 and ex[0][1]==1 and ex[0][2]==[46,48];A=ex[0][0]
    for chart in[1,3,4]:
        bb=next(r for r in qq[chart]['factorizations']if r['name']=='norm_QQ_primitive_numerator')['factors'][0]['polynomial'];b=Ledger();b.factor(bb,2);expected=list(b.powers)
        pe=extra(pairs[str(chart)]);se=extra(secondary[str(chart)]);assert len(pe)==1 and pe[0][0]==expected[0]and pe[0][1]==2
        assert len(se)==2 and sorted((x[0],x[1])for x in se)==sorted([(A,-1),(expected[0],2)])
    report={'status':'EXACT_GLOBAL_HOMOGENEOUS_NORM_RATIO_FACTOR_CANCELLATIONS_NO_AS_ADOPTION_YET','main_P_affine_QQ_norm':P.value(),'lambda_affine_QQ_norm':Lambda.value(),'nil_global_D_over_P_QQ_norm':nil.value(),'nil_only_additional_support_A46':A,'three_global_pair_determinant_over_P2_norms':{k:v.value()for k,v in pairs.items()},'three_global_secondary_minor_over_P2_norms':{k:v.value()for k,v in secondary.items()},'global_logic':'P_hom is a nowherezero cubic section on the original finiteflat4 cover over LMHunit, hence trivializes O(3). D_hom/P_hom and pair_hom_determinant/P_hom^2 are global functions. Over D_homunit, normalized nil annihilators are global Cramer ratios of cubic minors, so the secondary homogeneous minor/P_hom^2 is global too. All E/F exponents cancel in the exact displayed norms. No chart-to-cover inference from primitive relation rows is made.','norm_conversions':'pair norm = norm(pair_primitive)*functional_scale^16/norm(P)^2; secondary norm = baseline_secondary_norm*norm(a0_raw)^2*raw_plane_scale^16/(norm(lambda)^2*norm(P)^2). All norms are quartic followed by GaussianQQ.','seconds':time.monotonic()-start};(ROOT/'work/first_I_diagonal_remaining_rational_nil_global_norm_ratios.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':run()
