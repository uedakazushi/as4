"""Aline-zero common seed: evaluate retained exact norm matrices at a new point.

At most8 rational coefficient seeds,2 marker choices/seed,2 Gaussian
embeddings;120s/2GiB.No AS inference from finite norms without the retained
all-closed characteristiczero source-norm theorem.
"""
import json,resource,signal,time
import sympy as sp
from flint import fmpq
from first_I_mixed_quartic_finite_norm import Finite as MixedFinite
from first_I_finite_module_norm_witnesses import witness
from first_I_reflected_regular_points import ROOT,archive


class EncodedFinite(MixedFinite):
    def __init__(self,table,h,t,p,imag):
        self.h,self.t,self.p,self.imag=h,t,p,imag;self.square=(t*t-4)%p;self.zero=(0,)*8;self.one=(1,)+(0,)*7;self.cache={};self.table=[[[self.base(c)for c in row]for row in rows]for rows in table]
    def polynomial(self,lit):
        p=self.p;return sum(int(fmpq(c).numerator)%p*pow(int(fmpq(c).denominator)%p,-1,p)*pow(self.h,m[0],p)*pow(self.t,m[1],p)for m,c in lit)%p
    def base(self,c):
        d=self.polynomial(c['den']);assert d,'improper original coefficient pole';return(self.polynomial(c['real'])+self.imag*self.polynomial(c['imag']))*pow(d,-1,self.p)%self.p
    def element(self,c):return tuple(self.base(v)for row in c for v in row)


def check_at(r,t,h,p=1009):
    out=[];table=r['coefficient_atlas']['coefficient_algebra']['multiplication_table']
    for imag in[469,540]:
        ff=EncodedFinite(table,h,t,p,imag)
        assert all(ff.polynomial(q)for q in r['all_regular_final_coordinate_denominator_polynomials'])
        assert all(ff.base(q)for q in r['base_unit_functions'])
        norms=[]
        for rec in r['all_seven_indexed_actual_source_matrix_norms']:
            M=[[ff.element(c)for c in row]for row in rec['actual_coefficient_algebra_matrix']];w=witness(ff,M);assert w['determinant'],rec['label'];norms.append({'label':rec['label'],'actual_block_operator':w})
        out.append({'i':imag,'all35_final_poles_and_base_units_nonzero':True,'all7_source_norms':norms})
    return out


def run():
    start=time.monotonic();signal.alarm(120);resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));r=archive('certificates/first_I_diagonal_indexed_closed_AS_classification.json.gz');p=1009;attempts=[]
    for t in[1,4,5,6,7,8,9,10]:
        n=7-t*t
        for d in sp.sqrt_mod((n-1)**2-4,p,all_roots=True):
            h=(n-1+int(d))*pow(2,-1,p)%p
            try:out=check_at(r,t,h,p)
            except AssertionError as e:attempts.append({'t':t,'n':n,'h':h,'failure':str(e)});continue
            result={'status':'POSITIVE_A_LINE_ZERO_REMAINING_FULL_SEVEN_NORM_SEED','rational_point':{'n':n,'t':t},'proper_marker_place':{'p':p,'h':h,'h_polynomial':[1,1-n,1]},'both_Gaussian_norm_witnesses':out,'earlier_bounded_seed_attempts':attempts};signal.alarm(0);(ROOT/'work/first_I_diagonal_h1_Aline_zero_remaining_seed_report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'n,t,h',n,t,h,'seconds',time.monotonic()-start,flush=True);return result
    raise AssertionError(('declared8-seed finite budget exhausted',attempts))


if __name__=='__main__':run()
