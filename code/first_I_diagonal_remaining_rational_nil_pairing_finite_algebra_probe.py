"""Finite-free312 quotient probe for the finite pairing residue.

The two monic equations are delta78(h),B4(h,v),v=u2. Rational coefficient
denominators are checked at p. A full multiplication-ideal minor modulo
p proves a nonzero rational minor in this finite-free algebra; no claim
about an arbitrary nonfinite reduction modulo p is made.
QQ matrices<2m cells, scalar1600/250000bits,120s/600s/2GiB.
"""
import json,signal,time,resource,math
from flint import fmpq,fmpq_poly,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT
from verify_first_I_diagonal_remaining_finite_pairing_obstruction import CERT


def run(p=1009,exact=False,fixed=None,third=None):
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));signal.alarm(120)
    from fixed_certificate_archive import read_archive
    from flint import fmpq_mpoly_ctx,fmpq_mpoly
    if fixed is None:fixed=read_archive(ROOT/CERT)
    ctx=fmpq_mpoly_ctx.get(('h','u'));delta=fmpq_mpoly(fixed['finite_exception_set']['delta78'],ctx);dd=delta.to_dict();assert all(m[1]==0 for m in dd)
    mod=lambda q:int(q.numerator)%p*pow(int(q.denominator)%p,-1,p)%p
    d=nmod_poly([mod(dd.get((i,0),fmpq(0)))for i in range(79)],p);assert d.degree()==78;d=d/d.leading_coefficient();degree=78;A=nmod_poly([2,-4,-3,2,1],p);hp=nmod_poly([0,1],p)
    def reduce_polynomial(text):
        b=fmpq_mpoly(text,ctx).to_dict();assert all(m[1]%2==0 for m in b);co=[nmod_poly([],p)for j in range(max((m[1]//2 for m in b),default=0)+1)]
        for j in range(len(co)):
            row={m[0]:mod(c)for m,c in b.items()if m[1]//2==j};co[j]=nmod_poly([row.get(k,0)for k in range(max(row,default=-1)+1)],p)%d
        co+= [nmod_poly([],p)]*max(0,4-len(co))
        for j in range(len(co)-1,3,-1):co[j-4]=(co[j-4]-co[j])%d;co[j-2]=(co[j-2]-co[j]*A)%d
        return co[:4]
    def mh(v):return[(x*hp)%d for x in v]
    def mv(v):return[-v[3]%d,v[0],(v[1]-A*v[3])%d,v[2]]
    def columns(v):
        out=[];z=v
        for j in range(4):
            x=z
            for i in range(degree):out.append([int(y[k])for y in x for k in range(degree)]);x=mh(x)
            z=mv(z)
        return out
    factors=[]
    if third is None:third=json.loads((ROOT/'work/first_I_diagonal_remaining_rational_nil_mixed_pair_chart4_norm_probe.json').read_text())
    for r in[fixed['two_actual_quartic_pairing_QQ_norms']['3'],third]:
        record=next(x for x in r['factorizations']if x['name']=='norm_QQ_primitive_numerator');assert len(record['factors'])==1;factors.append(record['factors'][0]['polynomial'])
    cols=[]
    for f in factors:cols+=columns(reduce_polynomial(f))
    assert len(cols)==624 and len(cols[0])==312;matrix=nmod_mat(list(map(list,zip(*cols))),p);rank=matrix.rank();rref,r=matrix.rref();assert r==rank;pivots=[next(j for j in range(624)if rref[i,j])for i in range(rank)];minor=nmod_mat([[matrix[i,j]for j in pivots]for i in range(rank)],p);md=int(minor.det());print('PAIRING_FINITE_FREE312_MULTIPLICATION_IDEAL_RANK',rank,'of312','minor',md,'seconds',time.monotonic()-start,flush=True)
    report={'status':'FINITE_FREE312_MODULAR_MULTIPLICATION_IDEAL_PROBE_NO_AS_CLAIM','p':p,'equations':['monic(delta78(h))','v4+(h4+2h3-3h2-4h+2)v2+1'],'basis':'h^i*v^j,0<=i<78,0<=j<4;v=u2','multiplication_generators':factors,'matrix_dimensions':[312,624],'rank':int(rank),'pivot_columns':pivots,'top_rank_square_minor_modp':md,'whole_finite_residue_eliminated_over_QQ':rank==312}
    if exact:
        assert rank==312;signal.alarm(120);qd=fmpq_poly([dd.get((i,0),fmpq(0))for i in range(79)]);qd/=qd.leading_coefficient();qa=fmpq_poly([2,-4,-3,2,1]);qh=fmpq_poly([0,1]);products=0;maxbits=0
        def bound(q):
            nonlocal maxbits
            assert q.degree()<=1600 and len(q.coeffs())<=100000
            maxbits=max([maxbits]+[max(abs(int(c.numerator)).bit_length(),int(c.denominator).bit_length())for c in q.coeffs()]);assert maxbits<=250000;return q
        def mul(a,b):
            nonlocal products
            products+=1;assert products<=1000000;return bound(bound(a*b)%qd)
        def reduceq(text):
            b=fmpq_mpoly(text,ctx).to_dict();co=[]
            for j in range(max(m[1]//2 for m in b)+1):
                row={m[0]:c for m,c in b.items()if m[1]//2==j};co.append(bound(fmpq_poly([row.get(k,0)for k in range(max(row,default=-1)+1)])%qd))
            co+=[fmpq_poly([])]*max(0,4-len(co))
            for j in range(len(co)-1,3,-1):co[j-4]=bound((co[j-4]-co[j])%qd);co[j-2]=bound((co[j-2]-mul(co[j],qa))%qd)
            return co[:4]
        def colq(v):
            out=[];z=v
            for j in range(4):
                x=z
                for i in range(degree):out.append([y[k]for y in x for k in range(degree)]);x=[mul(y,qh)for y in x]
                z=[-z[3],z[0],bound((z[1]-mul(qa,z[3]))%qd),z[2]]
            return out
        qq=[]
        for f in factors:qq+=colq(reduceq(f))
        assert len(qq)*len(qq[0])==194688<2000000;selected=[qq[j]for j in pivots]
        for j,col in zip(pivots,selected):assert[mod(c)for c in col]==cols[j]
        row_lcd=[];row_bits=[];det_integer_modp=md
        for i in range(312):
            lcd=math.lcm(*(int(col[i].denominator)for col in selected));assert lcd%p;row_lcd.append(str(lcd));integers=[int(col[i].numerator)*(lcd//int(col[i].denominator))for col in selected];row_bits.append(max(abs(z).bit_length()for z in integers));det_integer_modp=det_integer_modp*(lcd%p)%p
        hadamard_bits=sum(row_bits)+math.ceil(312*math.log2(312)/2)+1;assert det_integer_modp and hadamard_bits<=250000
        report['exact_rational_minor']={'columns':[[str(c)for c in col]for col in selected],'row_clearing_denominators':row_lcd,'integer_minor_modp':det_integer_modp,'integer_determinant_Hadamard_bit_bound':hadamard_bits,'maximum_QQ_matrix_coefficient_bits':maxbits,'QQ_polynomial_products':products,'all_entries_checked_against_modular_minor':True,'positive_identity':'The selected312 rational multiplication columns form a basis. adj(M)e0/det(M) gives coefficients of1 in the ideal generated by B22 and the third norm factor in QQ[h,v]/(monicdelta78,B4). No arbitrary modp solution lifting is used.'}
        report['status']='EXACT_FINITE_FREE312_POSITIVE_MULTIPLICATION_MINOR_ELIMINATES_ALL_PAIRING_RESIDUE'
    report['seconds']=time.monotonic()-start;(ROOT/('work/first_I_diagonal_remaining_rational_nil_pairing_finite_algebra_exact.json'if exact else'work/first_I_diagonal_remaining_rational_nil_pairing_finite_algebra_probe.json')).write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'seconds',time.monotonic()-start,flush=True);return report


if __name__=='__main__':
    import sys
    run(exact='--exact'in sys.argv)
