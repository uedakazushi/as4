"""Positive residual cubic by projection from the reduced H0 Pzero section.

No AS claim. Degree100 original coordinates,1600 separate scalar formulas;
120s stages/600s whole/2GiB/1m products retained.
"""
import itertools,json,signal,time
import sympy as sp
from flint import nmod_mat
from first_I_diagonal_H_zero_entire_plane_square_descent import make
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element,det
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def construct(model=0,relation_chart=0):
    assert 0<=model<24
    start=time.monotonic();B,s,Ws,conics,mons,p0,previous=make();signal.alarm(120);zero,one=B.zero,B.one
    # Two affine projection directions for each of the three section charts.
    coordinate_model=model%6;chart=coordinate_model//2;free=[j for j in range(3)if j!=chart]
    if coordinate_model%2:free.reverse()
    perm=[chart]+free;oldmons=mons;lookup={tuple(m):j for j,m in enumerate(oldmons)}
    conics=[[row[lookup[tuple(m[perm.index(j)]for j in range(3))]]for m in oldmons]for row in conics];Ws=[Ws[j]for j in perm];p0=[p0[j]/p0[chart]for j in perm]
    assert p0[0]==one;p,q=p0[1:];shifted=[]
    for a,b,c,d,e,f in conics:
        A=[b+2*d*p+e*q,c+e*p+2*f*q];BB=[d,e,f];shifted.append((A,BB))
    def mul(a,b):
        c=[zero]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):c[i+j]+=x*y
        return c
    a,b=shifted;c1=mul(a[0],b[1]);c2=mul(b[0],a[1]);raw=[x-y for x,y in zip(c1,c2)];raw,_=primitive(dict(enumerate(raw)),B);raw=[raw[j]for j in range(4)];assert raw[-1];E=Algebra(B,[c/raw[-1]for c in raw]);k=E.generator
    # Homogeneous coordinates keep the projection denominator, avoiding inverses.
    projection_source=[b,a,[[x+y for x,y in zip(a[j],b[j])]for j in range(2)],[[x-y for x,y in zip(a[j],b[j])]for j in range(2)]][model//6]
    AA=E.from_poly(projection_source[0]);BB=E.from_poly(projection_source[1]);Y=[BB,E(p)*BB-AA,E(q)*BB-k*AA];assert all(not sum((E(c)*Y[0]**m[0]*Y[1]**m[1]*Y[2]**m[2]for c,m in zip(row,mons)),E.zero)for row in conics)
    W=[[sum((Y[a]*E(Ws[a][i][j])for a in range(3)),E.zero)for j in range(16)]for i in range(16)];cc=lambda w:W[4*w[0]+w[1]][4*w[2]+w[3]];assert all(cc(w)==E(B(sp.I))*cc(w[-1:]+w[:-1])for w in itertools.product(range(4),repeat=4))
    pmod=1009;im=469
    def sample(c,sv):
        def base(b):
            f=lambda pol:sum(int(a.numerator)%pmod*pow(int(a.denominator)%pmod,-1,pmod)*pow(sv,int(m[0]),pmod)for m,a in pol.to_dict().items())%pmod
            den=f(b.den)
            if not den:raise ZeroDivisionError('improper scalar denominator')
            return(f(b.real)+im*f(b.imag))*pow(den,-1,pmod)%pmod
        return [base(b)for b in c.values]
    guide=None
    for sv in [4,2,3,5,6,7,8,9]:
        try:
            qv=sample(E.from_poly(raw),sv) # exactly zero, still check scalar poles
            rows=[];rank=0;expanded=[];order=list(range(16));offset=(3*relation_chart)%16;order=order[offset:]+order[:offset]
            for i in order:
                row=W[i];block=[[a for c in row for a in sample(c*b,sv)]for b in E.basis];new=nmod_mat(expanded+block,pmod).rank()
                if new==rank+3:rows.append(i);expanded+=block;rank=new
                if rank==18:break
            if rank==18:guide={'p':pmod,'s':sv,'i':im,'original_W_rows':rows,'actual_cubic_module_rank':18,'relation_chart':relation_chart};break
        except ZeroDivisionError:continue
    assert guide;R=[W[j]for j in guide['original_W_rows']]
    enc=lambda c:[encode(b)for b in c.values]
    report={'status':'EXACT_H_ZERO_REMAINING_PROJECTION_CUBIC_AND_ORIGINAL_DOUBLE_DESCENDED_TENSOR','model':model,'section_coordinate_permutation':perm,'previous':previous,'projection':'Y0=B2(k),Y1=p1B2(k)-A2(k),Y2=p2B2(k)-kA2(k);q=A1B2-A2B1','shifted_two_conics':[[[encode(c)for c in a],[encode(c)for c in b]]for a,b in shifted],'raw_residual_cubic':[encode(c)for c in raw],'monic_residual_cubic':[encode(c)for c in E.q],'Y':[enc(c)for c in Y],'relation_row_selection_guide':guide,'W':[[enc(c)for c in row]for row in W],'both_original_conics_and_all256_cyclic_coefficients_exact':True,'accepted_s_max_degree':B.max_degrees,'base_products':B.multiplications,'algebra_products':E.products,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_H_zero_remaining_model{model}_cubic_tensor.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'model',model,'degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,E,s,R,W,Y,report


if __name__=='__main__':
    import sys
    construct(int(sys.argv[1])if len(sys.argv)>1 else 0)
