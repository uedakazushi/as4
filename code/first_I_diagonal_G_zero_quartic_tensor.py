"""Original descended G0 quartic from the second conic linear in Z; WIP."""
import itertools,json,signal,time
import sympy as sp
from flint import nmod_mat
from first_I_diagonal_G_zero_entire_plane_constant_descent import make
from first_I_diagonal_L_zero_remaining_cubic_tensor import Algebra,Element
from first_I_primitive_tower_rows import primitive,encode
from first_I_reflected_regular_points import ROOT


def construct(model=0,relation_chart=0):
    assert 0<=model<8
    start=time.monotonic();B,r,Ws,qs,mons,source=make();signal.alarm(120);zero,one=B.zero,B.one
    if model%2:
        lookup={tuple(m):i for i,m in enumerate(mons)};qs=[[row[lookup[(m[1],m[0],m[2])]]for m in mons]for row in qs];Ws=[Ws[1],Ws[0],Ws[2]]
    shift=model//2
    if shift:
        qs=[[a,b,c-2*shift*a,d,e-shift*b,f-shift*c+shift*shift*a]for a,b,c,d,e,f in qs];Ws=[Ws[0],Ws[1],[[b-shift*a for a,b in zip(ra,rb)]for ra,rb in zip(Ws[0],Ws[2])]]
    aa,bb,cc,dd,ee,ff=qs[0];a,b,c,d,e,f=qs[1]
    A1=[dd,bb,aa];B1=[ee,cc];A2=[d,b,a];B2=[e,c];L0=[f*x-ff*y for x,y in zip(A1,A2)];L1=[f*x-ff*y for x,y in zip(B1,B2)]
    def mul(a,b):
        out=[zero]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b):out[i+j]+=x*y
        return out
    ab=mul(A1,mul(L1,L1));bc=mul(B1,mul(L0,L1));ac=[ff*x for x in mul(L0,L0)];raw=[x-y+z for x,y,z in zip(ab,bc,ac)];raw,_=primitive(dict(enumerate(raw)),B);raw=[raw[j]for j in range(5)];assert raw[-1];E=Algebra(B,[c/raw[-1]for c in raw]);k=E.generator;A0=E.from_poly(L0);B0=E.from_poly(L1);Y=[k*B0,B0,-A0];flat={4*j+k:c for j,x in enumerate(Y)for k,c in enumerate(x.values)};out,Yscale=primitive(flat,B);Y=[Element(E,[out[4*j+k]for k in range(4)])for j in range(3)]
    for row in qs:assert not sum((E(c)*Y[0]**m[0]*Y[1]**m[1]*Y[2]**m[2]for c,m in zip(row,mons)),E.zero)
    W=[[sum((Y[a]*E(Ws[a][i][j])for a in range(3)),E.zero)for j in range(16)]for i in range(16)];co=lambda ids:W[4*ids[0]+ids[1]][4*ids[2]+ids[3]];assert all(co(ids)==E(B(sp.I))*co(ids[-1:]+ids[:-1])for ids in itertools.product(range(4),repeat=4));p=1009;im=469;guide=None
    for rv in [2,4,5,6,7,8,9,10]:
        def base(c):
            ev=lambda q:sum(int(a.numerator)%p*pow(int(a.denominator)%p,-1,p)*pow(rv,int(m[0]),p)for m,a in q.to_dict().items())%p
            den=ev(c.den)
            if not den:raise ZeroDivisionError('improper G0 finite scalar guide')
            return(ev(c.real)+im*ev(c.imag))*pow(den,-1,p)%p
        def sample(c):return[base(x)for x in c.values]
        try:
            rows=[];expanded=[];rank=0;order=list(range(16));offset=3*relation_chart%16;order=order[offset:]+order[:offset]
            for i in order:
                block=[[a for c in W[i]for a in sample(c*b)]for b in E.basis];nr=nmod_mat(expanded+block,p).rank()
                if nr==rank+4:rows.append(i);expanded+=block;rank=nr
                if rank==24:break
            if rank==24:guide={'p':p,'r':rv,'i':im,'original_W_rows':rows,'actual_quartic_module_rank':24};break
        except ZeroDivisionError:continue
    assert guide;R=[];Rscales=[]
    for i in guide['original_W_rows']:
        flat={4*j+k:c for j,x in enumerate(W[i])for k,c in enumerate(x.values)};out,scale=primitive(flat,B);R.append([Element(E,[out[4*j+k]for k in range(4)])for j in range(16)]);Rscales.append(scale)
    enc=lambda c:[encode(x)for x in c.values];report={'status':'EXACT_G_ZERO_ORIGINAL_QUARTIC_AND_DOUBLE_DESCENDED_TENSOR_NO_AS_CLAIM','model':model,'relation_chart':relation_chart,'coordinate_shift':shift,'projective_Y_primitive_scalar':encode(Yscale),'linear_elimination_L0_L1':[[encode(c)for c in row]for row in [L0,L1]],'source':source,'raw_quartic':[encode(c)for c in raw],'monic_quartic':[encode(c)for c in E.q],'Y':[enc(c)for c in Y],'relation_guide':guide,'relation_primitive_base_scales':[encode(c)for c in Rscales],'R':[[enc(c)for c in row]for row in R],'W':[[enc(c)for c in row]for row in W],'all_original_conics_and_cyclic_coefficients_exact':True,'accepted_max_degree':B.max_degrees,'products':B.multiplications,'seconds':time.monotonic()-start};(ROOT/f'work/first_I_diagonal_G_zero_model{model}_quartic_tensor.json').write_text(json.dumps(report,indent=2)+'\n');signal.alarm(0);print(report['status'],'degree',B.max_degrees,'seconds',time.monotonic()-start,flush=True);return B,E,r,R,W,Y,report


if __name__=='__main__':
    import sys
    construct(int(sys.argv[1])if len(sys.argv)>1 else 0)
