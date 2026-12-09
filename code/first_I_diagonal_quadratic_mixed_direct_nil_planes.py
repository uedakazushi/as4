"""New remaining-branch direct nil planes,with positive finite pivot selection.

600s/2GiB,120s stages;field h/t degree100/40000bits/1m products;
prior scalar Cramer1600/250000bit elimination is only its exact prefix.
"""
import itertools,json,signal,time
from first_I_diagonal_quadratic_mixed_tensor import construct

def relations():return (*construct(),{})
from first_I_diagonal_quadratic_mixed_basis import Element
from first_I_mixed_quartic_finite_norm import Finite
from first_I_primitive_tower_rows import primitive,encode
from exact_gaussian_multivariate_function import NativeQuadraticFunctionField,NativeQuadraticFraction
from first_I_reflected_regular_points import ROOT


def run():
    start=time.monotonic();B,E,h,t,S,U,n,ii,v,C,W,R,P,source,old=relations();signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));Q=NativeQuadraticFunctionField(E,E(t*t-4));lift=lambda c:NativeQuadraticFraction(Q,E(c),E.zero);R=[[lift(c)for c in row]for row in R];zero,one=Q.zero,Q.one;H,T,N=lift(E(h)),lift(E(t)),lift(n);xi=Q.generator;up=[zero,one,(-T+xi)/2,zero];um=[zero,one,(-T-xi)/2,zero];total=lambda v:sum(v,zero)
    def mu(x):return[[total(R[k][4*a+b]*x[b]for b in range(4))for a in range(4)]for k in range(6)]
    def det(M):
        out=zero
        for pm in itertools.permutations(range(len(M))):
            v=one
            for i,j in enumerate(pm):v*=M[i][j]
            out+=(-1 if sum(pm[i]>pm[j]for i in range(len(M))for j in range(i+1,len(M)))%2 else 1)*v
        return out
    def prim(values):
        old=[a for c in values for a in c.a.values+c.b.values];p,scale=primitive(dict(enumerate(old)),B);it=iter([p[i]for i in range(len(old))]);out=[NativeQuadraticFraction(Q,Element(E,[next(it)for _ in range(4)]),Element(E,[next(it)for _ in range(4)]))for c in values];return out,scale
    mm=[mu(up),mu(um)];chosen=None
    for hv,tv in[(2,3),(3,3),(4,3),(5,3),(469,3),(2,5),(3,5),(4,5)]:
        try:
            ff=Finite(E,hv,tv,1009,469);mats=[[[ff.element(c)for c in row]for row in M]for M in mm];rr=[]
            for mat in mats:
                ix=next((rows for rows in itertools.combinations(range(6),3)if ff.norm(ff.det([[mat[i][j]for j in[0,2,3]]for i in rows]))),None)
                if ix is None:break
                rr.append(ix)
            if len(rr)==2:chosen=ff,rr;break
        except AssertionError:continue
    assert chosen,'bounded declared proper finite pivot search';ff,rr=chosen;print('REMAINING_NIL_PIVOTS',ff.h,ff.t,rr,'seconds',time.monotonic()-start,flush=True);records=[];planes=[]
    def colmatrix(ann,x):return[[total(z[k]*total(R[k][4*a+b]*x[b]for b in range(4))for k in range(6))for a in range(4)]for z in ann]
    for name,parent,M,ix,sign in zip(['up','um'],[up,um],mm,rr,[1,-1]):
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));A=[[M[i][j]for j in[0,2,3]]for i in ix];dd=det(A);ann=[]
        for free in range(6):
            if free in ix:continue
            row=[zero]*6;row[free]=dd
            for j,index in enumerate(ix):AA=[r[:]for r in A];AA[j]=[M[free][k]for k in[0,2,3]];row[index]=-det(AA)
            ann.append(row)
        pp,scale=prim([c for row in ann for c in row]);ann=[pp[6*i:6*i+6]for i in range(3)];assert all(not total(row[k]*M[k][j]for k in range(6))for row in ann for j in range(4));print('EXACT_REMAINING_PRIMITIVE_NIL_ANN',name,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
        mat=[[total(z[k]*total(R[k][4*i+a]*parent[i]for i in range(4))for k in range(6))for a in range(4)]for z in ann];eta=None;formula=None
        for hc,hd,sgn in itertools.product([H,one/H],[H,one/H],[sign,-sign]):
            candidate=[one,zero,hc-N,hd*(T+sgn*xi)/2]
            valid=True
            for row in mat:
                value=ff.zero
                for a,b in zip(row,candidate):value=ff.add(value,ff.mul(ff.element(a),ff.element(b)))
                if value!=ff.zero:valid=False;break
            if valid:eta=candidate;formula={'c_h_power':1 if hc==H else-1,'d_h_power':1 if hd==H else-1,'xi_sign':sgn};break
        assert eta is not None,'declared8 canonical formula candidates';assert all(not total(a*b for a,b in zip(row,eta))for row in mat);print('EXACT_REMAINING_CANONICAL_NIL_PLANE',name,formula,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True)
        M2=colmatrix(ann,eta);chosen=None
        for i,j in itertools.combinations(range(3),2):
            df=ff.add(ff.mul(ff.element(M2[i][2]),ff.element(M2[j][3])),ff.neg(ff.mul(ff.element(M2[i][3]),ff.element(M2[j][2]))))
            if ff.norm(df):chosen=i,j;break
        assert chosen;i,j=chosen;d=M2[i][2]*M2[j][3]-M2[i][3]*M2[j][2];avec=[d,zero,-M2[i][0]*M2[j][3]+M2[i][3]*M2[j][0],-M2[i][2]*M2[j][0]+M2[i][0]*M2[j][2]];avec,scale=prim(avec);assert all(not total(a*b for a,b in zip(row,avec))for row in M2);print('EXACT_REMAINING_SECOND_NIL_PLANE',name,'seconds',time.monotonic()-start,'degrees',B.max_degrees,flush=True);planes.append((parent,eta,avec,ann));records.append({'nil':name,'canonical_formula':formula,'nil_minor_rows':list(ix),'second_colon_minor_rows':[i,j],'eta':[[[encode(a)for a in c.a.values],[encode(a)for a in c.b.values]]for c in eta],'a':[[[encode(a)for a in c.a.values],[encode(a)for a in c.b.values]]for c in avec]})
    for name,(parent,eta,avec,ann),(opposite,oeta,oavec,oann)in zip(['up','um'],planes,planes[::-1]):
        signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));mat=colmatrix(ann,avec);assert all(not total(a*b for a,b in zip(row,c))for row in mat for c in[opposite,oeta]);print('EXACT_REMAINING_FOUR_NIL_PLANE_CYCLE',name,'seconds',time.monotonic()-start,flush=True)
    report={'status':'EXACT_REMAINING_DIAGONAL_FOUR_NIL_PLANE_CYCLE_ONLY_NO_AS_CLAIM_YET','records':records,'proper_finite_base':{'p':ff.p,'h':ff.h,'t':ff.t,'i':ff.imag},'base_max_degrees':B.max_degrees,'base_products':B.multiplications};(ROOT/'work/first_I_diagonal_quadratic_mixed_direct_nil_planes_report.json').write_text(json.dumps(report,indent=2)+'\n');return B,E,Q,h,t,S,U,n,ii,R,W,P,planes,ff,report


if __name__=='__main__':
    start=time.monotonic()
    try:run()
    except Exception as e:(ROOT/'work/first_I_diagonal_quadratic_mixed_direct_nil_planes_STOP.json').write_text(json.dumps({'status':'REMAINING_DIRECT_NIL_PLANES_BOUNDED_STOP','seconds':time.monotonic()-start,'error':repr(e)},indent=2)+'\n');raise
