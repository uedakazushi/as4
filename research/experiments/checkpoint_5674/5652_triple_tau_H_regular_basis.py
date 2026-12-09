from pathlib import Path
import json,sys,time
sys.path.insert(0,'code')
from flint import fmpq,fmpq_poly
from exact_gaussian_multivariate_function import GaussianMultivariateFunctionField,GaussianMultivariateFraction
import sympy as s
st=time.monotonic();F=GaussianMultivariateFunctionField(s.Symbol('tau'));fc=F.context;fz,fo=F.zero,F.one
lit=json.load(open('work/5620_triple_tau_rational_reconstruction.json'))['linear_forms']
def pol(cs):return fc.from_dict({(j,):fmpq(c)for j,c in enumerate(cs)if fmpq(c)})
L=[[GaussianMultivariateFraction(F,pol(v['n']),fc.constant(0),pol(v['d']),True)for v in row]for row in lit]
B=[row[:]for row in L];T=[[fo if i==j else fz for j in range(6)]for i in range(6)]
H=fmpq_poly([-312,-106,61])
def uni(p):return fmpq_poly([p.to_dict().get((j,),0)for j in range(max(0,int(p.degrees()[0]))+1)])
def valpoly(p):
    assert p
    count=0
    while True:
        q,r=divmod(p,H)
        if r:return count
        p=q;count+=1
def val(v):return valpoly(uni(v.real))-valpoly(uni(v.den)) if v else 99999
piv=[];steps=[]
for k in range(6):
    v,i,j=min((val(B[i][j]),i,j)for i in range(k,6)for j in range(12)if j not in piv)
    assert v<99999
    B[k],B[i]=B[i],B[k];T[k],T[i]=T[i],T[k]
    u=B[k][j];B[k]=[x/u for x in B[k]];T[k]=[x/u for x in T[k]]
    for i in range(6):
        if i==k:continue
        c=B[i][j]
        if c:
            B[i]=[x-c*y for x,y in zip(B[i],B[k])];T[i]=[x-c*y for x,y in zip(T[i],T[k])]
    piv.append(j);steps.append({'column':j,'pivot_H_valuation':v})
assert all(B[i][j]==int(i==k)for k,j in enumerate(piv)for i in range(6))
assert all(val(x)>=0 for row in B for x in row)
assert all(sum((T[i][j]*L[j][k]for j in range(6)),fz)==B[i][k]for i in range(6)for k in range(12))
enc=lambda v:{'n':list(map(str,uni(v.real).coeffs())),'d':list(map(str,uni(v.den).coeffs()))}
den=fmpq_poly([1])
for row in B:
    for v in row:
        d=uni(v.den);den=(den//den.gcd(d))*d
report={'status':'PASS_EXACT_H_REGULAR_ROW_BASIS_NOT_YET_SOURCE_MEMBERSHIP','linear_forms':[[enc(v)for v in row]for row in B],'row_transform':[[enc(v)for v in row]for row in T],'pivot_columns':piv,'steps':steps,'denominator_coefficients':list(map(str,den.coeffs())),'H_denominator_gcd_degree':den.gcd(H).degree(),'seconds':time.monotonic()-st}
assert report['H_denominator_gcd_degree']==0
Path('work/5652_triple_tau_H_regular_basis.json').write_text(json.dumps(report,indent=2)+'\n')
print(report['status'],'pivots',piv,'denominator',str(den),'steps',steps,'seconds',report['seconds'],flush=True)
