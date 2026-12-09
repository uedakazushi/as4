import json,sys,time
from pathlib import Path
from itertools import combinations,product
import sympy as s
from sympy.polys.matrices import DomainMatrix
from verify_cy_three_commutators_reduction import tensor_quad,Y
from verify_scalar_large_commutators import K as wedges
ROOT=Path(__file__).resolve().parents[1]

def verify_family(name):
    start=time.monotonic();rec=next(r for r in json.loads((ROOT/'research_inputs/scalar_quarter_finite_four_projection_kernels.json').read_text())if r['name']=='curvilinear211');N=s.Matrix([[s.Rational(c)for c in row]for row in rec['kernel']]);piv=N.T.rref()[1];N=N*N[list(piv),:].inv();v=[s.Integer(0)]*18
    if name.startswith('v9'):
     a,b=s.symbols('alpha beta');parameters=(a,b);sign=1 if name.endswith('plus')else-1
     values={4:1,5:sign*s.I/2,8:1,9:1,10:-sign*s.I/2,11:1,13:a,14:sign*s.I/2,15:-sign*s.I,17:b}
    else:
     z,L,M,T=s.symbols('z L M T');parameters=(z,L,M,T);sign=1 if name.endswith('plus')else-1;k=2*sign*s.I;x=k*z/2+k/4-s.Rational(1,2);y=k*z
     values={4:1,5:s.cancel((y-2*x-1)/2),8:2+2*x-y+2*z,10:x,11:y,14:z,15:L,16:M,17:T}
    for j,c in values.items():v[j]=s.sympify(c)
    C=s.zeros(12)
    for(a,b),co in zip(combinations(range(12),2),N*s.Matrix(v)):C[a,b]=co;C[b,a]=-co
    Z=s.Matrix.hstack(*[tensor_quad(s.sympify(q,locals=dict(zip('abcd',Y))))for q in rec['quadrics']],*[s.I*w for w in wedges]);inv=C[:6,:6].inv();assert(C[6:,6:]-C[6:,:6]*inv*C[:6,6:]).applyfunc(s.cancel)==s.zeros(6)
    R=(Z*C[:,:6]*inv).applyfunc(s.cancel);field=s.QQ_I.frac_field(*parameters);rows=[]
    for side in (0,1):
     for j in range(6):
      for a in range(4):
       row=[field.zero]*64
       for b,c in product(range(4),repeat=2):
        co=R[4*b+c,j]
        if co:
         w=(a,b,c)if side==0 else(b,c,a);row[16*w[0]+4*w[1]+w[2]]=field.from_sympy(co)
       rows.append(row)
    DM=DomainMatrix(rows,(48,64),field);print('MATRIX_READY',name,time.monotonic()-start,flush=True);echelon,cols=DM.rref();rank=len(cols);print('GENERIC_RANK',rank,'A3_DIM',64-rank,'SECONDS',time.monotonic()-start,flush=True)
    B=echelon.extract(list(range(rank)),list(range(64)));A=DM.extract(list(range(48)),list(cols));assert(DM-A*B).is_zero_matrix
    report={'family':name,'parameters':list(map(str,parameters)),'generic_cubic_relation_rank':rank,'uniform_cubic_dimension_lower_bound':64-rank,'exact_rational_factorization_identity':True,'argument':'The exact rational-function factorization proves that every(rank+1)-minor is the zero rational function;after clearing only denominators of the original relation matrix,the polynomial identities persist at every allowed specialization.','coordinates':[str(c)for c in v],'original_relation_denominators':sorted(set(str(s.factor(co.as_numer_denom()[1]))for co in R)),'seconds':time.monotonic()-start};assert rank<=42
    return report

if __name__=="__main__":
    reports=[verify_family(name)for name in ("v9_plus","v9_minus","line_plus","line_minus")]
    (ROOT/"certificates/scalar_quarter_nonreduced_211_cubic_obstructions_certificate.json").write_text(json.dumps({"status":"PASS","families":reports,"scope":"Four explicit candidate families;each has A3 dimension at least22 at all allowed parameter values.","limitations":["Coverage of the entire projection must be established separately.","Independent audit and global classification remain open."]},indent=2)+"\n")
    print("PASS: four uniform nonreduced2+1+1 cubic obstructions;every fiber has A3>=22")
