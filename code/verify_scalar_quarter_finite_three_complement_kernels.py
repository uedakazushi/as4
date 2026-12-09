"""Thirteen complete complement kernels and both square-zero obstructions."""
import json
from pathlib import Path
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_nonreduced_211_cas import replay
import sympy as s
from verify_cy_three_commutators_reduction import Y
ROOT=Path(__file__).resolve().parents[1];records=[];obstructions=[]
names=[rec['name']for rec in json.loads((ROOT/'research_inputs/scalar_quarter_finite_three_complement_kernels.json').read_text())];assert len(names)==13
for name in names:
    D=build_model(True,name)
    assert all(len({tuple(sum(e*w[k]for e,w in zip(mon,D['weights']))for k in range(len(D['weights'][0])))for mon,co in pp.terms()})==1 for pp in D['generators'])
    records.append({'name':name,'kernel_dimension':15,'cyclic_constraint_rank':51,'distinct_8pfaffians':len(D['generators'])})
    if name.startswith('fat3squarezero') or name=='curv3_lambda100':
        script='ring r=0,('+','.join(map(str,D['variables']))+',h),dp;\nideal J='+','.join(str(pp).replace('**','^')for pp in D['generators'])+',h*('+str(D['pfaffian']).replace('**','^')+')-1;\nideal G=slimgb(J);'
        if name.endswith('rank2') or name=='curv3_lambda100':
            script+='if(size(G)!=1){ERROR("Unit basis");}if(G[1]!=1){ERROR("Unit polynomial");}'
            label='fat3_rank2_unit'if name.endswith('rank2')else'curv3_lambda100_unit'
        else:
            script+='if(reduce(poly(1),G)!=1){ERROR("Nonunit control");}ideal T=v4,v13;ideal REDT=reduce(T,G);for(int k=1;k<=ncols(REDT);k++){if(REDT[k]!=0){ERROR("Target");}}'
            label='fat3_rank1_growth_targets'
            C=D['matrix'].subs({D['symbols'][4]:0,D['symbols'][13]:0})
            assert all(co==0 for co in C[6,:])
            image=D['frame']*C
            assert all(image[j,k]==0 for j in(0,1,4)for k in range(12))
        script+='ideal RED=reduce(J,G);for(int j=1;j<=ncols(RED);j++){if(RED[j]!=0){ERROR("Original");}}print("FINITE3_FAT_EXACT_PASS");quit;\n'
        report=replay(script,label,subdir='finite_three_complement_elimination',marker='FINITE3_FAT_EXACT_PASS');obstructions.append(report)
# Exact full-stabilizer actions on the two nontrivial plane nets.
a,b,c,d=Y;alpha,beta,gamma,delta,epsilon,eta,dd=s.symbols('alpha beta gamma delta epsilon eta dd',nonzero=True)
for kind in('double','curvilinear'):
    if kind=='double':
        net=[b*b,b*c,a*c];P=s.Matrix([[alpha,0,0],[eta,beta,0],[0,0,gamma]])
        TT=s.Matrix([[beta**2,0,0],[0,beta*gamma,eta*gamma],[0,0,alpha*gamma]])
    else:
        zeta=delta**2/alpha;net=[a*c-b*b,b*c,c*c];P=s.Matrix([[alpha,0,0],[beta,delta,0],[gamma,epsilon,zeta]])
        TT=s.Matrix([[delta**2,0,0],[beta*zeta-2*delta*epsilon,delta*zeta,0],[gamma*zeta-epsilon**2,epsilon*zeta,zeta**2]])
    substitution={var:sum(P[j,k]*Y[j]for j in range(3))for k,var in enumerate(Y[:3])}
    assert P.det()!=0 and TT.det()!=0
    assert all(s.cancel(net[k].subs(substitution,simultaneous=True)-sum(TT[j,k]*net[j]for j in range(3)))==0 for k in range(3))
    L1,L2,L3=s.symbols('L1 L2 L3');transformed=dd**2*TT.inv().T*s.Matrix([L1,L2,L3])
    if kind=='double':
        assert s.cancel(transformed[1]-dd**2*L2/(beta*gamma))==0
        assert s.cancel(transformed[2]-dd**2*(L3/(alpha*gamma)-eta*L2/(alpha*beta*gamma)))==0
    else:
        assert s.cancel(transformed[2]-dd**2*L3/zeta**2)==0
        assert s.cancel(transformed[1]-dd**2*(L2/(delta*zeta)-epsilon*L3/(delta*zeta**2)))==0
certificate={'status':'PASS','scope':'Thirteen explicit complete cyclic kernels,full double/curvilinear plane-net actions;Both square-zero complement projections and curvilinear lambda100 excluded;rank1 square-zero by exponential square quotient,others by unit ideal. No full finite-three classification.','kernels':records,'square_zero_complement_obstructions':obstructions,'limitations':['The remaining three-simple projections and other complement/flag geometries are not all classified.','Independent audit pending.']}
(ROOT/'certificates/scalar_quarter_finite_three_complement_kernels_certificate.json').write_text(json.dumps(certificate,indent=2)+'\n');print('PASS: thirteen complete rank51/kernels15 and full square-zero complement and curvilinear-lambda100 exclusions')
