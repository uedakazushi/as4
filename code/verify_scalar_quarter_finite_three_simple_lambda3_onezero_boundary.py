"""Assemble the entire onezero regular classification with pointwise curve swap."""
import hashlib,json,time
from pathlib import Path
import sympy as s
from scalar_quarter_finite_three_model import build_model
from scalar_quarter_finite_three_simple_lambda3_onezero_model import cross_kernel_atlas
ROOT=Path(__file__).resolve().parents[1];start=time.monotonic();D=build_model(True,'simple3_lambda3');v=D['symbols'];Z=D['frame'];r,ell,u=s.symbols('r ell u')
piv=Z.T.rref()[1];ZI=Z[list(piv),:].inv();left=s.Matrix(12,16,lambda j,k:ZI[j,piv.index(k)]if k in piv else 0)
G=s.eye(4);G[1,1]=G[2,2]=0;G[1,2]=G[2,1]=1;T=left*s.kronecker_product(G,G)*Z
assert Z*T==s.kronecker_product(G,G)*Z and G*G==s.eye(4)
CC=T*D['matrix']*T.T;images=[s.expand(CC[j,k])for j,k in D['free_pairs']];su=dict(zip(v,images))
assert (CC-D['matrix'].subs(su,simultaneous=True)).applyfunc(s.expand)==s.zeros(12)
assert [images[j]for j in(0,1,6)]==[-v[0],v[6],v[1]]
atlas=cross_kernel_atlas(D);raw_cross=[[q.as_expr()for q in row]for row in __import__('scalar_quarter_finite_three_simple_lambda3_onezero_model').build_onezero_model(D,solve_high=False)['cross']]
normalized={v[j]:images[j]/r for j in(2,3,4,5,7,8,9,10,13)}
new_cross=[[s.cancel(q.subs(r,1/r).subs(normalized,simultaneous=True).subs(atlas['finite']['images'],simultaneous=True))for q in row]for row in raw_cross]
assert all(not s.cancel(ell*b-a)for a,b in zip(*new_cross))
E1=r*r+ell*ell+2*ell;E2=(2*ell+1)*r*r+ell*ell
assert not s.cancel(E1.subs({r:1/r,ell:1/ell},simultaneous=True)-E2/(r*r*ell*ell))
assert not s.cancel(E2.subs({r:1/r,ell:1/ell},simultaneous=True)-E1/(r*r*ell*ell))
param={r:2*u/(1+u*u),ell:-2*u*u/(1+u*u)}
assert not s.cancel(E1.subs(param,simultaneous=True));assert not s.cancel((-ell/r).subs(param,simultaneous=True)-u)
assert s.factor((ell-r).subs(param,simultaneous=True))==-2*u*(u+1)/(u*u+1)

names=['atlas','unit_charts','finite_eliminant','curve_cover','curve_growth','Fzero_cover','Fzero_growth','corner_cover','corner_regular']
dependencies=[]
def script_hashes(value):
    if isinstance(value,dict):
        if 'script'in value and'script_sha256'in value:
            assert hashlib.sha256((ROOT/value['script']).read_bytes()).hexdigest()==value['script_sha256'],value['script']
        for item in value.values():script_hashes(item)
    elif isinstance(value,list):
        for item in value:script_hashes(item)
for name in names:
    path=ROOT/'certificates'/('scalar_quarter_finite_three_simple_lambda3_onezero_'+name+'_certificate.json');rec=json.loads(path.read_text());assert rec['status']=='PASS',name;script_hashes(rec)
    dependencies.append({'case':name,'certificate':str(path.relative_to(ROOT)),'sha256':hashlib.sha256(path.read_bytes()).hexdigest()})
report={'status':'PASS','scope':'Exactlyonezeroamonglowv0,v1,v6:allASregularcandidatesarethealreadyprovedcornerfamilyu*(4u²+1)!=0;allfibersKoszulAS4,fullisouprime=+-u,allgradedAutGm.','bc_action_all_primitive_coefficients_checked':list(map(str,images)),'pointwise_cross_slope_action':'rprime=1/r,ellprime=1/ell,verifiedallsixtwo-rowidentitieswithoutdividinganycrossentry','second_conic_exchange_all_parameters':True,'coverage_argument':'FourunitcasesleaveFnonzerofinitethreecurvesandFzerofinite/infinity/corner.Lineandconic1fullcoverandgrowth;ell!=0onallthreecurvesallowsbcconicexchange.FzerootherchartsallH5>=59.TheonlyremainingrankdropcornerisfullyregularwithcompleteisoAut.','dependencies':dependencies,'limitations':['Lowopeneveryfiberregularityandglobalclassificationremainopen.','Independent audit pending;novelty unsearched;finite-three30/31.'],'elapsed_seconds':time.monotonic()-start}
(ROOT/'certificates/scalar_quarter_finite_three_simple_lambda3_onezero_boundary_certificate.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS:completeonezeroboundaryregularclassificationwithallparametercovers',flush=True)
