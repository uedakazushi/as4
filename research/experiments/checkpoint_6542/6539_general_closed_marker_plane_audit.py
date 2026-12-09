from pathlib import Path
import json,sys,time
from flint import fmpq,fmpq_mpoly_ctx,fmpq_mpoly
sys.path.insert(0,str(Path.cwd()/'code'))
from first_I_double_cubic_simple_plane_all_closed import rebuild_simple_plane

started=time.monotonic();pc=fmpq_mpoly_ctx.get(('k','tau'));k,tau=pc.gens();z=pc.constant(0);o=pc.constant(1)
def allowed(p,factors):
    assert p;out=[]
    for f in factors:
        count=0
        while p.total_degree()>0 and p%f==z:p//=f;count+=1
        out.append(count)
    assert p.total_degree()==0,('UNACCOUNTED_PARAMETER_DIVISION',str(p))
    return out
class RF:
    def __init__(self,n=0,d=1):
        if isinstance(n,RF):self.n,self.d=n.n,n.d;return
        n=n if isinstance(n,fmpq_mpoly)else pc.constant(n);d=d if isinstance(d,fmpq_mpoly)else pc.constant(d);assert d
        g=n.gcd(d);n//=g;d//=g;co=d.leading_coefficient();self.n=n/co;self.d=d/co
    def __add__(a,b):b=RF(b);return RF(a.n*b.d+b.n*a.d,a.d*b.d)
    __radd__=__add__
    def __neg__(a):return RF(-a.n,a.d)
    def __sub__(a,b):return a+-RF(b)
    def __mul__(a,b):b=RF(b);return RF(a.n*b.n,a.d*b.d)
    __rmul__=__mul__
    def __bool__(a):return bool(a.n)
    def enc(a):return{'n':str(a.n),'d':str(a.d)}
def matrix(texts,count,prefix):
    ctx=fmpq_mpoly_ctx.get(tuple(prefix+str(i)for i in range(count))+('k','tau'));out=[]
    for text in texts:
        row=[z for _ in range(count)]
        for e,c in fmpq_mpoly(text,ctx).to_dict().items():
            assert sum(e[:count])==1;j=next(i for i in range(count)if e[i]);row[j]+=pc.from_dict({e[-2:]:c})
        out.append(row)
    return out
nine=json.load(open('work/5889_double_surface_conditional_model.json'));six=json.load(open('work/5906_conditional_six_free_model.json'));five=json.load(open('work/5936_five_after_quadric_K_model.json'));extra=json.load(open('work/5894_double_surface_conditional_source_report.json'));marker=json.load(open('work/5907_six_free_marker_tests.json'));checks=[]
for label,texts in [('nine',nine['parameter_contents']),('extra18',extra['extra_parameter_contents']),('six',six['removed_parameter_contents']),('five',five['parameter_contents']),('markers',marker['removed_parameter_contents'])]:
    for i,text in enumerate(texts):
        p=fmpq_mpoly(text,pc)
        if not p:checks.append({'model':label,'index':i,'zero_source_not_divided':True});continue
        powers=allowed(p,[k,tau]);checks.append({'model':label,'index':i,'k_tau_unit_powers':powers})
D9=fmpq_mpoly(nine['embedding_common_denominator'],pc);D6=fmpq_mpoly(six['common_D'],pc);D5=fmpq_mpoly(five['D'],pc);assert D9==k and D6==k and D5==k*(k+fmpq(1,2))
G9=matrix(nine['restricted12top_scaled'],9,'w');G6=matrix(six['images'],6,'v');G5=matrix(five['six_images'],5,'w')
for i,j in enumerate([0,1,3,4,5,6,8,9,11]):
    row=[a+2*b for a,b in zip(G9[0],G9[7])]if j==0 else G9[j]
    assert row==[D9 if i==h else z for h in range(9)]
for i,j in enumerate(six['free_indices']):assert G6[j]==[D6 if i==h else z for h in range(6)]
for i,j in enumerate(five['six_free']):assert G5[j]==[D5 if i==h else z for h in range(5)]
M=matrix(marker['marker_linears'],6,'v');Kdata=json.load(open('work/5935_six_marker_rank_one_pencil.json'))['K_coefficients'];K=[RF(fmpq_mpoly(d['n'],pc),fmpq_mpoly(d['d'],pc))for d in Kdata]
assert not(K[0]-1)
for a in K:allowed(a.d,[k,2*k+1])
assert all(not sum((K[j]*G5[j][h]for j in range(6)),RF())for h in range(5))
for j in range(6):assert not(K[j]-RF(3,4*(2*k+1))*(RF(M[0][j])+RF(M[1][j]-2*M[2][j],3*k*k)))
cols=[0,4,5];a,b,c=cols;minor=M[0][a]*(M[1][b]*M[2][c]-M[1][c]*M[2][b])-M[0][b]*(M[1][a]*M[2][c]-M[1][c]*M[2][a])+M[0][c]*(M[1][a]*M[2][b]-M[1][b]*M[2][a]);assert minor==-192*k**3
literal=rebuild_simple_plane(Path.cwd());Pi=[];plane_units=[]
for i,row in enumerate(literal):
    rr=[]
    for j,d in enumerate(row):
        n,den=fmpq_mpoly(d['n'],pc),fmpq_mpoly(d['d'],pc);powers=allowed(den,[k,k-1,k+1,tau,tau-4]);plane_units.append({'row':i,'col':j,'unit_powers':powers});rr.append(RF(n,den))
    Pi.append(rr)
for i,j in enumerate([4,5,11]):assert all(not(Pi[j][h]-int(i==h))for h in range(3))
Pi9=[[a+2*b for a,b in zip(Pi[0],Pi[7])]]+[Pi[j]for j in[1,3,4,5,6,8,9,11]];Pi6=[Pi9[j]for j in six['free_indices']]
for i,j in enumerate([3,4,8]):assert all(not(Pi9[j][h]-int(i==h))for h in range(3))
assert all(not(sum((RF(G9[i][j])*Pi9[j][h]for j in range(9)),RF())-RF(D9)*Pi[i][h])for i in range(12)for h in range(3))
assert all(not(sum((RF(G6[i][j])*Pi6[j][h]for j in range(6)),RF())-RF(D6)*Pi9[i][h])for i in range(9)for h in range(3))
assert all(not sum((RF(M[i][j])*Pi6[j][h]for j in range(6)),RF())for i in range(3)for h in range(3))
r={'status':'PASS_ALL_CLOSED_BIVARIATE_FLAT_SIX_MARKER_KERNEL_EQUALS_ORIGINAL_AS_EXCLUDED_PLANE_ON_DECLARED_BASE','declared_base':'k*tau*(k^2-1)*(tau-4) !=0; additionally 2*k+1!=0 to use normalized K and full five-kernel chart','all_removed_contents_only_k_tau_units':checks,'D9':str(D9),'D6':str(D6),'D5':str(D5),'all_free_coordinate_blocks_are_D_times_identity':True,'normalized_K_v0_coefficient_one':True,'K_equals_three_over_four_two_k_plus_one_times_marker_combination':True,'marker_rank3_minor_columns':cols,'marker_rank3_minor':str(minor),'parent_plane_original_Z4_Z5_Z11_identity':True,'nine_plane_rows348_identity':True,'G9_Pi9_equals_k_Pi_all36components':True,'G6_Pi6_equals_k_Pi9_all27components':True,'markers_Pi6_zero_all9components':True,'plane_denominator_unit_checks':plane_units,'six_plane_frame':[[a.enc()for a in row]for row in Pi6],'scope':'Closed plane equality only. Original candidate containment in fixed six frame and K necessity are separate obligations; do not infer across rankdrop of A rows.','seconds':time.monotonic()-started}
Path('work/6539_general_closed_marker_plane_audit.json').write_text(json.dumps(r,indent=2)+'\n');print(r['status'],r['seconds'],flush=True)
