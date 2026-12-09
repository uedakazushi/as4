#!/usr/bin/env python3
"""Exact new P=0/rankU4 chart from the ORIGINAL global12x12 numerator.
Universal Schur/Pf4 identities plus all66 original literal entries;no P inverse.
Whole300s,source polynomial terms500000,finite nonvacuity search30s/5000 points.
"""
import argparse,hashlib,itertools,json,math,signal,time
from functools import cache
from flint import fmpq_mpoly_ctx,fmpq_mpoly,fmpz_mpoly_ctx,nmod_mat,fmpq_mat
import sympy as s
from first_I_reflected_regular_points import ROOT,archive
from fixed_certificate_archive import write_new_archive
CERT='certificates/first_I_Pzero_rank4_chart.json.gz'
SOURCE='research_inputs/scalar_quarter_two_point_balanced_nondeg_form_I_generic_three_parameter_AS_family.json'
LITERAL='certificates/first_I_rank_two_chart.json'


def pf(M,one):
    @cache
    def rec(ids):
        if not ids:return one
        a=ids[0];return sum(((-1)**(j+1)*M[a][ids[j]]*rec(ids[1:j]+ids[j+1:])for j in range(1,len(ids))),one*0)
    return rec(tuple(range(len(M))))


def universal():
    N=8;M=[[s.Integer(0)for j in range(N)]for i in range(N)]
    for i,j in itertools.combinations(range(N),2):M[i][j]=s.Symbol(f'a{i}_{j}');M[j][i]=-M[i][j]
    A=[line[:4]for line in M[:4]];q=s.expand(pf(A,s.Integer(1)));D=[[s.Integer(0)for j in range(4)]for i in range(4)]
    for i,j in itertools.combinations(range(4),2):
        keep=[k for k in range(4)if k not in[i,j]];D[i][j]=(-1)**(i+j)*pf([[A[a][b]for b in keep]for a in keep],s.Integer(1));D[j][i]=-D[i][j]
    for i in range(4):
        for j in range(4):assert s.expand(sum(A[i][a]*D[a][j]for a in range(4))-(q if i==j else 0))==0
    Z=[[s.Integer(0)for j in range(4)]for i in range(4)]
    for i,j in itertools.combinations(range(4),2):Z[i][j]=s.expand(q*M[4+i][4+j]+sum(M[a][4+i]*D[a][b]*M[b][4+j]for a in range(4)for b in range(4)));Z[j][i]=-Z[i][j]
    assert s.expand(pf(Z,s.Integer(1))-q*pf(M,s.Integer(1)))==0
    P6=pf([[M[i][j]for j in range(6)]for i in range(6)],s.Integer(1));assert s.expand(P6-Z[0][1])==0
    bad=[[v for v in line]for line in Z]
    bad[0][1]=q*M[4][5]-sum(M[a][4]*D[a][b]*M[b][5]for a in range(4)for b in range(4));bad[1][0]=-bad[0][1]
    assert s.expand(pf(bad,s.Integer(1))-q*pf(M,s.Integer(1)))!=0
    return {'all16_A_times_coadjugate_coefficients_exact':True,'universal_Pf4_Z_equals_q_Pf8_Phi':True,'universal_selected_P6_equals_Z45':True,'actual_wrong_Schur_sign_rejected':True}


def compute():
    start=time.monotonic();scratch=ROOT/'work/first_I_Pzero_rank4_chart';scratch.mkdir(exist_ok=True)
    def expired(a,b):raise TimeoutError('300-second Pzero rank4 source chart')
    signal.signal(signal.SIGALRM,expired);signal.alarm(300)
    checks=universal();old=archive(LITERAL)
    for p,d in old['inputs'].items():assert hashlib.sha256((ROOT/p).read_bytes()).hexdigest()==d
    original=archive(SOURCE);raw=original['global_kernel_numerator'];assert len(raw)==66 and all(len(row)==12 for row in raw);qc=fmpq_mpoly_ctx.get(('x','y','t'));coefs=[[fmpq_mpoly(text,qc)for text in row]for row in raw]
    denominator=math.lcm(*(int(c.denominator)for row in coefs for p in row for c in p.coeffs()));power=max((int(a)+2*int(b)for row in coefs for p in row for(a,b,t)in p.to_dict()),default=0)
    ctx=fmpz_mpoly_ctx.get(('r','t')+tuple('v'+str(i)for i in range(12)));r,t,*v=ctx.gens();X=r**3+2;Y=2*r**3+1;Phi=[[ctx.constant(0)for j in range(12)]for i in range(12)];uppers={};total=0
    sr,st=s.symbols('r t');sv=s.symbols('v0:12');variables=(sr,st)+sv;locals={'r':sr,'t':st,**{str(a):a for a in sv}}
    for (i,j),row in zip(itertools.combinations(range(12),2),coefs):
        value=ctx.constant(0)
        for k,p in enumerate(row):
            for(a,b,c),co in p.to_dict().items():value+=int(co*denominator)*r**(power-a-2*b)*X**a*Y**b*t**c*v[k]
        literal=s.Poly(s.expand(denominator*sr**power*s.sympify(old['Phi'][f'{i},{j}'],locals=locals)),*variables);dd={tuple(map(int,e)):int(c)for e,c in literal.terms()};assert value==ctx.from_dict(dd),'all66 literal entries must equal ORIGINAL kernel before P inversion'
        assert all(sum(e[2:])==1 for e in value.to_dict());Phi[i][j]=value;Phi[j][i]=-value;uppers[f'{i},{j}']=str(value);total+=len(value);assert total<=500000
    A=[line[:4]for line in Phi[:4]];one=ctx.constant(1);q=pf(A,one);P=pf([line[:6]for line in Phi[:6]],one);assert q and P
    D=[[ctx.constant(0)for j in range(4)]for i in range(4)]
    for i,j in itertools.combinations(range(4),2):
        keep=[k for k in range(4)if k not in[i,j]];D[i][j]=(-1)**(i+j)*pf([[A[a][b]for b in keep]for a in keep],one);D[j][i]=-D[i][j]
    for i in range(4):
        for j in range(4):assert sum((A[i][a]*D[a][j]for a in range(4)),ctx.constant(0))==(q if i==j else ctx.constant(0))
    z45=q*Phi[4][5]+sum((Phi[a][4]*D[a][b]*Phi[b][5]for a in range(4)for b in range(4)),ctx.constant(0));assert z45==P
    slp={f'{i},{j}':{'q_times_Phi':[i,j],'cross_terms':[[a,b,a,i,b,j]for a in range(4)for b in range(4)if D[a][b]and Phi[a][i]and Phi[b][j]]}for i,j in itertools.combinations(range(4,12),2)};assert len(slp)==28
    # The universal identity applies to all70 choices;do not expand their
    # potentially huge literal sextics. SLP is a complete exact input.
    all70=[list(ids)for ids in itertools.combinations(range(4,12),4)];assert len(all70)==70
    pins=[SOURCE,LITERAL,'certificates/finite_cubic_descent.json','code/verify_first_I_rank_two_chart.py'];result={'status':'EXACT_ORIGINAL_PZERO_RANKU4_Q_UNIT_SCHUR8_RANK2_CHART',
        'original_phi_source':SOURCE,'original_parameter_variables':[str(a)for a in sv],'uniform_unit_scaling':{'integer':denominator,'r_power':power},'actual_scaled_Phi_upper':uppers,'actual_q_Pf4':str(q),'actual_P_Pf6':str(P),'actual_coadjugate4':[[str(c)for c in row]for row in D],
        'literal_Z_straight_line_components':slp,'Z_definition':'Z_ij=q*Phi_ij+sum(Phi_ai*D_ab*Phi_bj,a,b<4)','all70_four_index_equations':all70,'all66_original_global_numerator_entries_exact':True,'actual_all16_A_times_D_entries_exact':True,'actual_P_equals_Z45_exact':True,'universal_exact_checks':checks,
        'source_polynomial_terms_total':total,'pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in pins},
        'proof_logic':['Before P inversion,the original Phi differs from the displayed scaled Phi only by the parameter unit integer*r^power. No P-unit-only Q15 or three-linear consequence is imposed.','After q=Pf(Phi[0,1,2,3]) is inverted,block congruence gives A4 direct-sum Z/q. Its Pf8 ideal is exactly the Pf4 ideal of Z. Universal Pf4(Z_I)=q*Pf8(Phi_[0..3]+I) provides the reverse generators.','The original selected P=Pf(Phi[0..5]) equals Z45 as an exact polynomial. Hence (P,Pf8Phi)=(Z45,all70Pf4Z) after q inversion,over arbitrary base change.','On fields,rankPhi=6 is equivalent to rankZ=2;rankU=4 is imposed by all upper-Sym6 Pf6=0 plus q unit. Nonzero entries of Z give27 further rank2 pivot charts since Z45=0.','All15 principal4-Pfaffian choices cover rankU4. The index permutations express coordinate charts,not unproved original-generator automorphisms.'],
        'limits':['This is a structural reduction for P=0 andrankU4,not AS exclusion or sufficiency.','rankU2/0,q=0 charts,all candidate equations beyond the original Pfaffians and fullAS4 remain open.','All70 literal identities follow by verified universal polynomial substitution;they are not independently expanded into sextics here.']}
    signal.alarm(0);assert time.monotonic()-start<300;(scratch/'report.json').write_text(json.dumps(result,indent=2)+'\n');print(result['status'],'source_terms',total,'seconds',time.monotonic()-start,flush=True);return result

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--generate',action='store_true');a=ap.parse_args();result=compute()
    if a.generate:write_new_archive(ROOT/CERT,result)
    else:assert result==archive(CERT),'Pzero rank4 original-chart replay mismatch'
