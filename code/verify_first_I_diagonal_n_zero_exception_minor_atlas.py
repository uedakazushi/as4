"""Fresh selected-minor replay proves all n0 source exceptions except T2.

600s whole,120s/2GiB per factor;actual prime-field matrices only.
Scalar irreducible factors have degree<=1600;no large-degree charzeroNF or
Dixon field computation is instantiated.Failed finite ranks are not bounds.
"""
import argparse,hashlib,itertools,json,resource,signal,time
import sympy as sp
from flint import fmpq,fmpz,fmpz_poly,nmod_poly,nmod_mat
from first_I_reflected_regular_points import ROOT,archive
from first_I_diagonal_original_finite_source import source
from first_I_diagonal_original_boundary_ranks import conditional_source
from fixed_certificate_archive import write_new_archive
INPUT='research_inputs/first_I_diagonal_n_zero_positive_exception_minor_atlas.json.gz'
CERT='certificates/first_I_diagonal_n_zero_all_closed_original_AS_except_T2.json.gz'


def replay_point(saved):
    for key,n in [('original1132',1132),('conditional471',471),('boundary330',330)]:
        proof=saved[key];assert proof['rank']==n and len(proof['monomial_row_indices'])==len(proof['source_column_indices'])==n
    p,t=saved['p'],saved['t'];raw,targets,mons,packed=source(p,0,t);O=saved['original1132'];assert O['packed_degree4_monomial_rows']==[sum(a<<(4*j)for j,a in enumerate(mons[i]))for i in O['monomial_row_indices']];d0=int(nmod_mat([[int(raw[j].get(mons[i],0))for j in O['source_column_indices']]for i in O['monomial_row_indices']],p).det());assert d0==O['determinant']and d0;B,Q,data,cm,P=conditional_source(p,0,t);C=saved['conditional471'];d1=int(nmod_mat([[int(data[j].get(cm[i],0))for j in C['source_column_indices']]for i in C['monomial_row_indices']],p).det());assert d1==C['determinant']and d1;R=saved['boundary330'];lam=saved['gamma_lambda'];assert lam in[0,1,2]and saved['gamma']=='u8+'+str(lam)+'u0';mons2=[tuple(w.count(j)for j in range(9))for w in itertools.combinations_with_replacement(range(9),2)];where={m:j for j,m in enumerate(mons2)};cols=[a*45+where[m]for a in range(15)for m in mons2 if not m[8]]+list(range(675,1170));assert R['full1170_source_column_indices']==[cols[j]for j in R['source_column_indices']];bm=[tuple(w.count(j)for j in range(8))for w in itertools.combinations_with_replacement(range(8),4)];dd=[]
    for j in R['full1170_source_column_indices']:
        q={}
        for m,c in data[j].items():a=list(m[:8]);a[0]+=m[8];key=tuple(a);q[key]=(q.get(key,0)+int(c)*pow(-lam,int(m[8]),p))%p
        dd.append(q)
    d2=int(nmod_mat([[q.get(bm[i],0)for q in dd]for i in R['monomial_row_indices']],p).det());assert d2==R['determinant']and d2;return[d0,d1,d2]


def compute():
    start=time.monotonic();resource.setrlimit(resource.RLIMIT_AS,(2*1024**3,2*1024**3));saved=archive(INPUT);exact=archive('certificates/first_I_diagonal_n_zero_original_polynomial_minors.json.gz');E=fmpz_poly([fmpz(c)for c in exact['all_nine_squarefree_support_integer_coefficients']]);T=fmpz_poly([0,1]);product=fmpz_poly([1]);results=[];cache={};unresolved=[];known=[]
    assert saved['processed']==saved['all_factor_count']==43
    for rec in saved['records']:
        assert time.monotonic()-start<600;signal.alarm(max(1,min(120,int(600-(time.monotonic()-start)))));q=fmpz_poly([fmpz(c)for c in rec['coefficients']]);fac=q.factor();assert len(fac[1])==1 and fac[1][0][1]==1 and fac[1][0][0].degree()==q.degree(),'exact QQ factor irreducibility required';assert q.degree()<=1600
        if q.degree()==1:
            root=-fmpq(q[0],q[1])
            if root in[0,1,-1,2,-2]:known.append({'factor_id':rec['factor_id'],'root':str(root),'proof':'t0,+/-2 outsidebase;+/-1 completed by theorem121 and actual originalt-sign generator symmetry.'});continue
        if q==T*T-2:unresolved.append({'factor_id':rec['factor_id'],'coefficients':rec['coefficients'],'scope':'T2 source complement remains OPEN;finite failures are not charzero upper bounds or NONAS.'});continue
        assert rec['status']=='POSITIVE_FACTOR_COVER';point=rec['proper_simple_place'];p=point['p'];a=point['t'];assert sp.isprime(p)and int(q[q.degree()])%p;nq=nmod_poly([int(c)%p for c in q.coeffs()],p);assert not nq(a)and nq.derivative()(a)and a and(a*a-4)%p;assert int(nq.derivative()(a))==point['actual_derivative_value'];actual=rec['actual_minors'];assert actual['p']==p and actual['t']==a and actual['n']==0;key=p,a,actual['gamma_lambda']
        if key in cache:assert actual==cache[key]['input'];dets=cache[key]['dets']
        else:dets=replay_point(actual);cache[key]={'input':actual,'dets':dets}
        product*=q;results.append({'factor_id':rec['factor_id'],'irreducible_primitive_polynomial':rec['coefficients'],'exact_QQ_factorization_irreducibility_checked':True,'proper_simple_place':point,'actual_source_minor_indices':actual,'fresh_actual_determinants':dets,'covers_every_charzero_conjugate_and_all_closed_extensions':True});print('PASS_N_ZERO_EXCEPTION_FACTOR',rec['factor_id'],'degree',q.degree(),'p,t',p,a,'minors',dets,flush=True)
    assert len(unresolved)==1 and len(known)==5 and len(results)==37;assert product*T*(T*T-1)*(T*T-4)*(T*T-2)==E;assert exact['actual_T_sign_original_generator_symmetry']['actual_P_joint_parity']==1;out={'status':'ALL_CLOSED_ORIGINAL_nZERO_MAIN_PUNIT_AS_CLASSIFICATION_EXCEPT_T2','base':'n0,t(T-4)!=0,T=t^2;T2 remains separate','all_37_irreducible_exception_factor_covers':results,'covered_exception_degree':product.degree(),'known_base_and_T1_factors':known,'unresolved_T2_factor':unresolved,'all_scalar_support_factorization_identity':'product37(t)*t*(t^2-1)*(t^2-4)*(t^2-2)=E(t),checked exactly;E is the proven941-degree squarefree support of allnine source minors.','proper_place_unit_argument':'Each displayed integer primitive q is irreducible overQQ by exactfactorization;its leadingcoefficient and allsource denominators are primeunits.A NONZERO actual selected determinant at a simple root modp proves that polynomialdeterminant is NONZERO in QQ[t]/q,therefore a unit at every charzero conjugate.No high-degreeNF arithmetic or finitezero upperbounds are used.The three newminoropens and variablegamma boundary give the same finiteflat24 and P-localized K12 proof as theorem122.','all_closed_classification_result':'For every n0,t(T-2)(T-4)!=0,all originalmainPunitcandidates are exactlytheconstructedindividualPunitpoints and allKoszulAS4,H=(1-z)^-4,bothNakayamasigns.At fixedt:6geometricpoints/1gradedclass per sign if(T-1)(T2-8T+25)(4T-7)=0,else12points/2classes;allAutGm,onlyidentityunipotent,centralizerGm.Fullbetween-parameter finite12matrixcriterion retained.','T2_scope':'Constructed12points atT2are allAS by theorem120,but originalexhaustion atT2 is NOT proved here.','pinned_inputs':{p:hashlib.sha256((ROOT/p).read_bytes()).hexdigest()for p in[INPUT,'certificates/first_I_diagonal_n_zero_original_polynomial_minors.json.gz','certificates/first_I_diagonal_n_zero_conditional_boundary_minors.json.gz','certificates/first_I_diagonal_n_zero_original_classification_open.json.gz','certificates/first_I_diagonal_n_zero_constructed_all_individual_Punit_AS.json.gz','certificates/first_I_diagonal_n0_t1_original_AS_classification.json.gz','code/first_I_diagonal_original_finite_source.py','code/first_I_diagonal_original_boundary_ranks.py']},'limits':['Only the originalmainPunit n0axis withT2removed is completed.','T2 originalsourceexhaustion,Pzero recognition,othercoefficients/forms and fullAS4remainOPEN.']};assert time.monotonic()-start<600;signal.alarm(0);print('PASS allclosed original n0Punit AS classification exceptT2','factors',len(results),'seconds',time.monotonic()-start,flush=True);return json.loads(json.dumps(out))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--generate',action='store_true');a=p.parse_args();out=compute()
    if a.generate:write_new_archive(ROOT/CERT,out)
    else:assert out==archive(CERT),'n0 allclosed exception atlas replay mismatch'
