"""Positive tropical upper bound for a polynomial determinant.

Assignment is only discovery;acceptance checks every degree inequality and
an actual nonzero permutation achieving the bound.No polynomial division.
120s/2GiB are imposed by callers;source orders<=1365,entrydegree<=100.
"""


def degree_bound(M):
    n=len(M);assert 1<=n<=1365;absent=1000000;cost=[]
    for row in M:
        assert all(0<=q.degree()<=100 for q in row.values());cost.append([-row[j].degree()if j in row else absent for j in range(n)])
    u=[0]*(n+1);v=[0]*(n+1);p=[0]*(n+1);way=[0]*(n+1)
    for i in range(1,n+1):
        p[0]=i;j0=0;minimum=[absent]*(n+1);used=[False]*(n+1)
        while True:
            used[j0]=True;i0=p[j0];delta=absent;j1=0
            for j in range(1,n+1):
                if used[j]:continue
                cur=cost[i0-1][j-1]-u[i0]-v[j]
                if cur<minimum[j]:minimum[j]=cur;way[j]=j0
                if minimum[j]<delta:delta=minimum[j];j1=j
            assert j1 and delta<absent
            for j in range(n+1):
                if used[j]:u[p[j]]+=delta;v[j]-=delta
                else:minimum[j]-=delta
            j0=j1
            if not p[j0]:break
        while True:
            j1=way[j0];p[j0]=p[j1];j0=j1
            if j0==0:break
    rp=[-x for x in u[1:]];cp=[-x for x in v[1:]];matching=[p[j+1]-1 for j in range(n)];bound=sum(rp)+sum(cp);assert sorted(matching)==list(range(n));assert all(j in M[i]for j,i in enumerate(matching));assert sum(M[i][j].degree()for j,i in enumerate(matching))==bound;assert all(rp[i]+cp[j]>=q.degree()for i,row in enumerate(M)for j,q in row.items());return {'row_degree_potentials':rp,'column_degree_potentials':cp,'nonzero_matching_column_to_row':matching,'proved_determinant_degree_bound':bound,'all_entry_degree_inequalities_checked':True,'matching_attains_bound':True}
