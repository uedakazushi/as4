"""16-by-6 relation matrices for the two semisimple (2,2) eta tables.

Rows: ordered words in (x,y,p,q)=(0,1,2,3); columns: (a,b,c,d,e,f).
The eta table is multiplication in the quadratic dual, so its transpose
coefficient rows are precisely the primal relation-space inclusion.
"""
import sympy as s


def common(C):
    C=s.sympify(C)
    R=s.zeros(16,6)
    for i,j,column,value in [(0,1,0,1),(3,2,0,1),(1,0,1,1),(2,3,1,1),
                             (0,3,2,1),(1,2,2,-1/C),(3,0,3,1),(2,1,3,1/C)]:
        R[4*i+j,column]=value
    return R


def first_table(xratio,yratio,lam,alpha,gamma,C):
    """xratio=u/t, yratio=v/t; require lambda*C*(1-xratio*yratio)!=0,
    alpha*gamma=1+lambda^2. Alpha or gamma may vanish.
    """
    xratio,yratio,lam,alpha,gamma,C=map(s.sympify,(xratio,yratio,lam,alpha,gamma,C))
    R=common(C)
    for i,j,ab,col,e,f in [(0,2,xratio,0,1-lam,alpha),
                           (2,0,xratio,1,1+lam,-alpha),
                           (1,3,yratio,1,gamma,1-lam),
                           (3,1,yratio,0,-gamma,1+lam)]:
        R[4*i+j,col]=ab
        R[4*i+j,4]=e
        R[4*i+j,5]=f
    return R


def second_table(u,v,A,C):
    """The entire t=0 table; require u*v*C!=0, with A unrestricted."""
    u,v,A,C=map(s.sympify,(u,v,A,C))
    R=common(C)
    R[2,4]=1
    R[8,5]=1
    R[7,0]=1/u
    R[7,1]=-A*v/u**2
    R[7,5]=v/u
    R[13,0]=-A*v/u**2
    R[13,1]=-1/u
    R[13,4]=v/u
    return R


def right_twist(R,H):
    return s.kronecker_product(s.eye(4),s.Matrix(H).inv())*R


def pure_projection_ranks(R):
    sym=s.zeros(10,16)
    alt=s.zeros(6,16)
    a=b=0
    for i in range(4):
        for j in range(i,4):
            sym[a,4*i+j]=1
            if i!=j: sym[a,4*j+i]=1
            a+=1
        for j in range(i+1,4):
            alt[b,4*i+j]=1
            alt[b,4*j+i]=-1
            b+=1
    return {'symmetric_projection_rank':(sym*R).rank(),
            'alternating_projection_rank':(alt*R).rank(),
            'pure_alternating_dimension':6-(sym*R).rank(),
            'pure_symmetric_dimension':6-(alt*R).rank()}


def chart(matrix, pivot_rows):
    return matrix*matrix.extract(pivot_rows, range(6)).inv()


def zero(matrix):
    return all(s.cancel(entry) == 0 for entry in matrix)
