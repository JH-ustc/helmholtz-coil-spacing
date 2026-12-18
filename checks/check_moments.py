"""用有理数核对正文式 (9)、(14)、(15)、(18) 的系数及有限圆柱的体积平均。
多项式字典的键 (i, j) 表示 X**i * Y**j，值为有理系数。
返回的矩多项式以 lambda 的次数为键。
"""
from fractions import Fraction as Q
from math import factorial as fac
from collections import defaultdict

def field(n):
    """由轴上单项式 X**n 生成满足散度及旋度均为零的轴向、径向场。"""
    z, r = {}, {}
    for k in range(n//2+1):
        i, j = n-2*k, 2*k
        coef=Q((-1)**k*fac(n),fac(i)*4**k*fac(k)**2)
        z[i,j]=coef
        if i:
            r[i-1,j+1]=-coef*i/(j+2)
    return z,r

def moment(n,m,zonly=False):
    out=defaultdict(Q)
    for ind in range(1 if zonly else 2):
        for (i,j),u in field(n)[ind].items():
            for (p,q),v in field(m)[ind].items():
                a,b=i+p,j+q
                assert a%2==0 and b%2==0
                out[a]+=u*v*Q(2,(a+1)*(b+2))
    return {k:c for k,c in out.items() if c}

tests=[
    (2,2,False,{4:Q(1,5),0:Q(1,12)}),
    (2,4,False,{6:Q(1,7),4:-Q(3,20),2:Q(1,24),0:-Q(3,64)}),
    (2,2,True,{4:Q(1,5),2:-Q(1,6),0:Q(1,12)}),
    (2,4,True,{6:Q(1,7),4:-Q(7,20),2:Q(5,24),0:-Q(3,64)}),
    (4,4,False,{8:Q(1,9),6:-Q(1,7),4:Q(1,4),0:Q(9,320)}),
    (2,6,False,{8:Q(1,9),6:-Q(5,14),4:Q(1,8),2:-Q(5,48),0:Q(1,32)}),
]
for n,m,zonly,expected in tests:
    got=moment(n,m,zonly)
    print(('N' if zonly else 'M')+str(n)+str(m),{i:str(got[i]) for i in sorted(got,reverse=True)})
    assert got==expected

# 由轴上磁场的二项式展开，利用 D=5/4+delta/2+delta**2/4 计算小量系数。
def binomial(r,k):
    product=Q(1)
    for j in range(k):
        product*=Q(r-j,j+1)
    return product
def expansion(m):
    total=[Q(0),Q(0),Q(0)]
    for j in range(m,2*m+1):
        n=2*j-2*m
        a=binomial(Q(-3,2),j)*binomial(j,2*m-j)*Q(4,5)**j
        total[0]+=a
        total[1]+=a*(n-Q(2*j,5))
        total[2]+=a*(binomial(n,2)-Q(2*n*j,5)-Q(j,5)+Q(2*j*(j+1),25))
    return total

zero,p,b=expansion(1)
c,e,_=expansion(2)
g=expansion(3)[0]
assert (zero,p,b,c,e,g)==(0,Q(48,25),-Q(72,125),-Q(144,125),-Q(768,625),Q(19712,15625))
assert -c/p==Q(3,5)
assert (-b/p+2*e/c,-g/p,-c*e/p**2)==(Q(73,30),-Q(1232,1875),-Q(48,125))


# u = |z|/L 或 ρ/L。取样权重为 1 或 2u，统一写作 d·u^(d-1)。
for name, d, expected_k, expected_ratio, expected_window in (
    ("rod", 1, Q(3, 7), Q(2, 7), Q(11, 60)),
    ("disk", 2, -Q(27, 80), Q(1, 4), Q(1, 5)),
):
    m4, m6, m8 = (Q(d, d+i) for i in (4, 6, 8))
    p2, p4 = (p, c) if d == 1 else (p*field(2)[0][0, 2], c*field(4)[0][0, 4])
    k = -p4*m6/(p2*m4)
    ratio_squared = 1 - m6**2/(m4*m8)
    window_squared = (Q(1, 4) - ratio_squared)/(1 - ratio_squared)
    assert k == expected_k
    assert ratio_squared == expected_ratio**2
    assert window_squared == expected_window
    print(f"{name}: k={k}, residual ratio={expected_ratio}, window factor^2={window_squared}")

print("Exact rational checks passed.")
