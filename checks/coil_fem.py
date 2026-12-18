"""双圆线圈的二维轴对称磁静态有限元试算。只依赖 Python 3 与 NumPy。
以 R 为长度单位，以 mu0*N*I/R 为磁场单位。使用同向细圆环、中心补偿。
"""
from pathlib import Path
import csv
import numpy as np
from numpy.polynomial import Polynomial
from numpy.polynomial.legendre import leggauss

DIR = Path(__file__).resolve().parent / "results"
P = 5   # 张量积 Q5 元。单元内部采用等距插值点，积分用高斯点
nodes = np.linspace(0, 1, P+1)
basis = []
for j in range(P+1):
    p = Polynomial.fromroots(np.delete(nodes,j))
    basis.append(p/p(nodes[j]))

def shapes(t,deriv=False):
    return np.stack([(p.deriv() if deriv else p)(t) for p in basis],axis=-1)

def rule(n):
    u,w = leggauss(n)
    return (u+1)/2, w/2

def mesh(n,D):
    # [0,1] 上 n 个等长单元，每次把区间上限加倍，在新增部分布置 n 个单元。
    x = list(np.linspace(0.,1.,n+1))
    while x[-1] < D:
        r=x[-1]
        x.extend(np.linspace(r,min(2*r,D),n+1)[1:])
    return np.array(x)

def modes(x,radial):
    """一维加权刚度、质量阵。最远端固定为零，近端为自然边界。"""
    size=P*(len(x)-1)+1
    M = np.zeros((size,size))
    K = np.zeros_like(M)
    t,w = rule(P+3)
    F,G = shapes(t),shapes(t,True)
    for i,h in enumerate(np.diff(x)):
        I = slice(i*P,i*P+P+1)
        a = w*(x[i]+h*t)**3 if radial else w
        M[I,I] += h*(F.T*a)@F
        K[I,I] += (G.T*a)@G/h
    M,K = M[:-1,:-1],K[:-1,:-1]
    W = np.linalg.solve(np.linalg.cholesky(M),np.eye(size-1))
    C = W@K@W.T
    lam,V=np.linalg.eigh((C+C.T)/2)
    return lam,W.T@V

def sample(x,u,deriv=False):
    """形函数或其导数在所需位置上的取值。"""
    u = np.atleast_1d(u)
    i = np.searchsorted(x,u,side='right')-1
    i = np.clip(i,0,len(x)-2)
    h = x[i+1]-x[i]
    b = np.zeros((len(u),P*(len(x)-1)+1))
    vals = shapes((u-x[i])/h,deriv)
    b[np.arange(len(u))[:,None],i[:,None]*P+np.arange(P+1)] = vals/h[:,None] if deriv else vals
    return b[:,:-1]

def model(n=12,D=32,L=.3):
    """有限元求解器：可调 s=d/R，样品相对半尺寸 L。"""
    x = mesh(n,D)
    lr,R = modes(x,True)
    lz,Z = modes(x,False)
    # r=1 的环源为径向节点载荷；z=s/2 方向以形函数值加载（不吸附到网格）。
    g = R[n*P,:]
    H = g[:,None]/(lr[:,None]+lz[None,:])
    # 两个截面上的自由度直接由模态解还原。
    plane = (R@H)*Z[0,:]              # z=0，随 r 的自由度
    axis = Z*(R[0,:]@H)               # r=0，随 z 的自由度
    # 每个样品逐单元求积。随 z 或 r 取 2*psi + r*psi_r，轴上 r=0。
    t,w = rule(P+2)
    cut=np.r_[x[x<L-1e-13],L]
    h=np.diff(cut)[:,None]
    q=(cut[:-1,None]+h*t).ravel()
    wz=(h*w).ravel()/L
    wr=2*q/L*wz
    V=2*sample(x,q)
    ez = V@axis
    er = (V+q[:,None]*sample(x,q,True))@plane
    ctr = 2*axis[0,:]
    # 预计算单位节点载荷的响应，之后只需对移动环源所在单元插值。
    T = np.vstack([ctr,ez,er])@Z.T
    def solve(s):
        j=np.searchsorted(x,s/2,side='right')-1
        u=(s/2-x[j])/(x[j+1]-x[j])
        a=T[:,P*j:P*j+P+1]@shapes(u)
        e=a[1:]/a[0]-1
        return np.sqrt(wz@e[:len(q)]**2),np.sqrt(wr@e[len(q):]**2),a[0]
    return solve,len(lz)**2

def optimize(solve,idx):
    lo,hi=.9,1.1
    for _ in range(49):
        p,q=(2*lo+hi)/3,(lo+2*hi)/3
        if solve(p)[idx]<solve(q)[idx]: hi=q
        else: lo=p
    s=(lo+hi)/2
    assert solve(s-1e-5)[idx]>solve(s)[idx]<solve(s+1e-5)[idx]
    return s

def run():
    DIR.mkdir(exist_ok=True)
    out,scan=[],[]
    for n,D in [(6,32),(12,32),(18,32),(12,8),(12,16),(12,64)]:
        solve,dof=model(n,D)
        a,b,c=solve(1.)
        r,d=optimize(solve,0),optimize(solve,1)
        res=[n,D,dof,c/(.8**1.5)-1,r,d,a*1e6,solve(r)[0]*1e6,b*1e6,solve(d)[1]*1e6]
        if (n, D) == (12, 64):
            # 与 L/R = 0.30 时的圆环积分比对，间距比容差 2e-6，残差容差 0.1 ppm。
            np.testing.assert_allclose([r, d], [1.037541, 0.968798], rtol=0, atol=2e-6)
            np.testing.assert_allclose(res[6:], [2866.35, 819.20, 1674.03, 423.54], rtol=0, atol=0.1)
        out.append(res)
        print('n=%d D/R=%d dof=%d center error=%.2e  s*=%.8f  %.8f  rod=%.3f -> %.3f  disk=%.3f -> %.3f'%tuple(res))
        if n==12 and D==32:
            for s in np.linspace(.9,1.1,201):
                rr,dd,_=solve(s)
                scan.append([s,rr*1e6,dd*1e6])
            for i in [1,2]:
                f=np.array(scan)[:,i]
                k=f.argmin()
                assert np.all(np.diff(f[:k+1])<0) and np.all(np.diff(f[k:])>0)
    for name,keys,rows in [('checks','n,D_over_R,dof,center_relative_error,rod_opt_s,disk_opt_s,rod_base_ppm,rod_opt_ppm,disk_base_ppm,disk_opt_ppm',out),
                           ('scan','s,rod_ppm,disk_ppm',scan)]:
        with (DIR/(name+'.csv')).open('w',newline='',encoding='utf-8-sig') as f:
            w=csv.writer(f)
            w.writerow(keys.split(','))
            w.writerows(rows)

if __name__=='__main__':
    run()
