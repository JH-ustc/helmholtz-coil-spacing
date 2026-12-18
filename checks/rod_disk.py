"""两种样品上的剩余场。运行 python rod_disk.py 复核 24 组最优间距。依赖 NumPy。"""
from pathlib import Path
import csv
from math import sqrt
import numpy as np
from numpy.polynomial.legendre import leggauss

ROOT = Path(__file__).resolve().parent / "results"
SAMPLES = ('rod','disk')
LABEL = {'rod':'细棒','disk':'圆片'}
K = {'rod':3/7, 'disk':-27/80}

def residual(s, eps, u, shape, m=96):
    """e=(B_z-B_E)/B_E。u 分别为 |z|/L 和 rho/L。"""
    r = eps*np.asarray(u, dtype=float)
    D = 1+s*s/4
    if shape == 'rod':
        return D**1.5/2*((1+(r-s/2)**2)**(-1.5)+(1+(r+s/2)**2)**(-1.5))-1
    if shape != 'disk':
        raise ValueError("shape 应为 rod 或 disk")
    c = np.cos(2*np.pi*np.arange(m)/m)
    r = r[...,None]
    return D**1.5*np.mean((1-r*c)/(D+r*r-2*r*c)**1.5, axis=-1)-1

def rms(eps, shape, n=32, m=96):
    """未作空间截断。将正半轴上的 u 或中面上的 u² 作为积分变量。"""
    x,w = leggauss(n)
    t,w = (x+1)/2,w/2
    u = t if shape=='rod' else np.sqrt(t)
    def eta(s):
        return sqrt(w@(residual(s,eps,u,shape,m)**2))
    return eta

def optimum(f):
    """在 0.90 至 1.10 上先以 0.001 的步长找谷底，再对邻域三分搜索。"""
    grid = np.linspace(.90,1.10,201)
    vals = np.array([f(x) for x in grid])
    i = vals.argmin()
    assert 0 < i < len(grid)-1
    assert np.all(np.diff(vals[:i+1])<0) and np.all(np.diff(vals[i:])>0)
    lo,hi = grid[i-1], grid[i+1]
    for _ in range(47):
        p,q = (2*lo+hi)/3, (lo+2*hi)/3
        if f(p)>f(q):
            lo=p
        else:
            hi=q
    s=(lo+hi)/2
    assert f(s)<min(f(s-1e-5),f(s+1e-5))
    return s

def calculate():
    rows=[]
    for shape in SAMPLES:
        for i in range(1,13):
            eps=i/40
            f=rms(eps,shape)
            fine=rms(eps,shape,64,192)
            s,ss=optimum(f),optimum(fine)
            ratio=f(s)/f(1)
            rows.append(dict(sample=LABEL[shape],epsilon=eps,spacing=s,
                spacing_2=1+K[shape]*eps**2,normalized_shift=(s-1)/eps**2,
                ppm_classic=1e6*f(1),ppm_opt=1e6*f(s),ratio=ratio,
                drop_percent=(1-ratio)*100,grid_difference=abs(s-ss)))
    return rows

if __name__=='__main__':
    rows=calculate()
    # 对照正文表 3 的圆环积分值，以及第 5.3 节列出的经典间距残差。
    largest = [v for v in rows if v["epsilon"] == 0.30]
    np.testing.assert_allclose([v["spacing"] for v in largest],
                               [1.037541, 0.968798], rtol=0, atol=1e-6)
    np.testing.assert_allclose([[v["ppm_classic"], v["ppm_opt"]] for v in largest],
                               [[2866.35, 819.20], [1674.03, 423.54]], rtol=0, atol=0.01)
    ROOT.mkdir(exist_ok=True)
    with (ROOT/'rod_disk.csv').open('w',encoding='utf-8-sig',newline='') as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print(*rows[0])
    for x in rows:
        if x['epsilon'] in (.025,.05,.1,.2,.3):
            print(x['sample'],*[round(y,8) for k,y in x.items() if k!='sample'])
    print('加倍求积节点后最优间距比的最大变化',max(z['grid_difference'] for z in rows))
    print('最大二阶近似误差',max(abs(z['spacing']-z['spacing_2']) for z in rows))
    gaps = {r['sample']:r['spacing'] for r in rows if r['epsilon']==.30}
    for shape,other in [('rod','disk'), ('disk','rod')]:
        f=rms(.30,shape)
        best=gaps[LABEL[shape]]
        edge=lambda s:abs(float(residual(s,.30,1.,shape)))*100
        print(LABEL[shape], '间距互换后的残差比',f(gaps[LABEL[other]])/f(1),
              '外缘偏差绝对值（%），经典与最优',edge(1),edge(best))
