function S = coil_sim()
% COIL_SIM  双圆线圈的毕奥–萨伐尔积分与独立的轴对称五次有限元解。
% R 是线圈半径，L 是细棒半长或圆片半径，s=d/R，epsi=L/R。
% 单位磁场 mu0*N*I/R，局部场除以同一间距的中心场后再减 1。
% 核心计算只用 MATLAB。另见 triangle_check.m 的 PDE Toolbox 验证。
folder = fileparts(mfilename('fullpath'));
out = fullfile(folder,'results');
if ~exist(out,'dir'), mkdir(out); end
tic
S.version = version; S.platform = computer;
S.spacing = (900:1100)'/1000;
S.sizes = (1:12)'/40;
S.method = 'Q5';
% 固定外边界考察网格加密，固定 n 考察外边界位置；倒数第一行是主解。
cases = [6 64; 10 64; 14 64; 24 64; 20 8; 20 16; 20 32; 20 128; 20 64];
C = zeros(size(cases,1),10);
for k=1:size(cases,1)
    n=cases(k,1); D=cases(k,2);
    A=buildFEM(n,D);
    [F,~]=traces(A,0.3);
    vals=zeros(1,6);
    for j=1:2
        [s,best,base]=minimum(F{j},S.spacing);
        vals([j,2*j+1,2*j+2])=[s,base,best];
    end
    [~,~,B0]=F{1}(1);
    assert(isfinite(B0) && B0>0)
    C(k,:)=[n D size(A.R,1)^2 B0/(.8^1.5)-1 vals];
    fprintf('Q5 n=%d D=%g DOF=%d center err=%+.3g  s*=%.9f, %.9f\n',C(k,1:6));
end
S.convergence=array2table(C,'VariableNames',{'n','D_over_R','dof','center_relative_error',...
   'rod_s','disk_s','rod_base_ppm','rod_opt_ppm','disk_base_ppm','disk_opt_ppm'});
writetable(S.convergence,fullfile(out,'convergence.csv'));
S.n=A.n; S.D=A.x(end);
[W,X]=deal(zeros(2*numel(S.sizes),14),zeros(numel(S.spacing),5));
X(:,1)=S.spacing;
scans=zeros(numel(S.sizes)*numel(S.spacing),6);
names=["rod","disk"]; label=strings(size(W,1),1);
for k=1:numel(S.sizes)
    e=S.sizes(k); [F,~]=traces(A,e);
    G=direct(e,32,96);
    Gfine=direct(e,64,192);
    for j=1:2
        i=2*k+j-2;
        [s,best,base,fscan]=minimum(F{j},S.spacing);
        [t,gbest,gbase,gscan]=minimum(G{j},S.spacing);
        [tf,~,~]=refine(Gfine{j},t);
        a=[3/7,-27/80];
        W(i,:)=[e,1+a(j)*e^2,s,t,s-t,base,best,gbase,gbest,100*(1-best/base),...
            best/base,(s-1)/e^2,tf-t,max(abs(fscan-gscan))];
        label(i)=names(j);
        ids=(k-1)*numel(S.spacing)+(1:numel(S.spacing));
        scans(ids,[1 2 2+j 4+j])=[e*ones(size(S.spacing)),S.spacing,fscan,gscan];
        if k==numel(S.sizes)
            X(:,[1+j,3+j])=[fscan,gscan];
            U(j)=s; V(j)=t; B(j)=base;
        end
    end
end
S.results=addvars(array2table(W,'VariableNames',{'L_over_R','s_theory2','s_fem','s_integral',...
    'delta_s','base_fem_ppm','best_fem_ppm','base_integral_ppm','best_integral_ppm',...
    'reduction_pct','ratio','shift_over_eps2','quadrature_delta_s','max_scan_gap_ppm'}),...
    label,'Before',1,'NewVariableNames','sample');
S.scan=array2table(X,'VariableNames',{'s','rod_fem_ppm','disk_fem_ppm','rod_integral_ppm','disk_integral_ppm'});
S.allScans=array2table(scans,'VariableNames',[{'L_over_R'},S.scan.Properties.VariableNames]);
writetable(S.allScans,fullfile(out,'scans_all.csv'));
writetable(S.results,fullfile(out,'sizes.csv')); writetable(S.scan,fullfile(out,'spacing.csv'));
% 误差不超过经典间距一半的可用间距带；在每个试验点都重调电流。
P=zeros(2,10); u=linspace(0,1,301)'; trace=u; coeff=[3/7;-27/80];
for j=1:2
    s=U(j); other=U(3-j);
    f=@(y) 1e6*sqrt(F{j}(y));
    half=@(y) f(y)-B(j)/2;
    lo=fzero(half,[.90,s]); hi=fzero(half,[s,1.10]);
    gt=@(y) 1e6*sqrt(G{j}(y))-W(end-2+j,8)/2;
    gl=fzero(gt,[.90,V(j)]); gh=fzero(gt,[V(j),1.10]);
    ep0=signedTrace(A,j,.3*u,1); ep=signedTrace(A,j,.3*u,s);
    root=fzero(@(t)signedTrace(A,j,.3*t,s),[.65,1]);
    P(j,:)=[s,lo,hi,gl,gh,f(other),f(other)/B(j),ep0(end),ep(end),root];
    trace=[trace ep0 ep]; %#ok<AGROW>
end
S.tolerance=addvars(array2table(P,'VariableNames',{'s_opt','half_min','half_max','half_min_integral',...
    'half_max_integral','other_spacing_ppm','other_over_base','edge_base_ppm','edge_best_ppm','interior_zero_u'}),...
    names','Before',1,'NewVariableNames','sample');
S.profiles=array2table(trace,'VariableNames',{'u','rod_base_ppm','rod_best_ppm','disk_base_ppm','disk_best_ppm'});
writetable(S.tolerance,fullfile(out,'tolerance.csv')); writetable(S.profiles,fullfile(out,'profiles.csv'));
% 仅以有限元求得的间距拟合 s-1 = k2*epsi^2+k4*epsi^4+k6*epsi^6。
% 不使用理论值参与拟合。报告小样品区间和拟合窗口敏感性。
T=zeros(4,6);
for h=1:2
    for j=1:2
        rows=(j:2:2*(6+2*h))'; x=W(rows,1).^2;
        Q=[x,x.^2,x.^3]; k=Q\(W(rows,3)-1);
        T(2*h+j-2,:)=[sqrt(max(x)),k',coeff(j),max(abs(Q*k-(W(rows,3)-1)))];
    end
end
S.fit=addvars(array2table(T,'VariableNames',{'max_L_over_R','fitted_k2','fitted_k4','fitted_k6',...
    'theory_k2','max_fit_residual'}),repmat(names',2,1),'Before',1,'NewVariableNames','sample');
writetable(S.fit,fullfile(out,'fit.csv'));
% 对应三种间距的半径-轴向子午面。只显示不含导线的中心区，包含径向场。
S.map=fieldMap(A,[U(2),1,U(1)]);
S.elapsed=toc;
save(fullfile(out,'simulation.mat'),'S','-v7');
disp(S.results(end-1:end,:)); disp(S.tolerance); disp(S.fit);
fprintf('Q5 vs. direct: max spacing gap = %.3g; max doubled quadrature gap = %.3g\n',max(abs(W(:,5))),max(abs(W(:,13))));
fprintf('Run time %.2f s\n',S.elapsed);
assert(all(W(1:2:end,3)>1) && all(W(2:2:end,3)<1),'调距方向检验未通过。');
assert(max(abs(W(:,5)))<1e-5 && max(abs(W(:,13)))<1e-8,'两种计算未达到预定一致性。');
end

function A=buildFEM(n,D)
% A_phi = r*psi. 在 r,z>=0 的方形子域，弱形式 ∫r^3 grad(psi)·grad(v) = v(1,s/2)。
% 轴上取正则解，中面取镜像对称，外侧 r=D 或 z=D 强制 psi=0。
% 中面下方的同向圆环由对称条件给出，上半域只放一个单位源。
x=linspace(0,1,n+1);
while x(end)<D
    t=linspace(x(end),min(D,2*x(end)),n+1); x=[x t(2:end)]; %#ok<AGROW>
end
[lr,R]=modes(x,true); [lz,Z]=modes(x,false);
% 刚度为 Kr*U*Mz+Mr*U*Kz，对角化后以一维特征值之和作除数。
H=R(1+5*n,:)'./(lr+lz');
A=struct('x',x,'R',R,'Z',Z,'H',H,'n',n);
% 两条对称线的传递算子。输入为 z=s/2 的六个形函数值。
A.ax=(Z.*(R(1,:)*H))*Z';
A.pl=((R*H).*Z(1,:))*Z';
end

function [d,V]=modes(x,radial)
p=5; nd=p*(numel(x)-1)+1;
M=zeros(nd); K=zeros(nd);
[t,w]=gauss01(8); [N,dN]=shape(t);
for a=1:numel(x)-1
    h=x(a+1)-x(a); idx=(a-1)*p+(1:p+1); v=w;
    if radial, v=w.*(x(a)+h*t).^3; end
    M(idx,idx)=M(idx,idx)+h*(N'*(v.*N));
    K(idx,idx)=K(idx,idx)+(dN'*(v.*dN))/h;
end
K=K(1:end-1,1:end-1); M=M(1:end-1,1:end-1);
L=chol((M+M')/2,'lower');
C=L\K/L'; [Q,d]=eig((C+C')/2,'vector'); V=L'\Q;
assert(min(d)>0)
end

function [N,dN]=shape(t)
% 在单位区间上构造五次拉格朗日基及导数。乘积递推避免在节点处除以零。
v=(0:5)/5; t=t(:); N=ones(numel(t),6); dN=zeros(size(N));
for j=1:6
    I=[1:j-1,j+1:6]; g=v(I)-v(j);
    dN(:,I)=(dN(:,I).*(t-v(j))+N(:,I))./g;
    N(:,I)=N(:,I).*(t-v(j))./g;
end
end

function [N,dN]=sample(x,t)
t=t(:); idx=discretize(t,x); h=x(idx+1)-x(idx); h=h(:);
q=x(idx); [b,db]=shape((t-q(:))./h);
cols=(idx-1)*5+(1:6); rows=repmat((1:numel(t))',1,6);
k=5*(numel(x)-1);
N=sparse(rows,cols,b,numel(t),k+1); N=N(:,1:k);
dN=sparse(rows,cols,db./h,numel(t),k+1); dN=dN(:,1:k);
end

function [F,q]=traces(A,e)
% 在每个被样品截取的单元上分别积分。圆片用面积权重 2r/e^2。
x=A.x; cut=[x(x<e-1e-13),e]; [t,w]=gauss01(8);
q=reshape(cut(1:end-1)+t*diff(cut),[],1); w=reshape(w*diff(cut),[],1)/e;
[V,dV]=sample(x,q); c=2*A.ax(1,:);
ax=[c;2*V*A.ax]; pl=[c;(2*V+q.*dV)*A.pl];
F={@(s) FEvalue(s,x,ax,w),@(s) FEvalue(s,x,pl,2*q.*w/e)};
end

function [J,dJ,B0]=FEvalue(s,x,T,w)
% 在单元内连续移动环源，避免把位置吸附到网格节点。
s=s(:); j=discretize(s/2,x); J=zeros(size(s)); dJ=J; B0=J;
for id=unique(j)'
    rows=(j==id); h=x(id+1)-x(id);
    [N,dN]=shape((s(rows)/2-x(id))/h); L=T(:,5*(id-1)+(1:6));
    a=L*N'; f=a(2:end,:)./a(1,:); err=f-1;
    J(rows)=(w'*(err.^2))'; B0(rows)=a(1,:)';
    if nargout>1
        da=L*dN'/(2*h);
        df=(da(2:end,:)-da(1,:).*f)./a(1,:);
        dJ(rows)=(2*w'*(err.*df))';
    end
end
end

function err=signedTrace(A,j,r,s)
[V,dV]=sample(A.x,r); W=sample(A.x,s/2)';
c=2*A.ax(1,:)*W;
if j==1, b=2*V*(A.ax*W); else, b=(2*V+r(:).*dV)*(A.pl*W); end
err=1e6*(b/c-1);
end

function M=fieldMap(A,s)
r=linspace(0,.32,161)'; [V,dV]=sample(A.x,r);
M.r=r; M.s=s;
for k=1:numel(s)
    w=sample(A.x,s(k)/2);
    U=A.R*(A.H.*(w*A.Z))*A.Z';
    B0=2*U(1,1);
    M.ez(:,:,k)=1e6*((2*V+r.*dV)*U*V'/B0-1);
    Br=-1e6*(r.*(V*U*dV'))/B0; Br(:,1)=0;
    M.er(:,:,k)=Br;
end
end

function G=direct(e,n,N)
% 第二套模型直接用轴上精确式及圆环毕奥–萨伐尔积分，完全不调用有限元。
[u,w]=gauss01(n); z=e*u; r=e*sqrt(u); c=cos(2*pi*(0:N-1)/N);
path=r.^2-2*r.*c; numerator=1-r.*c;
G={@(s) directValue(s,z,w,[],[]),@(s) directValue(s,[],w,path,numerator)};
end

function [J,dJ]=directValue(s,z,w,path,numerator)
J=zeros(size(s)); dJ=J;
for i=1:numel(s)
    y=s(i); D=1+y^2/4;
    if ~isempty(z)
        a=z+y/2; b=z-y/2; xp=1+a.^2; xm=1+b.^2;
        f=.5*D^1.5*(xp.^(-1.5)+xm.^(-1.5));
        df=3*y/(4*D)*f+.75*D^1.5*(-a.*xp.^(-2.5)+b.*xm.^(-2.5));
    else
        a=D+path; h=numerator.*(D./a).^1.5;
        f=mean(h,2); df=.75*y*mean(h.*(1/D-1./a),2);
    end
    J(i)=w'*((f-1).^2); dJ(i)=2*w'*((f-1).*df);
end
end

function [s,best,base,v]=minimum(fun,grid)
v=1e6*sqrt(fun(grid)); [~,id]=min(v);
assert(id>1 && id<numel(v) && all(diff(v(1:id))<0) && all(diff(v(id:end))>0),'扫描未检出单一内点谷底。');
[s,best,base]=refine(fun,grid(id));
end
function [s,best,base]=refine(fun,s0)
% 扫描给出初值，在邻域内求均方残差导数的零点并检查符号。
f=@(s) slope(fun,s);
s=fzero(f,[s0-.001,s0+.001],optimset('TolX',1e-13));
assert(f(s-1e-6)<0 && f(s+1e-6)>0)
best=1e6*sqrt(fun(s)); base=1e6*sqrt(fun(1));
end
function y=slope(fun,s)
[~,y]=fun(s);
end
function [u,w]=gauss01(n)
j=(1:n-1)'; b=j./sqrt(4*j.^2-1); [V,D]=eig(diag(b,1)+diag(b,-1),'vector');
[u,k]=sort((D+1)/2); w=V(1,k)'.^2;
end
