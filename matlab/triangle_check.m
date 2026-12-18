function T = triangle_check()
%TRIANGLE_CHECK  用 MATLAB PDE Toolbox 二次三角元独立复核细棒、圆片。
% 长度单位 R，场单位 mu0*N*I/R。s=d/R，L=细棒半长/R=圆片半径/R。
% 对每个 s 重新归一化至中心场。残差为线平均或面积平均的均方根，单位 ppm。
% centerError 为 s=1 时未归一化的中心磁场相对解析值的有符号误差。
ns = [16 32 64 128];
L = 0.30;
D = 32;
rows = zeros(numel(ns),9);
for k = 1:numel(ns)
    n = ns(k);
    [response, doF, w, j0] = triangleResponse(n,D,L);
    [base, center] = fieldError(1,n,j0,response,w);
    [rodS,rodOpt] = minimumOnEdges(1,n,j0,response,w);
    [diskS,diskOpt] = minimumOnEdges(2,n,j0,response,w);
    rows(k,:) = [n doF center/(1.25^(-1.5))-1 rodS diskS ...
        base(1) rodOpt base(2) diskOpt];
end
T = array2table(rows,'VariableNames',{'n','doF','centerError','rodS', ...
    'diskS','rodBase','rodOpt','diskBase','diskOpt'});
end

function [response, doF, w, j0] = triangleResponse(n,D,L)
% [0,1] 均匀划分，外部网格的宽度按几何级数增长，终点为 D。
m = ceil(6*sqrt(n));
ratio = fzero(@(q) sum(q.^(1:m))-n*(D-1),[1 2]);
x = [(0:n)/n, 1+cumsum(ratio.^(1:m))/n];
x(end) = D;
% 每个网格矩形沿左下到右上的对角线切开。P2 边中点按 12、23、31 排列。
y = sort([x, (x(1:end-1)+x(2:end))/2]);
[r,z] = ndgrid(y,y);
M = numel(y);
index = reshape(1:M^2,M,M);
v = reshape(index(1:2:end-2,1:2:end-2),1,[]);
tri = [v v; v+2 v+2+2*M; v+2+2*M v+2*M];
tri = [tri; (tri+tri([2 3 1],:))/2];
model = createpde(1);
geometryFromMesh(model,[r(:)';z(:)'],tri);
assert(size(model.Mesh.Elements,1)==6,'网格导入后没有保留二次三角元。');

% psi=A_phi/r。半域的弱式为 int r^3 grad(psi) dot grad(v) = v(1,s/2)。
% z=0 和 r=0 保留自然条件，仅 r=D 或 z=D 的外边界施加 psi=0。
specifyCoefficients(model,'m',0,'d',0,'c',@(loc,~) loc.x.^3,'a',0,'f',0);
F = assembleFEMatrices(model,'K');
% 由坐标恢复自由度次序，避免依赖工具箱导入时的节点编号。
nodes = model.Mesh.Nodes;
bins = [-Inf (y(1:end-1)+y(2:end))/2 Inf];
id = discretize(nodes(1,:),bins) + M*(discretize(nodes(2,:),bins)-1);
assert(numel(unique(id))==M^2 && numel(id)==M^2,'三角网格节点数不符。');
order = zeros(M,M);
order(id) = 1:M^2;
free = order(1:end-1,1:end-1);
doF = numel(free);
K = F.K(free(:),free(:));
clear model F tri nodes r z index
% 只对环源可能经过的边节点建立单位响应。所有右端共用一次稀疏分解。
j0 = floor(.45*n);
j1 = ceil(.55*n);
cols = 2*j0+1:2*j1+1;
src = 2*n+1 + (cols-1)*(M-1);
B = sparse(src,1:numel(src),ones(size(src)),doF,numel(src));
scale = spdiags(1./sqrt(diag(K)),0,doF,doF);
K = scale*K*scale;
factor = decomposition((K+K')/2,'chol');
% 只保留两条取样线上的解，分批求解以节约三角元验证的内存。
ids=[1:M-1, 1:(M-1):doF];
U=zeros(numel(ids),numel(src));
for first=1:4:numel(src)
    jj=first:min(first+3,numel(src));
    block=scale*(factor\full(scale*B(:,jj)));
    U(:,jj)=block(ids,:);
end
clear factor block K scale

% 在每条边的内部积分。轴上线平均，赤道面按圆环面积平均，均有 Br=0。
% 两种权重乘残差平方的最高次数为 5，三点 Gauss 法对每段精确。
t = ([1-sqrt(3/5),1,1+sqrt(3/5)])/2;
wt = [5 8 5]/18;
left = (0:ceil(L*n)-1)'/n;
h = min(left+1/n,L)-left;
p = left+h*t;
wz = h*wt/L;
p = p(:);
wz = wz(:);
w = [wz, 2*p.*wz/L];
assert(max(abs(sum(w,1)-1))<1e-12,'样品测度归一化失败。');
cellID = floor(n*p);
u = n*p-cellID;
ii = repmat((1:numel(p))',1,3);
jj = 2*cellID+(1:3);
N = p2(u);
dN = n*[4*u-3,4-8*u,4*u-1];
% Bz = 2 psi + r dpsi/dr。在 z=0 沿边取切向导数，不跨边差分。
V = sparse(ii(:),jj(:),2*N(:),numel(p),M-1);
A = 2*N + p.*dN;
P = sparse(ii(:),jj(:),A(:),numel(p),M-1);
axisField = V*U(M:end,:);
diskField = P*U(1:M-1,:);
response = [2*U(1,:);axisField;diskField];
end

function N = p2(t)
N = [(1-t).*(1-2*t),4*t.*(1-t),t.*(2*t-1)];
end

function [ppm,center] = fieldError(s,n,j0,response,w)
% 在 r=1 的网格边上移动线圈，以弱式形函数分配点源载荷，避免取整。
q = n*s/2-j0;
j = min(floor(q),(size(response,2)-3)/2);
field = response(:,2*j+(1:3))*p2(q-j)';
center = field(1);
e = reshape(field(2:end)/center-1,[],2);
ppm = 1e6*sqrt(sum(w.*e.^2,1));
end

function [bestS,bestPpm] = minimumOnEdges(which,n,j0,response,w)
% 沿源所在的每个边段分别搜索，包含区间两端和导数可能跳变的节点。
edges = 2*(j0:ceil(.55*n))/n;
edges = [.9 edges(edges>.9 & edges<1.1) 1.1];
options = optimset('TolX',1e-10,'Display','off');
candidates = edges;
for i = 1:numel(edges)-1
    candidates(end+1) = fminbnd(@cost,edges(i),edges(i+1),options); %#ok<AGROW>
end
[bestPpm,k] = min(arrayfun(@cost,candidates));
bestS = candidates(k);
    function value = cost(s)
        ppm = fieldError(s,n,j0,response,w);
        value = ppm(which);
    end
end
