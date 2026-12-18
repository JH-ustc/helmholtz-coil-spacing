function result = helmholtz_check(drawFigures)
% HELMHOLTZ_CHECK  用毕奥–萨伐尔积分核对双圆线圈的最佳间距。
% 在本文件所在目录运行 result = helmholtz_check; 以显示数据和图。
% 只计算时运行 result = helmholtz_check(false); 无需附加工具箱。
% s = d/R，alpha = a/R，beta = h/R。a 为样品半径，h 为半高。
% 两线圈等半径、等电流。每次改变间距，都将电流调到中心精确补偿。
% 比较目标为剩余场矢量的均方值，以及仅保留轴向分量时的均方值。

if nargin < 1
    drawFigures = true;
end
q = quadrature(12, 64);
qFine = quadrature(20, 128);
samples = [0, 0.30; 0.30, 0; 0.20, 0.20; 0.20, 0.23; 0.30, 0.30];
labels = {'细棒', '圆片', '圆柱', '圆柱', '圆柱'};
data = zeros(size(samples, 1), 7);
errS = 0;
fprintf('样品   a/R    h/R       全场最优      轴向最优      全场相对均方根残差 (ppm)\n');
fprintf('                                                    经典间距   全场最优   轴向最优\n');
for k = 1:size(samples, 1)
    a = samples(k, 1);
    h = samples(k, 2);
    g = sampleGrid(a, h, q);
    sV = optimum(g, false);
    sZ = optimum(g, true);
    % 下列三个数值均用全场评价，便于比较不同间距的实际补偿效果。
    rmsPpm = 1e6 * sqrt([energy(1, g, false), energy(sV, g, false), ...
                         energy(sZ, g, false)]);
    data(k, :) = [a, h, sV, sZ, rmsPpm];
    fprintf('%s  ', labels{k});
    fprintf('%5.2f  %5.2f   %11.8f   %11.8f  %10.3f %10.3f %10.3f\n', data(k, :));
    gf = sampleGrid(a, h, qFine);
    errS = max([errS, abs(sV - optimum(gf, false)), abs(sZ - optimum(gf, true))]);
end

% 临界高径比满足全场均方值在 s = 1 处的间距导数为零。
% 小尺寸极限用解析式。有限尺寸用完整积分，未用泰勒展开求根。
lambda0 = fzero(@shiftCoefficient, [0.8, 1.3]);
alpha = [0.05; 0.10; 0.20; 0.30; 0.40];
crit = zeros(numel(alpha), 4);
errC = 0;
fprintf('\n小样品极限的临界高径比为 %.10f\n', lambda0);
fprintf(' a/R    临界高径比    临界比变化量/(a/R)^2   固定极限高径比时 (s最优-1)/(a/R)^4\n');
for k = 1:numel(alpha)
    a = alpha(k);
    lc = critical(a, q);
    errC = max(errC, abs(lc - critical(a, qFine)));
    s0 = optimum(sampleGrid(a, a * lambda0, q), false);
    crit(k, :) = [a, lc, (lc - lambda0) / a^2, (s0 - 1) / a^4];
    fprintf('%5.2f   %11.8f      %14.8f               %14.8f\n', crit(k, :));
end
fprintf('\n积分加密 12×12×64 至 20×20×128 后，本次样本的最大绝对差\n');
fprintf('间距比 %.3g，高径比 %.3g\n', errS, errC);
result.samples = data;  % 列顺序见第一张输出表
result.lambda0 = lambda0;
result.critical = crit;  % 列顺序见第二张输出表
result.maxGridDifference = [errS, errC];

if drawFigures
    makePlots(q, lambda0, crit);
end
end

function q = quadrature(n, m)
% 将高斯–勒让德节点映到 [0,1]，用对称三对角矩阵求节点与权重。
j = (1:n-1)';
b = j ./ sqrt(4*j.^2 - 1);
[V, D] = eig(diag(b, 1) + diag(b, -1));
t = (diag(D) + 1) / 2;
w = V(1, :)'.^2;
[u, v] = ndgrid(t, t);
q.z = u(:);
q.r = sqrt(v(:));
q.weight = reshape(w*w', [], 1);
q.c = cos((2*pi/m) * (0:m-1));  % 方位角用等距周期求积
end

function g = sampleGrid(alpha, beta, q)
% 利用对称性只积正半轴。u = z/h，v = (rho/a)^2，体平均化为单位方形平均。
% 当半径或半高取零时，另一维对应线平均或圆面平均。
r = alpha * q.r;
g.z = beta * q.z;
g.weight = q.weight;
g.c = q.c;
g.p = 1 - r * g.c;
g.path = 1 + r.^2 - 2 * r * g.c;
end

function [J, dJ] = energy(s, g, onlyZ)
% 每一行对应一个样品点，每一列对应一个线圈方位角。
% z ± s/2 为到两个线圈平面的有符号距离，以 R 为单位。
% 直接微分积分核及中心归一化因子，避免极小偏移下的差分消去。
zp = g.z + s/2;
zm = g.z - s/2;
Dp = g.path + zp.^2;
Dm = g.path + zm.^2;
Fp = Dp.^(-1.5);
Fm = Dm.^(-1.5);
dFp = -1.5 * zp .* Fp ./ Dp;
dFm =  1.5 * zm .* Fm ./ Dm;
norm0 = 0.5 * (1 + s^2/4)^1.5;
dnorm0 = norm0 * 3*s / (4 + s^2);
z = mean(g.p .* (Fp + Fm), 2);
dz = mean(g.p .* (dFp + dFm), 2);
ez = norm0*z - 1;
dez = dnorm0*z + norm0*dz;
J = g.weight' * (ez.^2);
dJ = 2 * (g.weight' * (ez .* dez));
if ~onlyZ
    r = mean(g.c .* (zp.*Fp + zm.*Fm), 2);
    dr = mean(g.c .* (0.5*(Fp - Fm) + zp.*dFp + zm.*dFm), 2);
    er = norm0*r;
    der = dnorm0*r + norm0*dr;
    J = J + g.weight' * (er.^2);
    dJ = dJ + 2 * (g.weight' * (er .* der));
end
end

function dJ = slope(s, g, onlyZ)
[~, dJ] = energy(s, g, onlyZ);
end

function s = optimum(g, onlyZ)
% 只研究经典间距附近的局部极小值。以导数由负变正核对驻点类型。
f = @(x) slope(x, g, onlyZ);
s = fzero(f, [0.8, 1.2], optimset('TolX', 1e-13));
assert(f(s - 1e-5) < 0 && f(s + 1e-5) > 0, '驻点未通过极小值检查。');
end

function lc = critical(alpha, q)
f = @(lambda) slope(1, sampleGrid(alpha, alpha * lambda, q), false);
lc = fzero(f, [0.8, 1.3], optimset('TolX', 1e-12));
end

function K = shiftCoefficient(lambda)
% 固定高径比，展开 s最优 = 1 + K(lambda) * alpha^2 + ...。
t = lambda.^2;
K = (3/5) * (t.^3/7 - 3*t.^2/20 + t/24 - 3/64) ./ (t.^2/5 + 1/12);
end

function makePlots(q, lambda0, crit)
% 第一幅图比较两种目标，第二幅图检验临界高径比随样品大小的变化。
a = 0.20;
lambda = linspace(0.55, 1.55, 51);
sV = zeros(size(lambda));
sZ = sV;
for k = 1:numel(lambda)
    g = sampleGrid(a, a * lambda(k), q);
    sV(k) = optimum(g, false);
    sZ(k) = optimum(g, true);
end
figure('Color', 'w', 'Name', '线圈间距与圆柱形样品', 'Position', [100 100 950 395]);
subplot(1, 2, 1);
plot(lambda, 100*(sV - 1), '-', lambda, 100*(sZ - 1), '--', ...
     lambda, 100*a^2*shiftCoefficient(lambda), ':', 'LineWidth', 1.8);
hold on;
plot(lambda([1, end]), [0, 0], 'k-', 'HandleVisibility', 'off');
grid on;
xlabel('高径比 h/a'); ylabel('间距修正 (d_*/R - 1) × 100 (%)');
legend('全场积分', '仅轴向积分', '全场二阶近似', 'Location', 'northwest');
title('固定半径 a/R = 0.20');
subplot(1, 2, 2);
plot([0; crit(:, 1)], [lambda0; crit(:, 2)], 'o-', 'LineWidth', 1.6);
grid on;
xlabel('相对半径 a/R'); ylabel('临界高径比');
title('全场最优间距等于 R 的条件');
end
