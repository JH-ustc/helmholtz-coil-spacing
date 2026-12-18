function [S,T,H,U] = verify_paper(recompute)
% 默认重新计算并导出结果。verify_paper(false) 读取已有数据并复核论文。
if nargin==0, recompute=true; end
out=fullfile(fileparts(mfilename('fullpath')),'results');
if recompute
    [S,T]=run_experiment(false,true);
else
    S=load_coil_results();
    T=readtable(fullfile(out,'triangle.csv'));
end
% 复核表 3 的 P2 收敛趋势。参照相同尺寸下的圆环积分最优间距。
gap=abs([T.rodS T.diskS]-S.results.s_integral(end-1:end)');
assert(height(T)==4 && all(diff(gap,1,1)<0,'all') && all(gap(end,:)<.0002), ...
    '请复核二次三角元的网格加密结果。');
e=.30; radius=100; % mm
% 从式(12)的系数独立构造两个样品的修正系数、残差比与减半区间。
m=[1/5 1/7 1/9;1/3 1/4 1/5];
P=[48/25;-24/25]; Q=[-144/125;-54/125];
k=-Q.*m(:,2)./(P.*m(:,1));
q=sqrt(1-m(:,2).^2./(m(:,1).*m(:,3)));
g=sqrt((.25-q.^2)./(1-q.^2));
assert(max(abs(k-[3/7;-27/80]))<1e-14 && max(abs(q-[2/7;1/4]))<1e-14);
assert(max(abs(g-[sqrt(11/60);1/sqrt(5)]))<1e-14)
lo=radius*(1+(k-abs(k).*g)*e^2); hi=radius*(1+(k+abs(k).*g)*e^2);
M=S.tolerance;
H=table(M.sample,k,q,g,lo,hi,radius*M.half_min_integral,radius*M.half_max_integral,...
    radius*M.half_min,radius*M.half_max, 'VariableNames',{'sample','k','q','g','lo_order2_mm',...
    'hi_order2_mm','lo_integral_mm','hi_integral_mm','lo_fem_mm','hi_fem_mm'});
disp(H);
% F 为以各自经典间距残差归一化的较大者；G 为直接比较两种残差的较大者。
A=S.allScans; epsi=unique(A.L_over_R); U=table; C=table;
for h=1:2
    method=["Q5","integral"];
    for j=1:numel(epsi)
        a=A(A.L_over_R==epsi(j),:);
        s=a.s; vals=a{:,2*h+(1:2)}; cls=(s==1);
        assert(nnz(cls)==1 && numel(s)==201);
        ratios=vals./vals(cls,:); F=max(ratios,[],2); G=max(vals,[],2);
        assert(all(ratios(s<1,1)>1) && all(ratios(s>1,2)>1));
        assert(all(F(~cls)>1) && F(cls)==1);
        [~,i]=min(F); [~,l]=min(G);
        ex=find(abs(s-1.01)<1e-12);
        row=table(method(h),epsi(j),s(i),min(F(~cls)),sum(all(ratios<1,2)),s(l),G(cls),G(ex),...
            'VariableNames',{'method','L_over_R','relative_grid_s','runner_up_ratio','joint_improvements',...
            'raw_grid_s','max_at_classic_ppm','max_at_1p01_ppm'});
        U=[U;row]; %#ok<AGROW>
        if j==numel(epsi)
            C=[C;table(repmat(method(h),numel(s),1),s,ratios(:,1),ratios(:,2),F,G,...
                'VariableNames',{'method','s','rod_ratio','disk_ratio','max_ratio','max_raw_ppm'})]; %#ok<AGROW>
        end
    end
end
assert(all(U.max_at_1p01_ppm(U.L_over_R==e)<U.max_at_classic_ppm(U.L_over_R==e)))
disp(U(U.L_over_R==e,:))
% 新克隆的仓库只读归档数据。重算后再把派生表写到本地仿真目录。
if recompute || isfile(fullfile(out,'simulation.mat'))
    writetable(H,fullfile(out,'half_intervals.csv'));
    writetable(U,fullfile(out,'minimax_checks.csv'));
    writetable(C,fullfile(out,'minimax_profiles.csv'));
end
fprintf('Maximum error of asymptotic endpoints at L/R=0.3 in mm: %.9f\n', ...
    max(abs([lo-H.lo_integral_mm;hi-H.hi_integral_mm])));
% 论文末尾的尾项界。项比上界由 (m+2)/(m+1)、(2m+3)/(2m+1) 等单调因子得出。
r4=(66/45)*.09/1.25; r3=(180/84)*.09/1.20;
tail4=45*.09^2/1.25^4/(1-r4); tail3=84*.09^2/1.20^3.5/(1-r3);
a2low=3*.9*(1.5-1.1^2/4)/1.31^3;
a4high=15*1.1*(16-13*.9^2+.9^4)/(16*1.2^5);
fprintf('Proof bounds: A2p>%.6f, |A4p|<%.6f, tails %.6f and %.6f\n',a2low,a4high,tail4,tail3);
assert(a2low>1.43 && a4high<2.55 && tail4<.17 && tail3<.43)
assert(.09*19712/15625+tail4<.29 && .09*a4high+tail3<.66)
fprintf('PAPER CHECKS PASSED\n')
end
