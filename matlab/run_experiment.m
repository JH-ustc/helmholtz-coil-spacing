function [S,T]=run_experiment(showPlots,runPDE)
% RUN_EXPERIMENT  一键重算、校验并导出至同目录 results 文件夹。
% 在 MATLAB 当前文件夹切换到本文件所在位置，运行 [S,T]=run_experiment;
% 无 PDE Toolbox 时运行 [S,T]=run_experiment(true,false); T 为空表。
if nargin<1, showPlots=usejava('desktop'); end
if nargin<2, runPDE=true; end
out=fullfile(fileparts(mfilename('fullpath')),'results');
S=coil_sim();
T=table;
if runPDE
    T=triangle_check();
    disp(T);
    a=S.results.s_integral(end-1:end);
    gap=abs([T.rodS T.diskS]-a');
    assert(all(diff(gap,1,1)<0,'all'),'二次三角元的间距比误差没有随网格加密减小。')
    assert(all(gap(end,:)<.0002),'请复核三角元网格与方程装配。')
    writetable(T,fullfile(out,'triangle.csv'));
else
    fprintf('本次未运行三角元复核，旧的 triangle.csv 如存在将保留。\n');
end
disp('正在导出 MATLAB 图形...');
coil_plots(S,showPlots);
fprintf('计算完成。输出目录 %s\n',out);
end
