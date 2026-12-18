function S = load_coil_results()
% 先读本地重算结果。首次运行时复用论文绘图所用的归档数据。
root = fileparts(mfilename('fullpath'));
file = fullfile(root,'results','simulation.mat');
if ~isfile(file)
    file = fullfile(root,'..','paper','plots','results','simulation.mat');
end
assert(isfile(file),'未找到仿真数据，请先运行 coil_sim。');
fprintf('读取仿真结果 %s\n',file);
data = load(file,'S');
S = data.S;
end
