# MATLAB 仿真与复核

论文采用 MATLAB R2024a。将 MATLAB 当前目录切到本目录 `matlab/`。下列结果来自理想线圈模型的数值计算。每次改变间距时都以中心场重新归一化。

## 先复核论文数据

```matlab
[S,T,H,U] = verify_paper(false);
```

初次运行会读取 [论文绘图数据](../paper/plots/results/simulation.mat) 和 [P2 计算表](results/triangle.csv)，无需 PDE 工具箱。脚本检查二阶系数、三角元收敛趋势、两种折中指标和附录的余项界。末尾出现 `PAPER CHECKS PASSED` 表示断言通过。返回值 `S` 含场解和扫描数据，`T` 含三角元结果，`H` 和 `U` 分别给出减半区间和折中指标检查表。

## 从头计算

完整复算运行下列命令。表 3 中的二次三角元（P2）计算需要 Partial Differential Equation Toolbox。

```matlab
[S,T,H,U] = verify_paper();
```

没有该工具箱时，可以重算圆环积分、五次矩形元（Q5）和拟合，并沿用仓库内的 P2 数据。

```matlab
run_experiment(false,false);
[S,T,H,U] = verify_paper(false);
```

`coil_sim.m` 计算 12 个样品尺寸、201 个间距及网格加密结果。`triangle_check.m` 独立计算四组 P2 网格。重算会更新 `results/` 中的相应文件。此后 `verify_paper(false)` 优先读取本地 `results/simulation.mat`，并重新写出减半区间和折中指标的 CSV。

## 数据与图表

`rod` 和 `disk` 分别代表轴向细棒和中面薄圆片。`s` 表示 d/R，`L_over_R` 表示 L/R，`ppm` 表示相对背景场的百万分之一。

| 论文位置 | 文件 | 内容 |
| --- | --- | --- |
| 式（14）、式（15）和图 4 | [sizes.csv](results/sizes.csv)、[fit.csv](results/fit.csv) | 各尺寸的最优间距、残差和拟合系数 |
| 图 2 | [profiles.csv](results/profiles.csv)、[tolerance.csv](results/tolerance.csv) | 场偏差、零点和互换间距的影响 |
| 表 2 | [half_intervals.csv](results/half_intervals.csv) | 线圈半径 100 mm 下的残差减半区间 |
| 图 3 | [minimax_checks.csv](results/minimax_checks.csv)、[minimax_profiles.csv](../paper/plots/minimax_profiles.csv) | 两种评价指标的网格极小值及曲线 |
| 表 3 | [triangle.csv](results/triangle.csv)、[convergence.csv](results/convergence.csv) | P2 和 Q5 收敛性、边界截断误差 |
| 图 4 | [spacing.csv](results/spacing.csv)、[scans_all.csv](results/scans_all.csv) | L/R = 0.30 的扫描及全部尺寸的扫描 |
| 图 5 | [simulation.mat](../paper/plots/results/simulation.mat) 中的 `S.map` | 子午面上的轴向和径向偏差 |

`coil_plots.m` 生成仿真诊断图。论文终稿使用 [paper/plots](../paper/plots) 内的归档数据和绘图脚本。若要用新结果替换绘图数据，运行复核后将 `results/simulation.mat` 和 `results/minimax_profiles.csv` 分别复制到 `../paper/plots/results/` 和 `../paper/plots/`，再按 [排版说明](../paper/README.md) 重绘。
