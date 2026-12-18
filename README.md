# 磁场补偿中样品形状对共轴双圆线圈最优间距的影响

电磁学课程论文

[阅读论文 PDF](paper.pdf) · [查看主要数据](matlab/results/sizes.csv) · [LaTeX 与插图](paper/) · [MATLAB 仿真](matlab/) · [独立复核](checks/)

## 为什么两种样品要向相反方向调距？

两只半径均为 $R$ 的共轴圆线圈同向通电。每次改变间距 $d$ 后重新调节电流，使中心处的线圈场恰好抵消均匀背景场。经典间距 $d=R$ 消去了中心轴向场的二次项，但棒端和圆片边缘仍有剩余场。

调距引入的二次项在轴上和中面上符号相反。要减小整个样品上的剩余场均方根，细棒需要拉开线圈，圆片需要靠拢。下表取 $L/R=0.30$，其中 $L$ 为细棒半长或圆片半径，数值来自[圆环积分](matlab/results/sizes.csv)。

| 样品 | 最优间距比 $d_*/R$ | 经典间距残差（ppm） | 最优间距残差（ppm） | 降幅 |
| --- | ---: | ---: | ---: | ---: |
| 轴向细棒 | 1.037541 | 2866.35 | 819.20 | 71.42% |
| 中面薄圆片 | 0.968798 | 1674.03 | 423.54 | 74.70% |

如果两种样品共用同一间距，先将每种样品的残差除以各自在经典间距下的残差，再使两个比值中较大的一个最小。在论文讨论的范围内，唯一的最优折中仍为 $d=R$。第 4.2 节和[图 3](paper/figures/criteria.pdf)还比较了直接取两者较大残差的情形。

## 如何复现

- **查看场分布**　将仓库下载到本地，用浏览器打开 [demo/index.html](demo/index.html)。切换细棒和圆片，对比经典间距与最优间距。圆柱预设用于探索厚度的影响。
- **核对数值**　[MATLAB 说明](matlab/README.md)列出论文图表、CSV 和计算脚本的对应关系。进入 `matlab/` 后运行 `verify_paper(false)` 可核对归档数据。完整重算使用 MATLAB R2024a 和 PDE Toolbox。
- **独立计算**　[Python 脚本](checks/README.md)可分别复核解析系数、圆环积分与五次矩形有限元结果。以下命令从仓库根目录运行。
- **编译论文**　在 `paper/` 中运行 `tectonic main.tex`，也可使用 XeLaTeX 和 BibTeX。[排版与绘图说明](paper/README.md)列出了各图的复绘步骤。

```sh
python -m pip install numpy
python checks/check_moments.py
python checks/rod_disk.py
python checks/coil_fem.py
```

本文数据来自理想细圆线圈模型的数值仿真。所有残差以背景磁场为基准，1 ppm 表示其百万分之一。

## 许可与引用

MATLAB、Python 代码和离线网页演示采用 [MIT 许可证](LICENSE)。论文正文、图件和数值表公开供阅读和复核，保留原有版权。

引用本研究时，请注明论文题名《磁场补偿中样品形状对共轴双圆线圈最优间距的影响》和[项目地址](https://github.com/JH-ustc/helmholtz-coil-spacing)。
