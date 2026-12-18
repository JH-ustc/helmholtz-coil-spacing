# 论文排版与插图

[终稿 PDF](../paper.pdf) 共 8 页。正文及附录在 [main.tex](main.tex)，文献条目在 [references.bib](references.bib)。编译直接读取 `figures/` 下的五幅矢量图，无需启动 MATLAB。

## 编译

在本目录运行 `tectonic main.tex`，或在配置好 ctex 和 gbt7714 的 TeX Live 环境中运行 `latexmk -xelatex main.tex`。输出为 `main.pdf`。首次运行 Tectonic 可能需要下载宏包。

也可按以下顺序手动编译。

```sh
xelatex main.tex
bibtex main
xelatex main.tex
xelatex main.tex
```

Windows 下优先使用宋体、黑体等中文字体，其余环境可回退到 Fandol。不同字体可能影响分页。标题、页眉和 PDF 文档标题均取自 `\title`。仓库版保留空的 `\author{}`，编译后不显示署名。

## 图件与源数据

| 论文图号 | PDF | 生成方式 |
| --- | --- | --- |
| 图 1 | [线圈与样品](figures/model.pdf) | [make_model.py](plots/make_model.py) 使用 ReportLab 和 Windows 字体绘制 |
| 图 2 | [棒、片场偏差](figures/profiles.pdf) | `S.profiles` 和 `S.tolerance` |
| 图 3 | [折中准则](figures/criteria.pdf) | [minimax_profiles.csv](plots/minimax_profiles.csv) 中间距比为 0.98 至 1.04 的 61 个圆环积分点 |
| 图 4 | [间距与尺寸扫描](figures/spacing.pdf) | `S.scan`、`S.results` 和 `S.tolerance` |
| 图 5 | [子午面剩余场](figures/field.pdf) | `S.map` 中的轴向和径向场 |

变量 `S` 保存在 [simulation.mat](plots/results/simulation.mat) 中。若要重新计算数据，见 [MATLAB 仿真说明](../matlab/README.md)。

## 复绘

将 MATLAB 当前目录切换到 `paper/plots/`。运行 `curve_plots` 会重绘图 2 至 4。若要连同图 5 一起重绘，运行以下命令。

```matlab
paper_plots(fullfile('..','figures'))
verify_exported
```

重绘会更新对应 PDF 和 `plots/results/` 下图 2 至 4 的可编辑 FIG 文件。验证脚本将三幅 FIG 的曲线与源数据逐项比较。归档时使用了宋体、黑体和 Times New Roman。

仓库内图 2 和图 4 的 PDF 已校正字符映射。若 MATLAB 重新导出后复制坐标标签时发现 ρ、η、∗ 变为其他字符，可在 `paper/plots/` 中运行以下命令，然后重新编译正文。

```sh
python -m pip install "pypdf>=6,<7"
python fix_labels.py
```

该脚本只处理已知的 MATLAB 单符号字体映射。若需重绘图 1，可在同一目录安装 `reportlab` 并运行 `python make_model.py`，脚本会读取 Windows 字体目录中的宋体与 Times New Roman。
