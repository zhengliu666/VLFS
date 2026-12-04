# THhydro-MS 论文复现版

论文版本标签为 [Thhydro-MS-v1.0.0](https://github.com/zhengliu666/VLFS/tree/Thhydro-MS-v1.0.0/THhydro-MS)。

本目录包含 THhydro 中的频域模态叠加计算程序和论文返修所用箱体算例。材料对应《工程力学》稿件 2026-0484。本仓库历史提交 76d2ec1e31d3210353adfe79b15069eb39bf24c7 保存了另一套带多体相互作用与有限元入口的 THhydro 历史快照；论文使用此目录内的独立入口。

## 编译与复算

已验证环境为 Windows x64、GNU Fortran 15.2（MinGW-w64，含 OpenMP 运行库）及 Python 3。将 gfortran 和运行库所在 bin 目录加入 PATH。在本目录执行以下命令。脚本使用 Python 标准库并调用 gfortran，以 -O2、-fopenmp 编译。

```powershell
python verify.py finite60modes
python verify.py all
```

首条命令复算一个最短波斜浪例子。第二条复算全部三组。脚本将输入复制到临时工作目录，对该配置的五类 Tecplot 输出进行逐字节验证。换用编译器、处理器或浮点优化选项时宜采用数值容差比较。

| 输入目录 | 计算范围 | 对照用途 |
|---|---|---|
| examples/finite40 | 水深58.5 m，30模态，10频率、4浪向 | 有限水深箱体位移与水动力 |
| examples/deep12 | 无限水深，30模态，3频率、4浪向 | 无限水深分支 |
| examples/finite60modes | 水深58.5 m，60模态，最短波、60° | 高阶模态参照 |

各例使用720个5 m湿表面面元。THhydro.inp 给出环境和工况，mesh 内提供节点、面元、干模态、频率以及广义质量和刚度。validation 中保存返回的位移响应、附加质量与辐射阻尼、绕射力、入射波力和总激励。位移文件中的复坐标按实部、虚部输出。有限水深加速分支要求规则平底、均匀方形网格，其他几何需另行处理。

## 来源、修改与授权

THhydro-MS自有代码著作权人：陶慕轩、王晓强、刘政。自有代码按[Apache License 2.0](LICENSE)发布。继承的Nemoh 2.0系列代码保留其原版权及[归属声明](NOTICE.txt)。第三方数值例程遵循各自的许可条款，详见[第三方许可说明](THIRD_PARTY.md)和[模块来源对照](SOURCE_ORIGINS.md)。
