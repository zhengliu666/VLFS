# THhydro-MS 来源与许可核定

## Nemoh 版本与归属

THhydro-MS 的水动力实现继承自法国南特中央理工学院 LHEEA 的 Nemoh 2.0 系列。官方存档中的提交 bab34c1d3be82532363354455bcedda273c23f11 明确标记“NEMOH v2.0”。与课题组历史仓库的对应源码比较，两个不同的后续上游提交 c903d3ffcddc0ceddbffacb4dbc7a5e2d8435ca1 和 cc682d9847b459bc5a68471334e10b21d2d2d28f 均有同样20个文件代码行序列一致（30个配对，忽略空白、大小写和注释）。部分早期特征也能区分此代码与官方旧仓库最终状态。历史导入记录仍不足以认定唯一提交。逐文件对应见 SOURCE_ORIGINS.md。

官方历史来源：[v2.0 提交](https://github.com/LHEEA/Nemoh/commit/bab34c1d3be82532363354455bcedda273c23f11) · [可核对的2.0系列快照](https://github.com/LHEEA/Nemoh/tree/c903d3ffcddc0ceddbffacb4dbc7a5e2d8435ca1) · [课题组历史快照](https://github.com/zhengliu666/VLFS/tree/76d2ec1e31d3210353adfe79b15069eb39bf24c7)

### 模块范围

| 范围 | 来源和改动 |
|---|---|
| 环境、网格、基本水动力 | Common/Environment、Common/Mesh、Solver/M_SOLVER 和 postProcessor/IRF 等的代码行可与官方旧版直接匹配。有限水深、无限水深和自由面 Green 函数的核心例程有大量旧版代码。 |
| 前处理与求解器 | 基于旧版网格、边界条件、广义力积分以及有限／无限水深边界元求解框架扩展。THhydro-MS 接入结构干模态，将振型投影到湿表面；当前实现增加规则平底面元积分、系数复用及对应的求解器工作区。共用数学例程可追溯到多个旧版文件，即使其文件名发生改变。 |
| 模态响应与实现贡献 | 官方旧版 postProcessor/Compute_RAOs.f90 对响应数组置零。THhydro-MS 在这一入口组装含结构质量、刚度、静水恢复和辐射系数的复动力矩阵，求解广义坐标以重构位移。返修版进一步修正同频多浪向 LU 回代。上述工作基于成熟的模态叠加理论和第三方线性代数例程。 |
| 返修数值设置 | 相对本地原版，Compute_RAOs.f90 修正多浪向回代，POSTMAIN.f90 将输出标记为实部、虚部；两个直接边界元求解分支及 BEMTypes.f90 加入规则网格面积分和缓存；COM_VAR.f90 将绘图配置角积分点从251改为4001。60阶试验属于新增输入及验证数据。 |

### 许可证

Nemoh 2.0 系列继承部分的项目级许可证为 Apache License 2.0。官方 LICENSE、NOTICE 和课题组历史快照内的版权头相互印证。本版本已给对应文件补入旧版归属声明及修改说明，并附 Nemoh 许可证与 NOTICE。后续官方 v3.0 改用 GPLv3。THhydro-MS自有代码的著作权人为陶慕轩、王晓强、刘政，自有代码按[Apache License 2.0](LICENSE)发布。下列第三方例程保留各自条款。

[Nemoh 旧版 LICENSE](https://github.com/LHEEA/Nemoh/blob/c903d3ffcddc0ceddbffacb4dbc7a5e2d8435ca1/LICENSE.txt) · [旧版 NOTICE](https://github.com/LHEEA/Nemoh/blob/22ff60c06a4cf5f020c761d65cf864e3812f35da/NOTICE.txt) · [Apache-2.0 第4节](https://www.apache.org/licenses/LICENSE-2.0#redistribution) · [官方 v3.0 说明](https://lheea.gitlab.io/Nemoh/introduction.html)

| 第三方文件 | 核定依据和发布说明 |
|---|---|
| postProcessor/linear_sol.f90 | CGEFA、CGESL 的本地文件头和 John Burkardt 的 Fortran90 LINPACK_C 发布页均声明 GNU LGPL，未指定版本号。依据 LGPL 2.1 第13条，本源码包按2.1版分发该部分，随附 LICENSES/LGPL-2.1.txt，并保留原作者及许可声明。此选择仅针对本次分发。若另发编译后的程序，还须考虑该许可证第6条关于用户重新链接等要求。[作者发布页](https://people.math.sc.edu/Burkardt/f_src/linpack_c/linpack_c.html) · [GNU LGPL 2.1](https://www.gnu.org/licenses/old-licenses/lgpl-2.1.html) |
| postProcessor/icamax.f | Jack Dongarra 的 Reference BLAS 例程。忽略换行格式和行尾空白，包含注释的文件全文与官方历史提交 61e82a389d6bdbdb610d200153937c38c6f6051a 中的文件一致。同提交的三条款 BSD 许可证已原样附于 LICENSES/Reference-LAPACK-61e82a3.txt，包含田纳西大学的版权声明。该提交用于证明源码与条款的对应关系。[匹配源码](https://github.com/Reference-LAPACK/lapack/blob/61e82a389d6bdbdb610d200153937c38c6f6051a/BLAS/SRC/icamax.f) · [同一提交的许可证](https://github.com/Reference-LAPACK/lapack/blob/61e82a389d6bdbdb610d200153937c38c6f6051a/LICENSE) |
| postProcessor/scabs1.f | 保留 Reference BLAS 作者组署名，代码行与 Reference-LAPACK v3.6.0 对应例程一致。随附该版许可证 LICENSES/Reference-LAPACK-v3.6.0.txt。[SCABS1 源码](https://github.com/Reference-LAPACK/lapack/blob/v3.6.0/BLAS/SRC/scabs1.f) · [对应许可证](https://github.com/Reference-LAPACK/lapack/blob/v3.6.0/LICENSE) |
| Solver/linpack_aux.f90 | 包内另有同名功能的辅助实现。build_gnu.py 显式排除此文件，GNU 构建实际使用上列 postProcessor 内的例程。 |

## 论文可用表述

THhydro-MS 的势流边界元部分继承自 LHEEA 的 Nemoh 2.0 系列（Apache-2.0）。在其网格处理、自由面 Green 函数和辐射／绕射求解流程上，程序接入干模态边界条件与广义力投影，组装并求解频域模态运动方程。返修版本修正同频多浪向回代，并针对规则平底网格改进波浪项面积分及系数复用。本文版本见 [Thhydro-MS-v1.0.0](https://github.com/zhengliu666/VLFS/tree/Thhydro-MS-v1.0.0/THhydro-MS)。
