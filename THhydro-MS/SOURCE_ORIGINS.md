# THhydro-MS 源文件对应记录

比较对象为本地60阶参照使用的返修源码、课题组 GitHub 快照 [76d2ec1](https://github.com/zhengliu666/VLFS/tree/76d2ec1e31d3210353adfe79b15069eb39bf24c7) 和 Nemoh 官方存档 [22ff60c](https://github.com/LHEEA/Nemoh/tree/22ff60c06a4cf5f020c761d65cf864e3812f35da)。同时对照 2.0 历史提交 [c903d3f](https://github.com/LHEEA/Nemoh/tree/c903d3ffcddc0ceddbffacb4dbc7a5e2d8435ca1) 和 [cc682d9](https://github.com/LHEEA/Nemoh/tree/cc682d9847b459bc5a68471334e10b21d2d2d28f)。

行数用于定位共享实现。前两项的分子是归一化代码行序列的最长公共子序列长度，分母是本地返修文件的归一化行数。归一化忽略注释、空白和大小写，OpenMP 注释指令不参与比较。这不是字节一致性证明或原创率指标。末列针对 GitHub 历史快照与两个上游历史点，不针对返修文件。“—”表示本行未作整文件配对，拆分出的例程另行说明。

|返修源码|Nemoh 存档对应文件|共享行 / 本地行|历史 THhydro 对应文件|共享行 / 本地行|历史 THhydro 与两历史点代码行均相同|
|---|---|---:|---|---:|---|
|Main.f90|—|—|Main.f90|10/18|—|
|Common/Environment.f90|Common/Environment.f90|93/93|BEM/Common/Environment.f90|93/93|是|
|Common/Identification.f90|Common/Identification.f90|16/16|BEM/Common/Identification.f90|15/16|有差异|
|Common/MathUtils.f90|—|—|—|—|—|
|Common/Mesh.f90|Common/Mesh.f90|109/109|BEM/Common/Mesh.f90|109/109|是|
|Common/Results.f90|Common/Results.f90|213/241|BEM/Common/Results.f90|211/241|是|
|postProcessor/Compute_RAOs.f90|postProcessor/Compute_RAOs.f90|10/37|BEM/postProcessor/Compute_RAOs.f90|10/37|是|
|postProcessor/icamax.f|—|—|BEM/Interaction/icamax.f|30/30|—|
|postProcessor/IRF.f90|postProcessor/IRF.f90|123/123|BEM/postProcessor/IRF.f90|123/123|是|
|postProcessor/linear_sol.f90|—|—|BEM/Interaction/linear_sol.f90|87/87|—|
|postProcessor/Plot_WaveElevation.f90|postProcessor/Plot_WaveElevation.f90|105/106|BEM/postProcessor/Plot_WaveElevation.f90|105/106|是|
|postProcessor/POSTMAIN.f90|postProcessor/Main.f90|38/61|BEM/postProcessor/POSTMAIN.f90|44/61|有差异|
|postProcessor/scabs1.f|—|—|BEM/Interaction/scabs1.f|6/6|—|
|preProcessor/Integration.f90|preProcessor/Integration.f90|57/101|BEM/preProcessor/Integration.f90|58/101|有差异|
|preProcessor/PreBodyConditions.f90|preProcessor/BodyConditions.f90|85/108|BEM/preProcessor/PreBodyConditions.f90|88/108|有差异|
|preProcessor/PREMAIN.f90|preProcessor/Main.f90|231/279|BEM/preProcessor/PREMAIN.f90|256/279|有差异|
|preProcessor/PreMesh.f90|preProcessor/Mesh.f90|220/229|BEM/preProcessor/PreMesh.f90|221/229|有差异|
|Solver/ALLOCATE_DATA.f90|Solver/Core/ALLOCATE_DATA.f90|7/7|BEM/Solver/ALLOCATE_DATA.f90|7/7|是|
|Solver/BEMTypes.f90|—|—|—|—|—|
|Solver/BODYCONDITIONS.f90|Solver/Core/Bodyconditions.f90|69/69|BEM/Solver/Bodyconditions.f90|67/69|有差异|
|Solver/COM_VAR.f90|Solver/Core/COM_VAR.f90|29/32|BEM/Solver/COM_VAR.f90|29/32|是|
|Solver/COMPUTE_GREEN_FD.f90|Solver/Core/COMPUTE_GREEN_FD.f90|1531/1538|BEM/Solver/COMPUTE_GREEN_FD.f90|1531/1538|是|
|Solver/COMPUTE_GREEN_FREESURFACE.f90|Solver/Core/COMPUTE_GREEN_FREESURFACE.f90|923/924|BEM/Solver/COMPUTE_GREEN_FREESURFACE.f90|922/924|是|
|Solver/COMPUTE_GREEN_INFD.f90|Solver/Core/COMPUTE_GREEN_INFD.f90|277/288|BEM/Solver/COMPUTE_GREEN_INFD.f90|276/288|是|
|Solver/COMPUTE_KOCHIN.f90|Solver/Core/COMPUTE_KOCHIN.f90|110/112|BEM/Solver/COMPUTE_KOCHIN.f90|110/112|是|
|Solver/COMPUTE_POTENTIAL_DOMAIN.f90|Solver/Core/COMPUTE_POTENTIAL_DOMAIN.f90|50/52|BEM/Solver/COMPUTE_POTENTIAL_DOMAIN.f90|50/52|是|
|Solver/DEALLOCATE_DATA.f90|Solver/Core/DEALLOCATE_DATA.f90|4/6|BEM/Solver/DEALLOCATE_DATA.f90|4/6|是|
|Solver/ELEMENTARY_FNS.f90|Solver/Core/ELEMENTARY_FNS.f90|51/52|BEM/Solver/ELEMENTARY_FNS.f90|51/52|是|
|Solver/INITIALIZATION.f90|Solver/Core/INITIALIZATION.f90|36/38|BEM/Solver/INITIALIZATION.f90|36/38|是|
|Solver/linpack_aux.f90|—|—|—|—|—|
|Solver/M_SOLVER.f90|Solver/Core/M_SOLVER.f90|47/47|BEM/Solver/M_SOLVER.f90|47/47|是|
|Solver/OUTPUT.f90|Solver/Core/OUTPUT.f90|78/78|BEM/Solver/OUTPUT.f90|73/78|有差异|
|Solver/PREPARE_MESH.f90|Solver/Core/PREPARE_MESH.f90|127/135|BEM/Solver/PREPARE_MESH.f90|127/135|是|
|Solver/SOLCommonFunc.f90|—|—|—|—|—|
|Solver/SOLMAIN.f90|Solver/NEMOH.f90|99/177|BEM/Solver/SOLMAIN.f90|104/177|有差异|
|Solver/SOLVE_BEM_FD_DIRECT.f90|Solver/Core/SOLVE_BEM_FD_DIRECT.f90|111/221|BEM/Solver/SOLVE_BEM_FD_DIRECT.f90|111/221|是|
|Solver/SOLVE_BEM_INFD_DIRECT.f90|Solver/Core/SOLVE_BEM_INFD_DIRECT.f90|100/229|BEM/Solver/SOLVE_BEM_INFD_DIRECT.f90|100/229|是|
|Solver/SOLVE_BEM.f90|Solver/Core/SOLVE_BEM.f90|62/77|BEM/Solver/SOLVE_BEM.f90|62/77|有差异|

`SOLCommonFunc` 内的 CREK、VNS、COFINT 在官方 Solver/NEMOH.f90 中有对应例程；MathUtils 集中的 PL2、CrossProduct、calNorme、X0 分别可在上游 Green、网格或边界条件文件中找到。`BEMTypes` 是本地管理求解工作区的类型模块，`linpack_aux` 未被当前 GNU 构建脚本编入。
