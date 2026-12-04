!--------------------------------------------------------------------------------------
!
!   THhydro V1.0 - Main
!   based on the open-src software NEMOH
!
!--------------------------------------------------------------------------------------
!
!   @author: Xiaoqiang Wang
!
!--------------------------------------------------------------------------------------
!
    PROGRAM Main
!
    USE PREMAIN    ! 导入预处理模块
    USE SOLMAIN    ! 导入求解器模块
    USE POSTMAIN   ! 导入后处理模块
!
    IMPLICIT NONE  ! 隐式声明无，要求所有变量必须显式声明
!
!	Preprocessor
	WRITE(*,*) ''
	WRITE(*,*) ' ---------- Pre-Process ----------'
	WRITE(*,*) ''
    CALL preProcessor()  ! 调用预处理子程序，进行数据准备和网格生成等
!	Solve BVP problem
	WRITE(*,*) ''
	WRITE(*,*) ' ---------- Solve-Process ----------'
	WRITE(*,*) ''
    CALL Solver()        ! 调用求解器子程序，求解边界值问题（BVP）
!	Postprocessor
	WRITE(*,*) ''
	WRITE(*,*) ' ---------- Post-Process ----------'
	WRITE(*,*) ''
    CALL postProcessor() ! 调用后处理子程序，进行结果分析和输出
!
    END PROGRAM Main    ! 主程序结束
