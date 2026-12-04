!--------------------------------------------------------------------------------------
!
!   Copyright 2014 Ecole Centrale de Nantes, 1 rue de la Noë, 44300 Nantes, France
!
!   Licensed under the Apache License, Version 2.0 (the "License");
!   you may not use this file except in compliance with the License.
!   You may obtain a copy of the License at
!
!       http://www.apache.org/licenses/LICENSE-2.0
!
!   Unless required by applicable law or agreed to in writing, software
!   distributed under the License is distributed on an "AS IS" BASIS,
!   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!   See the License for the specific language governing permissions and
!   limitations under the License. 
!
!   Contributors list:
!   - G. Delhommeau
!   - J. Singh  
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Solver/Core/INITIALIZATION.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
! 
!
!--------------------------------------------------------------------------------------
MODULE INITIALIZATION

IMPLICIT NONE

CONTAINS
!---------------------------------------------------------------------------
    SUBROUTINE INITIALIZE(ID,NF,NSYM,XF,YF,Mesh)
!
    USE MIDENTIFICATION
    USE COM_VAR
    USE PREPARE_MESH
    USE MMesh
	USE SOLCommonFunc
!
    IMPLICIT NONE
!   ID
    TYPE(TID) :: ID
!   Geometry
    INTEGER :: NF,NSYM	! 输出参数NF：面元数量；NSYM：对称性标志
    REAL :: XF,YF	! 输出参数：参考点坐标
    TYPE(TMesh) :: Mesh	! 输入参数：网格数据
!
!   Read input file and geometry
    OPEN(10,file=ID%ID(1:ID%lID)//'/THhydro.inp',form='formatted',status='old')
    READ(10,*)
    READ(10,*) RHO		! 读取流体密度，公共变量COM_VAR
    READ(10,*) G		! 读取重力加速度，公共变量COM_VAR
    READ(10,*) DEPTH	! 读取水深，公共变量COM_VAR
    READ(10,*) XF,YF	! 读取参考点坐标，输出参数
    CLOSE(10)
    OPEN(10,file=ID%ID(1:ID%lID)//'/input.txt',form='formatted',status='old')
    READ(10,*) 
    CLOSE(10)   
    XEFF=XF				! 设置参考点x坐标，公共变量COM_VAR
    YEFF=YF				! 设置参考点y坐标，公共变量COM_VAR
    NFA=Mesh%Npanels	! 获取面元总数，公共变量COM_VAR
    NP=Mesh%Npoints		! 获取节点总数，公共变量COM_VAR
    NSYMY=Mesh%Isym		! 获取对称性标志，公共变量COM_VAR
    IF (NSYMY.NE.1) NSYMY=0	! 标准化对称性标志，非1则设为0
    IF (NSYMY.EQ.1) YEFF=0	! 如果对称，将y参考点设为0
    NF=NFA				! 输出面元数量，输出参数
    NSYM=NSYMY			! 输出对称性标志，输出参数
!   Initialize
    CALL ALLOCATE_DATA	! 在Solver文件夹中的ALLOCATE_DATA.f90文件中
    ! w_previous=-1.  ! Moved to TBEMSolver%Init (BEMTypes.f90)
    CALL PRE_PROC_MESH(Mesh)	! 在Solver文件夹中的PREPARE_MESH.f90文件中
    CALL CREK	! 在Solver文件夹中的SOLCommonFunc.f90文件中
!
    END SUBROUTINE INITIALIZE  

END MODULE INITIALIZATION