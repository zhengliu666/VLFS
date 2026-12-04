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
!   - J. Singh
!   - G. Delhommeau 
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Solver/Core/ALLOCATE_DATA.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!	为后续的边界元计算预分配所有必要的数组内存空间
!
!--------------------------------------------------------------------------------------
    SUBROUTINE ALLOCATE_DATA

      USE COM_VAR	! 在Solver文件夹中COM_VAR.f90文件中

	! NOTE: X, Y, Z are now POINTERs to Mesh%X (see PREPARE_MESH)
	! NOTE: M1, M2, M3, M4 are now POINTERs to Mesh%P (see PREPARE_MESH)
	! Array of centre of gravity for each panel (optimized integration pts)
	  ALLOCATE(XG(2*NFA),YG(2*NFA),ZG(2*NFA))	! 每个面元的中心点坐标，2*NFA：考虑对称性后可能的面元总数
	! Array for surface area of the panels
	  ALLOCATE(AIRE(NFA))	! 每个面元的面积
	! Normal vector
	  ALLOCATE(XN(NFA),YN(NFA),ZN(NFA))	! 每个面元的单位法向量分量
	! DIST(I) is the maximum distance (projection on XY plane!) of a panel I from other points 
	  ALLOCATE(DIST(NFA),TDIS(NFA)) !  DIST(I): 第I个面元到其他点的最大投影距离（在XY平面上）；TDIS: 可能用于临时存储或特殊用途的距离
	!  NOTE: ZIGB, ZIGS, ZPB, ZPS, ZIJ, AInv are now allocated by TBEMSolver%Init (BEMTypes.f90)

    END SUBROUTINE
