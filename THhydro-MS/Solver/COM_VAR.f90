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
!   - A. Babarit
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Solver/Core/COM_VAR.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
  MODULE COM_VAR

    IMPLICIT NONE

    ! --- Environment --------------------------------------------------
    ! Volumique mass of the fluid in KG/M**3
    REAL :: RHO
    ! Gravity
    REAL :: G
    ! depth of the domain
    REAL :: Depth
    ! Coordinates where the waves are measured
    REAL :: XEFF,YEFF,ZEFF    

    ! --- Geometrical quantities ---------------------------------------
    ! Mesh file
    CHARACTER*80 :: MESHFILE
    INTEGER :: LFILE
    ! No. of points in the surface mesh (set from TMesh in PREPARE_MESH)
    INTEGER :: NP
    ! No of total panels in the surface mesh
    INTEGER :: NFA
    !
    INTEGER :: IMX
    INTEGER :: IXX
    !!!!!!!!!
    !Symmetry: 0 for no symmetry and1 for symmetry
    INTEGER:: NSYMY
    !
    REAL :: ZER
    ! DIST(I) is the maximum distance (projection on XY plane!) of a panel I from other points
    REAL, DIMENSION(:), ALLOCATABLE :: DIST,TDIS
    !vertices of the panel (POINTER to Mesh%P for zero-copy access)
    INTEGER, DIMENSION(:), POINTER :: M1,M2,M3,M4
    ! Array of cordinates of points (POINTER to Mesh%X for zero-copy access)
    REAL, DIMENSION(:), POINTER :: X,Y,Z
    ! Normal vector (recomputed in GOMG)
    REAL, DIMENSION(:), ALLOCATABLE :: XN,YN,ZN
    ! Optimized integration points (recomputed in GOMG, DIFFERENT from Mesh%XM)
    REAL, DIMENSION(:), ALLOCATABLE :: XG,YG,ZG
    ! Array for surface area of the panels (recomputed in GOMG)
    REAL, DIMENSION(:), ALLOCATABLE :: AIRE
    
    ! --- Boundary value problem ---------------------------------------
    ! Period (set by SOLVE_BEM, read by green function subroutines)
    REAL :: T
    !$OMP THREADPRIVATE(T)

    ! --- Solver ------------------------------------------------------
    ! Which solver: (0) direct solver, (1): GMRES
    INTEGER:: Indiq_solver
    ! NOTE: ZPB, ZPS, ZIGB, ZIGS, ZIJ, AInv, w_previous moved to TBEMSolver (BEMTypes.f90)
    !
    REAL :: FSP,FSM,VSXP,VSYP,VSZP,VSXM,VSYM,VSZM
    ! Variable for storage of Greens function
    REAL :: SP1,SM1,SP2,SM2
    ! Variable for storage of Greens function
    REAL :: VSXP1,VSXP2,VSYP1,VSYP2,VSZP1,VSZP2
    REAL :: VSXM1,VSXM2,VSYM1,VSYM2,VSZM1,VSZM2
    !$OMP THREADPRIVATE(FSP,FSM,VSXP,VSYP,VSZP,VSXM,VSYM,VSZM)
    !$OMP THREADPRIVATE(SP1,SM1,SP2,SM2)
    !$OMP THREADPRIVATE(VSXP1,VSXP2,VSYP1,VSYP2,VSZP1,VSZP2)
    !$OMP THREADPRIVATE(VSXM1,VSXM2,VSYM1,VSYM2,VSZM1,VSZM2)
    !Values used in interpolation of infinite part of the Greens function
    INTEGER,PARAMETER :: NPINTE=4001
    REAL :: XR(328),XZ(46),APD1X(328,46),APD1Z(328,46),APD2X(328,46),APD2Z(328,46)   
    INTEGER:: NQ
    REAL:: CQ(NPINTE),QQ(NPINTE),AMBDA(31),AR(31)
    !$OMP THREADPRIVATE(NQ,CQ,QQ,AMBDA,AR)  ! Modified per-frequency by CINT/LISC
    
    ! --- Reading and writing units -----------------------------------
    ! File for visualization of potential
    INTEGER :: Sav_potential
       
  END MODULE COM_VAR