!--------------------------------------------------------------------------------------
!
!   NEMOH V1.0 - BVP solver - January 2014
!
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
!   - P. Guével
!   - J.C. Daubisse
!   - J. Singh
!   - A. Babarit  
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Solver/NEMOH.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   THhydro V1.0 - Solver
!
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
!
MODULE SOLMAIN

  IMPLICIT NONE
 
  CONTAINS
!---------------------------------------------------------------------------!
    SUBROUTINE Solver()
    USE MIdentification			! 在Common文件夹中的Identification.f90文件中
	USE COM_VAR, ONLY: RHO,G,NFA,NSYMY	! 在Solver文件夹的COM_VAR.f90文件中
    USE BEMTypes
    USE MMesh					! 在Common文件夹中的Mesh.f90文件中
    USE MBodyConditions
#ifndef GNUFORT
    USE iflport
#endif
    USE SOLVE_BEM
    USE OUTPUT
    USE INITIALIZATION
    USE OMP_LIB                 ! omp_get_max_threads, omp_get_thread_num
!
    IMPLICIT NONE
!   ID
    TYPE(TID)               :: ID
!   Body conditions
    TYPE(TBodyConditions)   :: BodyConditions
!   Kochin function
    INTEGER                 :: Ntheta
    REAL,DIMENSION(:),ALLOCATABLE :: Theta
!   Meshes
    TYPE(TMesh) :: Mesh
    TYPE(TMesh) :: MeshFS
!   Per-iteration working arrays (PRIVATE in parallel loop)
    COMPLEX,DIMENSION(:),ALLOCATABLE :: NVEL
!   Shared storage: saved results for sequential file write after parallel loop
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: PressureSaved, HKochinSaved, EtaSaved
!   Results
    REAL :: XEFF,YEFF
    INTEGER :: Nintegration
    REAL,DIMENSION(:,:),ALLOCATABLE :: NDS
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: Force
    REAL,DIMENSION(:),ALLOCATABLE :: line
!   Locals
    REAL                    :: PI
    INTEGER			        :: c,d,M,l,i,j,k
    REAL                    :: Discard
    COMPLEX,PARAMETER       :: II=CMPLX(0.,1.)
	REAL,DIMENSION(:,:),ALLOCATABLE :: VEL
	REAL,DIMENSION(:,:),ALLOCATABLE :: hdStatic
	COMPLEX					:: pForce
	CHARACTER(len = 2) 		:: cTemp1
    ! OpenMP: array of solver instances, one per thread
    INTEGER                 :: nThreads, myTid
    TYPE(TBEMSolver), ALLOCATABLE :: SolverList(:)

!
!   --- Initialisation -------------------------------------------------------------------------------------------------------------------------------------------------------------------
!     
    PI=4.*ATAN(1.)
    WRITE(*,*) ' '
    WRITE(*,'(A,$)') '  -> Initialisation ' 
!   Read case ID
    CALL ReadTID(ID,'ID.dat')	! 在Common文件夹中的Identification.f90文件中
!   Read Mesh
    CALL ReadTMesh(Mesh,ID)		! 在Common文件夹中的Mesh.f90文件中
!   Read Body Conditions
    CALL ReadTBodyConditions(BodyConditions,Mesh%Npanels*2**Mesh%Isym,ID%ID(1:ID%lID)//'/Normalvelocities.dat')	! 在Solver文件夹的BODYCONDITIONS.f90文件中
!   Initialize
    CALL INITIALIZE(ID,NFA,NSYMY,XEFF,YEFF,Mesh)	! 在Solver文件夹的INITIALIZATION.f90文件中
    WRITE(*,'(A,$)') '.'    ! 进度输出
!   Initialise Force matrix
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/mesh/Integration.dat')  ! 读取力积分文件
    READ(10,*) Nintegration ! 读取力积分工况数
    ALLOCATE(NDS(Nintegration,NFA*2**NSYMY))    ! 分配力积分工况矩阵内存
    DO i=1,Nintegration
        READ(10,*) (NDS(i,j),j=1,NFA*2**NSYMY)  ! 将文件中的法向偶极子强度（NDS）力积分核函数写入NDS矩阵
    END DO
    CLOSE(10)
!   Initialise Kochin function calculation
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/mesh/Kochin.dat')   ! 打开科钦函数文件
    READ(10,*) Ntheta   ! 此处角度Ntheta=0
    ALLOCATE(Theta(Ntheta)) ! 以下不计算科钦函数
    IF (Ntheta.GT.0) THEN        
        DO j=1,Ntheta
            READ(10,*) Theta(j)
        END DO        
    END IF
    CLOSE(10)
!   Initialise free surface calculation points
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/mesh/Freesurface.dat')  ! 打开自由表面函数文件
    READ(10,*) MeshFS%Npoints,MeshFS%Npanels    ! 读入节点数和面元数
    IF (MeshFS%Npoints.GT.0) THEN
        CALL CreateTMesh(MeshFS,MeshFS%Npoints,MeshFS%Npanels,1)    ! 生成MeshFS（Free Surface）结构体，存储自由表面数据
        DO j=1,MeshFS%Npoints
            READ(10,*) MeshFS%X(1,j),MeshFS%X(2,j)  ! 读入每个节点的坐标，这里MeshFS%X(3,j)已预设为0，不读入
        END DO
        DO j=1,MeshFS%Npanels
            READ(10,*) MeshFS%P(1,j),MeshFS%P(2,j),MeshFS%P(3,j),MeshFS%P(4,j)  ! 读入构成每个面元的4个节点号的索引
        END DO
    END IF
    CLOSE(10)
!   Initialise results table
    ALLOCATE(Force(Nintegration,Bodyconditions%Nproblems))  ! 分配存储力矩阵的内存
    Force(:,:)=0.   ! 力矩阵元素归零
    WRITE(*,*) '. Done !'
    WRITE(*,*) ' '
!
!   --- Solve BVPs and calculate forces (OpenMP parallel) -------------------------------
    nThreads = 1
!$  nThreads = omp_get_max_threads()   ! Use all available cores
    ALLOCATE(SolverList(nThreads))
    DO myTid = 1, nThreads
        CALL SolverList(myTid)%Init()
    END DO

    ! Shared storage: save results for deferred sequential file I/O
    ALLOCATE(PressureSaved(NFA*2**NSYMY, BodyConditions%Nproblems))
    ALLOCATE(HKochinSaved(MAX(1,NTheta), BodyConditions%Nproblems))
    ALLOCATE(EtaSaved(MAX(1,MeshFS%Npoints), BodyConditions%Nproblems))

    WRITE(*,*) ' -> Solve BVPs and calculate forces (threads:', nThreads, ')'
    WRITE(*,*) ' '

!$OMP PARALLEL DO PRIVATE(myTid, NVEL, j, c, i) SCHEDULE(DYNAMIC)
    DO j = 1, BodyConditions%Nproblems
        myTid = 1
!$      myTid = omp_get_thread_num() + 1

        ! Allocate thread-local NVEL on first use
        IF (.NOT. ALLOCATED(NVEL)) ALLOCATE(NVEL(NFA*2**NSYMY))

        DO c = 1, Mesh%Npanels*2**Mesh%Isym
            NVEL(c) = BodyConditions%NormalVelocity(c,j)
        END DO
        CALL SOLVE_BVP(j, ID, 2.*PI/BodyConditions%Omega(j), NVEL, &
            PressureSaved(:,j), &
            BodyConditions%Switch_Kochin(j), NTheta, Theta, &
            HKochinSaved(:,j), &
            BodyConditions%Switch_Freesurface(j), MeshFS, &
            BodyConditions%Switch_Potential(j), SolverList(myTid), &
            EtaSaved(:,j))
        DO i = 1, Nintegration
            DO c = 1, Mesh%Npanels*2**Mesh%Isym
                Force(i,j) = Force(i,j) - PressureSaved(c,j)*NDS(i,c)
            END DO
        END DO
    END DO
!$OMP END PARALLEL DO

    ! Cleanup solver instances
    DO myTid = 1, nThreads
        CALL SolverList(myTid)%Free()
    END DO
    DEALLOCATE(SolverList)

    WRITE(*,*) ' '
    WRITE(*,*) ' -> Writing per-problem output files (sequential) '

    ! Write all auxiliary files sequentially — no concurrency issues
    DO j = 1, BodyConditions%Nproblems
        IF (BodyConditions%Switch_Kochin(j) .EQ. 1) THEN
            CALL WRITE_KOCHIN(ID, j, HKochinSaved(:,j), NTheta, Theta)
        END IF
        IF (BodyConditions%Switch_Freesurface(j) .EQ. 1) THEN
            CALL WRITE_FS(ID, j, EtaSaved(:,j), MeshFS)
        END IF
        IF (BodyConditions%Switch_Potential(j) .EQ. 1) THEN
            CALL WRITE_POTENTIAL(ID, j, PressureSaved(:,j))
        END IF
    END DO

    DEALLOCATE(PressureSaved, HKochinSaved, EtaSaved)

    WRITE(*,*) ' '
    CLOSE(10)
    CLOSE(12)
!
!   --- Save results -------------------------------------------------------------------------------------------------------------------------------------------------------------------------
!
    WRITE(*,*) ' -> Save results ' 
    WRITE(*,*) ' '
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/results/Forces.dat')
    ALLOCATE(line(BodyConditions%Nproblems*2))
    DO c=1,Nintegration
        DO j=1,BodyConditions%Nproblems
            IF (Bodyconditions%Switch_type(j).NE.-1.) THEN
                line(2*j-1)=ABS(Force(c,j))
                line(2*j)=ATAN2(IMAG(Force(c,j)),REAL(Force(c,j)))
            ELSE
                line(2*j-1)=IMAG(Force(c,j))/BodyConditions%Omega(j)
                line(2*j)=-REAL(Force(c,j))
            END IF
        END DO
        WRITE(10,*) (line(j),j=1,2*BodyConditions%Nproblems)      
    END DO
    CLOSE(10)    

    ! NVEL is PRIVATE in parallel loop — auto-cleaned after parallel region
    DEALLOCATE(Force)
    DEALLOCATE(Theta)

!
!   --- hydrostatic matrix calculation -------------------------------------------------------------------------------------------------------------------------------------------------------------------------
!
!   
	WRITE(*,*) ' -> calculate hydrostatic matrix ' 
    WRITE(*,*) ' '
	ALLOCATE(VEL(Mesh%Npanels*2**Mesh%Isym,3))
	ALLOCATE(hdStatic(Nintegration,Nintegration))
    hdStatic=0
	DO j=1,Nintegration
        !WRITE(*,'(A,I5,A,I5,A,$)') ' integration ',j,' / ',Nintegration,' .'
		write( cTemp1,'(i2)' ) j
		OPEN(12,FILE=ID%ID(1:ID%lID)//'/mesh/pmode1_'//TRIM(adjustL(cTemp1))//'.dat')
		DO c=1,Mesh%Npanels*2**Mesh%Isym
			READ(12,*) (VEL(c,k),k=1,3)
		END DO
		CLOSE(12)
		DO i=1,Nintegration
			DO c=1,Mesh%Npanels*2**Mesh%Isym
				hdStatic(i,j)=hdStatic(i,j)-RHO*G*VEL(c,3)*NDS(i,c)
			END DO
		END DO
	END DO
	
	OPEN(10,FILE=ID%ID(1:ID%lID)//'/results/hydrostatic.dat')
	DO c=1,Nintegration
        WRITE(10,'( *(E16.7) )') (hdStatic(c,j),j=1,Nintegration)
	END DO
	CLOSE(10)
	
	DEALLOCATE(VEL,hdStatic)
!
!   --- Finalize -------------------------------------------------------------------------------------------------------------------------------------------------------------------------
!	
    IF (MeshFS%Npoints.GT.0) CALL DeleteTMesh(MeshFS)
    ! SolverList cleanup done above (after OMP END PARALLEL DO)
    CALL DEALLOCATE_DATA
!
    END SUBROUTINE
 
!----------------------------------------------------------------

!------------------------------------------------------------------

END MODULE