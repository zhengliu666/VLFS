!--------------------------------------------------------------------------------------
!
!   NEMOH V1.0 - preProcessor - January 2014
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
!   - A. Babarit  
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): preProcessor/Main.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   THhydro V1.0 - preProcessor
!
!--------------------------------------------------------------------------------------
!
!   @author: Xiaoqiang Wang
!
!--------------------------------------------------------------------------------------
!
MODULE PREMAIN

  IMPLICIT NONE
 
  CONTAINS
!---------------------------------------------------------------------------!
    SUBROUTINE preProcessor()!
    USE MEnvironment        ! From Common folder: Environment.f90
    USE MIdentification     ! From Common folder: Identification.f90
    USE PreMMesh            ! From preProcessor folder: PreMesh.f90
    USE PreBodyConditions   ! From preProcessor folder: PreBodyConditions.f90
    USE Integration         ! From preProcessor folder: Integration.f90
!
    TYPE(TID) :: ID                     ! Calculation identification data, from MIdentification module
    TYPE(TMesh) :: Mesh                 ! Mesh data structure, from PreMMesh module
    TYPE(TEnvironment) :: Environment   ! Environment data structure, from MEnvironment module
!   Wave frequencies
    INTEGER :: Nw,Nw1,Nw2               ! Nw: total wave frequencies, Nw1: linear range freq count, Nw2: discrete freq count
    REAL :: wmin,wmax                   ! Minimum and maximum wave frequencies for linear range
    REAL,DIMENSION(:),ALLOCATABLE :: w  ! Wave frequency array
!   Case definition structure for radiation and integration cases
    TYPE TCase
        INTEGER :: Body                ! Body index
        INTEGER :: ICase               ! Case type indicator
        INTEGER :: Mode                ! Motion mode index
        REAL,DIMENSION(3) :: Direction ! Direction vector
        REAL,DIMENSION(3) :: Axis      ! Rotation axis
    END TYPE
!   Radiation cases
    INTEGER :: Nradiation                                   ! Number of radiation cases
    TYPE(TCase),DIMENSION(:),ALLOCATABLE :: RadCase        ! Radiation case array
    COMPLEX,DIMENSION(:),ALLOCATABLE :: NVEL               ! Normal velocity array (temporary)
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: NormalVelocity   ! Normal velocities for all panels
!   Diffraction cases
    INTEGER :: Nbeta,Nbeta1,Nbeta2                          ! Nbeta: total directions, Nbeta1: linear, Nbeta2: discrete
    REAL :: betamin,betamax                                 ! Min and max wave directions for linear range
    REAL,DIMENSION(:),ALLOCATABLE :: beta                  ! Wave direction array (radians)
    COMPLEX,DIMENSION(:),ALLOCATABLE :: Pressure           ! Diffraction pressure on panels
!   Force integration cases
    INTEGER :: Switch_Potential                             ! Potential type switch (0: rankine, 1: green)
    INTEGER :: Nintegration                                 ! Number of force integration cases
    TYPE(TCase),DIMENSION(:),ALLOCATABLE :: IntCase        ! Force integration case array
    REAL,DIMENSION(:),ALLOCATABLE :: NDS                   ! Normal dipole strength per panel
    REAL,DIMENSION(:,:),ALLOCATABLE :: FNDS                ! NDS matrix for all integration cases
!   Froude Krylov forces
    COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: FKforce        ! FK forces array (freq, dir, case)
!   Free surface visualisation
    INTEGER :: Switch_FreeSurface                           ! Flag for free surface output
    INTEGER :: Nx,Ny                                       ! Grid points in x and y directions
    REAL :: Lx,Ly                                          ! Domain size in x and y directions
!   Kochin function (far-field wave pattern)
    INTEGER :: Switch_Kochin                                ! Flag for Kochin function calculation
    INTEGER :: NTheta                                      ! Number of angular directions
    REAL :: Thetamin,Thetamax                               ! Angular range (degrees)
!   Other local variables
    INTEGER :: M,N
    INTEGER :: i,j,c,d,k
    INTEGER :: jrad,jint
    REAL :: PI
	character(len = 2) :: cTemp1,cTemp2
    character(len=80) :: infile,outfile
!
    PI=4.*ATAN(1.)
!
!   --- Initialize and read input datas ----------------------------------------------------------------------------------------
!
    CALL ReadTID(ID,'ID.dat')                                         ! Read calculation ID from file, from Common/Identification.f90
    CALL ReadTMesh(Mesh,ID)                                            ! Read mesh data, from preProcessor/PreMesh.f90
    CALL ReadTEnvironment(Environment,ID%ID(1:ID%lID)//'/THhydro.inp') ! Read environment data, from Common/Environment.f90
!------------------------------------------------------------------------------------------------------------------------------
!   Read number of radiation cases, number of force integration cases, 
!   range of considered wave frequencies and diffraction cases,
!   and directions for Kochin function calculation
!---------------------------------------------------------------------------------------------------------------------------------
    Nradiation=0   ! Initialize radiation case counter
    Nintegration=0 ! Initialize force integration case counter
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/THhydro.inp')
    DO c=1,7   ! Skip first 7 header lines
        READ(10,*)
    END DO
    DO c=1,Mesh%Nbodies   ! Loop over all bodies
        DO i=1,3           ! Skip 3 lines per body
            READ(10,*)
        END DO
        READ(10,*) M     ! Number of radiation modes (M >= 6)
        Nradiation=Nradiation+M   ! Accumulate radiation cases
        READ(10,*) M     ! Number of force integration modes
        Nintegration=Nintegration+M  ! Accumulate integration cases
        READ(10,*) M
        DO i=1,M
            READ(10,*)
        END DO
    END DO
    READ(10,*)
    !READ(10,*) Nw1,wmin,wmax
    READ(10,*) Nw1,Nw2     ! Nw1: linear freq points, Nw2: discrete freq points
    Nw=Nw1+Nw2             ! Total wave frequencies
    ALLOCATE(w(Nw))        ! Allocate frequency array
    READ(10,*) wmin,wmax,(w(j),j=Nw1+1,Nw)  ! Read freq range and discrete values
    IF (Nw1.GT.1) THEN     ! Generate linear frequency range
        DO j=1,Nw1
            w(j)=wmin+(wmax-wmin)*(j-1)/(Nw1-1)
        END DO
    ELSEIF (Nw1.EQ.1) THEN  ! Single linear frequency point
        w(1)=wmin
    END IF
    READ(10,*) Nbeta1,Nbeta2   ! Nbeta1: linear directions, Nbeta2: discrete
    Nbeta=Nbeta1+Nbeta2        ! Total wave directions
    ALLOCATE(beta(Nbeta))      ! Allocate direction array
    READ(10,*) betamin,betamax,(beta(j),j=Nbeta1+1,Nbeta)
    IF (Nbeta1.GT.1) THEN      ! Generate linear direction range
        DO j=1,Nbeta1
            beta(j)=(betamin+(betamax-betamin)*(j-1)/(Nbeta1-1))
        END DO
    ELSEIF (Nbeta1.EQ.1) THEN   ! Single linear direction
        beta(1)=betamin
    END IF
    beta=beta*PI/180.       ! Convert directions from degrees to radians
    ! Deep water option currently handled by Matlab pre-processing
    READ(10,*)
    READ(10,*)
    READ(10,*) Switch_Potential
    READ(10,*) Ntheta,thetamin,thetamax
    IF (NTheta.GT.0) THEN
        Switch_Kochin=1
    ELSE
        Switch_Kochin=0
    END IF
    READ(10,*) Nx,Ny,Lx,Ly  ! Free surface grid: Nx,Ny=points; Lx,Ly=domain size
    IF (Nx.GT.0) THEN
        Switch_FreeSurface=1
    ELSE
        Switch_FreeSurface=0
    END IF
    CLOSE(10)
!--------------------------------------------------------------------------
!   Re-read input file and store radiation and integration cases
!--------------------------------------------------------------------------
    ALLOCATE(RadCase(Nradiation))
    ALLOCATE(IntCase(Nintegration))
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/THhydro.inp')
    DO c=1,7
        READ(10,*)
    END DO
    jrad=0
    jint=0
    DO c=1,Mesh%Nbodies
        DO i=1,3
            READ(10,*)
        END DO
        READ(10,*) M     ! Number of radiation modes
        DO i=1,M
			RadCase(jrad+i)%ICase=3
			RadCase(jrad+i)%Body=c
			RadCase(jrad+i)%Mode=i				
        END DO
        jrad=jrad+M
        READ(10,*) M     ! Number of integration modes
        DO i=1,M
			IntCase(jint+i)%ICase=3
			IntCase(jint+i)%Body=c
            IntCase(jint+i)%Mode=i
        END DO
        jint=jint+M
        READ(10,*) M
        DO i=1,M
            READ(10,*)
        END DO
    END DO
    CLOSE(10)
!--------------------------------------------------------------------------------
!   Print summary of calculation case
!--------------------------------------------------------------------------------
    WRITE(*,*) ' '
    WRITE(*,*) ' Summary of calculation'
    WRITE(*,*) ' '
    IF (Environment%Depth.GT.0.) THEN
        WRITE(*,'(A,F7.2,A)') '  ->  Water depth = ',Environment%Depth,' m'
    ELSE
        WRITE(*,'(A)') '  ->  Infinite water depth'
    END IF
    WRITE(*,'(A,I5,A)') '  ->',Nw,' wave frequencies'
    WRITE(*,'(A,I5,A)') '  ->',Nbeta,' wave directions'
    WRITE(*,'(A,I5,A)') '  ->',Nradiation,' radiation problems'
    WRITE(*,'(A,I5,A)') '  ->',Nintegration,' forces'
    WRITE(*,*) ' '
	
!----------------------------------------------------------------------------------------------------
!   Generate panel mode file for case 1,2,3
!   Convert node-based mode files to panel-based mode files
!----------------------------------------------------------------------------------------------------
    DO j=1,Nradiation
        write( cTemp1,'(i2)' ) RadCase(j)%Body   ! Convert body index to 2-digit string
        write( cTemp2,'(i2)' ) INT(RadCase(j)%Mode)  ! Convert mode index to 2-digit string
        infile=ID%ID(1:ID%lID)//'/mesh/mode'//TRIM(adjustL(cTemp1))//'_'//TRIM(adjustL(cTemp2))//'.dat'
        outfile=ID%ID(1:ID%lID)//'/mesh/pmode'//TRIM(adjustL(cTemp1))//'_'//TRIM(adjustL(cTemp2))//'.dat'
        CALL ComputePmode(Mesh,infile,outfile)   ! From Integration module
    END DO

!-------------------------------------------------------------------------------------------------
!   Generate force integration file
!   Compute normal dipole strength (NDS) for each integration case and save to file
!-------------------------------------------------------------------------------------------------
    ALLOCATE(FNDS(Nintegration,Mesh%Npanels*2**Mesh%Isym))  ! NDS matrix for all cases
    ALLOCATE(NDS(Mesh%Npanels*2**Mesh%Isym))                ! Temporary NDS array
    DO j=1,Nintegration
        CALL ComputeNDS(Mesh,IntCase(j)%Body,IntCase(j)%Icase,IntCase(j)%Direction,IntCase(j)%Axis,IntCase(j)%Mode,NDS,ID)  ! From Integration module
        DO c=1,Mesh%Npanels*2**Mesh%Isym
            FNDS(j,c)=NDS(c)     ! Store NDS for case j
        END DO
    END DO 
    DEALLOCATE(NDS)
    OPEN(11,FILE=ID%ID(1:ID%lID)//'/mesh/Integration.dat')
    WRITE(11,*) Nintegration
    DO j=1,Nintegration
        WRITE(11,*) (FNDS(j,c),c=1,Mesh%Npanels*2**Mesh%Isym)  ! Write NDS for each integration case
    END DO
    CLOSE(11)

!--------------------------------------------------------------------------------------------------
!   Generate body conditions and calculate FK forces
!   Compute diffraction and radiation boundary conditions, and Froude-Krylov forces
!--------------------------------------------------------------------------------------------------
    ALLOCATE(NVEL(Mesh%Npanels*2**Mesh%Isym))                ! Temporary normal velocity array
    ALLOCATE(PRESSURE(Mesh%Npanels*2**Mesh%Isym))            ! Pressure distribution
    ALLOCATE(FKForce(Nw,Nbeta,Nintegration))                 ! Froude-Krylov forces
    ALLOCATE(NormalVelocity(Mesh%Npanels*2**Mesh%Isym,(Nbeta+Nradiation)*Nw))  ! All normal velocities
    DO i=1,Nw       ! Loop over each wave frequency
        write( cTemp1,'(i2)' ) i
!       Diffraction cases
        DO j=1,Nbeta     ! Loop over each wave direction
            write( cTemp2,'(i2)' ) j          
            CALL ComputeDiffractionCondition(Mesh,w(i),Beta(j),Environment,PRESSURE,NVEL)  ! From PreBodyConditions
            DO c=1,Mesh%Npanels*2**Mesh%Isym
                NormalVelocity(c,j+(i-1)*(Nbeta+Nradiation))=NVEL(c)  ! Store normal velocity
            END DO 
            DO k=1,Nintegration
                FKForce(i,j,k)=0.
                DO c=1,Mesh%nPanels*2**Mesh%Isym
                    FKForce(i,j,k)=FKForce(i,j,k)-PRESSURE(c)*FNDS(k,c)  ! Compute FK force
                END DO
            END DO
        END DO
!       Radiation cases
        DO j=1,Nradiation
            CALL ComputeRadiationCondition(Mesh,RadCase(j)%Body,RadCase(j)%Icase,RadCase(j)%Direction,RadCase(j)%Axis,RadCase(j)%Mode,NVEL)  ! From PreBodyConditions
            DO c=1,Mesh%Npanels*2**Mesh%Isym
                NormalVelocity(c,j+Nbeta+(i-1)*(Nbeta+Nradiation))=NVEL(c)  ! Store normal velocity
            END DO 
        END DO
    END DO
    DEALLOCATE(PRESSURE,NVEL,FNDS)

!-------------------------------------------------------------------------------------------------------
!   Save body conditions
!   Write normal velocities to Normalvelocities.dat file
!-------------------------------------------------------------------------------------------------------
    OPEN(11,FILE=ID%ID(1:ID%lID)//'/Normalvelocities.dat')
    WRITE(11,*) (Nbeta+Nradiation)*Nw   ! Total number of cases
    WRITE(11,*) ((w(i),j=1,Nbeta+Nradiation),i=1,Nw)  ! Wave frequencies (repeated for each case)
    DO i=1,Nw
        WRITE(11,*) (/ (/(beta(j),j=1,Nbeta)/),(-1.,j=1,Nradiation) /)  ! Directions (beta for diffraction, -1 for radiation)
    ENDDO
    WRITE(11,*) ((Switch_Potential,j=1,Nbeta+Nradiation),i=1,Nw)    ! Potential type flags
    WRITE(11,*) ((Switch_Freesurface,j=1,Nbeta+Nradiation),i=1,Nw) ! Free surface flags
    WRITE(11,*) ((Switch_Kochin,j=1,Nbeta+Nradiation),i=1,Nw)      ! Kochin function flags
    DO c=1,Mesh%Npanels*2**Mesh%Isym
        WRITE(11,*) (REAL(NormalVelocity(c,j)),IMAG(NormalVelocity(c,j)),j=1,(Nbeta+Nradiation)*Nw)  ! Normal velocities for each panel
    END DO
    CLOSE(11)        
    DEALLOCATE(NormalVelocity)

!--------------------------------------------------------------------------------
!   Save FK forces
!   Write Froude-Krylov forces to FKForce.tec and FKForce.dat files
!--------------------------------------------------------------------------------
    ! Write FK forces in Tecplot format
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/results/FKForce.tec')
    WRITE(10,'(A)') 'VARIABLES="w (rad/s)"'  ! Wave frequency
    DO k=1,Nintegration  ! Loop over force integration cases
        ! Add magnitude and phase for each force component
        WRITE(10,'(A,I4,I4,A,I4,I4,A)') '"abs(F',IntCase(k)%Body,k,')" "angle(F',IntCase(k)%Body,k,')"'
    END DO
    DO c=1,Nbeta  ! Loop over wave directions
        ! Create a zone for each direction
        WRITE(10,'(A,F7.3,A,I6,A)') 'Zone t="FKforce - beta = ',beta(c)*180./PI,'",I=',Nw,',F=POINT'
        DO i=1,Nw  ! Loop over frequencies
            ! Write frequency and FK force magnitude/phase
            WRITE(10,'(80(X,E14.7))') w(i),(ABS(FKForce(i,c,k)),ATAN2(IMAG(FKForce(i,c,k)),REAL(FKForce(i,c,k))),k=1,Nintegration)
        END DO
    END DO
    CLOSE(10)

    ! Write FK forces in binary format for solver use
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/results/FKForce.dat')
    DO k=1,Nintegration  ! Loop over force integration cases
        ! Format: (magnitude, phase) for each direction, zeros for radiation cases
        WRITE(10,*) ((ABS(FKForce(i,c,k)),ATAN2(IMAG(FKForce(i,c,k)),REAL(FKForce(i,c,k))),c=1,Nbeta),(0.*c,0.*c,c=1,Nradiation),i=1,Nw) 
    END DO
    CLOSE(10)
    DEALLOCATE(FKForce)  ! Free FK force array

!--------------------------------------------------------------------------------------------
!   Generate Free Surface visualisation file
!   Create grid for free surface visualization
!--------------------------------------------------------------------------------------------
    OPEN(11,FILE=ID%ID(1:ID%lID)//'/mesh/Freesurface.dat')
    WRITE(11,*) Nx*Ny,(Nx-1)*(Ny-1)   ! Number of points and quadrilateral elements
    DO i=1,Nx
        DO j=1,Ny
            WRITE(11,'(3(X,E14.7))') -0.5*Lx+Lx*(i-1)/(Nx-1),-0.5*Ly+Ly*(j-1)/(Ny-1),0.  ! Write grid point coordinates
        END DO
    END DO  
    DO i=1,Nx-1
        DO j=1,Ny-1
            WRITE(11,'(4(X,I7))') j+(i-1)*Ny,j+1+(i-1)*Ny,j+1+i*Ny,j+i*Ny  ! Write quadrilateral connectivity
        END DO
    END DO 
    CLOSE(11)

!--------------------------------------------------------------------------------------
!   Generate Kochin file
!   Create angular directions for Kochin function calculation
!--------------------------------------------------------------------------------------
    OPEN(11,FILE=ID%ID(1:ID%lID)//'/mesh/Kochin.dat')
    WRITE(11,*) NTheta   ! Number of angular directions (0 means no Kochin calculation)
    IF (Ntheta.GT.0) THEN
        IF (NTheta.GT.1) THEN
            DO j=1,NTheta
                WRITE(11,*) (Thetamin+(Thetamax-Thetamin)*(j-1)/(NTheta-1))*PI/180.  ! Generate linear angular range
            END DO
        ELSE
            WRITE(11,*) Thetamin*PI/180.  ! Single direction case
        END IF
    END IF
    CLOSE(11)

!---------------------------------------------------------------------   
!   Save index of cases
!   Write calculation summary to index.dat file
!---------------------------------------------------------------------
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/results/index.dat')
    WRITE(10,*) Nw,Nbeta,Nradiation,Nintegration,Ntheta  ! Summary: freqs, dirs, radiation, integration, kochin
    WRITE(10,*) '--- Force ---'
    DO k=1,Nintegration
        WRITE(10,*) k,IntCase(k)%Body,IntCase(k)%Mode    ! Force integration case indices
    END DO
    WRITE(10,*) '--- Motion ---'
    DO k=1,Nradiation
        WRITE(10,*) k,RadCase(k)%Body,RadCase(k)%Mode    ! Radiation case indices
    END DO 
    WRITE(10,*) (Beta(k),k=1,Nbeta)   ! Wave directions
    WRITE(10,*) (w(k),k=1,Nw)         ! Wave frequencies
    WRITE(10,*) ((Thetamin+(Thetamax-Thetamin)*(k-1)/(NTheta-1))*PI/180.,k=1,Ntheta)  ! Kochin angles
    CLOSE(10)
!
!   --- Finalize ----------------------------------------------------------------------------------------------------
! 
    DEALLOCATE(RadCase,IntCase,Beta)    
!
    END SUBROUTINE

END MODULE