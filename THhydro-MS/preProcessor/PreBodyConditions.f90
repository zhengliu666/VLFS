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
! Upstream file(s): preProcessor/BodyConditions.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
MODULE PreBodyConditions
!
IMPLICIT NONE
!
CONTAINS

!-----------------------------------------------------------------------------------------------------
!   SUBROUTINE ComputeRadiationCondition
!   Radiation Problem: Compute normal velocity boundary conditions when body undergoes forced motion
!-----------------------------------------------------------------------------------------------------
    SUBROUTINE ComputeRadiationCondition(Mesh,c,iCase,Direction,Axis,Mode,NVEL)  
    USE PreMMesh
	USE MIdentification
    IMPLICIT NONE
	TYPE(TID) :: ID
    TYPE(TMesh) :: Mesh
    INTEGER :: c,iCase,Mode
    REAL,DIMENSION(3) :: Direction,Axis
    COMPLEX,DIMENSION(:) :: NVEL
    REAL,DIMENSION(3) :: VEL
    INTEGER :: i,j
	character(len = 2) :: cTemp1,cTemp2
    iCase=3
    SELECT CASE (iCase)    
    CASE (1)
!       Degree of freedom is a translation      
        DO i=1,Mesh%Npanels
            IF (Mesh%cPanel(i).EQ.c) THEN
                VEL(1)=Direction(1)
                VEL(2)=Direction(2)
                VEL(3)=Direction(3)
                NVEL(i)=CMPLX(Mesh%N(1,i)*VEL(1)+Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3),0.)
            ELSE
                NVEL(i)=CMPLX(0.,0.)
            END IF
            IF (Mesh%iSym.EQ.1) THEN
                IF (Mesh%cPanel(i).EQ.c) THEN
                    VEL(1)=Direction(1)
                    VEL(2)=Direction(2)
                    VEL(3)=Direction(3)
                    NVEL(i+Mesh%Npanels)=CMPLX(Mesh%N(1,i)*VEL(1)-Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3),0.)
                ELSE
                    NVEL(i+Mesh%Npanels)=CMPLX(0.,0.)
                END IF
            END IF
        END DO
    CASE (2)
!       Degree of freedom is a rotation
        DO i=1,Mesh%Npanels
            IF (Mesh%cPanel(i).EQ.c) THEN
                VEL(1)=Direction(2)*(Mesh%XM(3,i)-Axis(3))-Direction(3)*(Mesh%XM(2,i)-Axis(2))
                VEL(2)=Direction(3)*(Mesh%XM(1,i)-Axis(1))-Direction(1)*(Mesh%XM(3,i)-Axis(3))
                VEL(3)=Direction(1)*(Mesh%XM(2,i)-Axis(2))-Direction(2)*(Mesh%XM(1,i)-Axis(1))                
                NVEL(i)=CMPLX(Mesh%N(1,i)*VEL(1)+Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3),0.)
            ELSE
                NVEL(i)=CMPLX(0.,0.)
            END IF
            IF (Mesh%iSym.EQ.1) THEN
                IF (Mesh%cPanel(i).EQ.c) THEN
                    VEL(1)=Direction(2)*(Mesh%XM(3,i)-Axis(3))-Direction(3)*(-Mesh%XM(2,i)-Axis(2))
                    VEL(2)=Direction(3)*(Mesh%XM(1,i)-Axis(1))-Direction(1)*(Mesh%XM(3,i)-Axis(3))
                    VEL(3)=Direction(1)*(-Mesh%XM(2,i)-Axis(2))-Direction(2)*(Mesh%XM(1,i)-Axis(1))                
                    NVEL(i+Mesh%Npanels)=CMPLX(Mesh%N(1,i)*VEL(1)-Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3),0.)
                ELSE
                    NVEL(i+Mesh%Npanels)=CMPLX(0.,0.)
                END IF
            END IF
        END DO
    CASE (3)     ! Actual implementation: read mode shape from file
        ! doesn't consider symmetry temporarily
        CALL ReadTID(ID,'ID.dat')
		write( cTemp1,'(i2)' ) c
		write( cTemp2,'(i2)' ) Mode
		OPEN(14,FILE=ID%ID(1:ID%lID)//'/mesh/pmode'//TRIM(adjustL(cTemp1))//'_'//TRIM(adjustL(cTemp2))//'.dat')
		DO i=1,Mesh%Npanels	
			READ(14,*) (VEL(j),j=1,3)
            IF (Mesh%cPanel(i).EQ.c) THEN
!               Normal velocity = dot product of mode velocity and normal vector
                NVEL(i)=CMPLX(Mesh%N(1,i)*VEL(1)+Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3),0.)
            ELSE
                NVEL(i)=CMPLX(0.,0.)
            END IF
        END DO
        CLOSE(14)
    CASE DEFAULT
        WRITE(*,*) 'Error: unknown radiation case'
        STOP
    END SELECT
    END SUBROUTINE

!--------------------------------------------------------------------------------------------
!   SUBROUTINE ComputeDiffractionCondition
!   Diffraction Problem: Compute incident wave potential, pressure, and normal velocities on panels
!--------------------------------------------------------------------------------------------
    SUBROUTINE ComputeDiffractionCondition(Mesh,w,beta,Environment,PRESSURE,NVEL)
    USE MEnvironment
    USE PreMMEsh
    IMPLICIT NONE
!   Inputs/outputs
    TYPE(TMesh)             :: Mesh
    REAL                    :: w,beta           ! Wave period, direction and wavenumber
    TYPE(TEnvironment)      :: Environment      ! Environment
    COMPLEX,DIMENSION(*)    :: PRESSURE,NVEL    ! Pressure and normal velocities on panels
!   Locals
    REAL :: PI,X0,CIH,SIH
    REAL :: kwaveh,kwave
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)   ! Imaginary unit i
    REAL :: wbar
    INTEGER :: i,j
    COMPLEX :: tmp
    COMPLEX :: Phi,p,Vx,Vy,Vz
    PI=4.*ATAN(1.) 
    kwave=Wavenumber(w,Environment)   ! Compute wave number
!   Compute potential and normal velocities
    DO i=1,2**Mesh%Isym*Mesh%Npanels
        IF (i.LE.Mesh%Npanels) THEN
            CALL Compute_Wave(kwave,w,beta,Mesh%XM(1,i),Mesh%XM(2,i),Mesh%XM(3,i),Phi,p,Vx,Vy,Vz,Environment)  ! Compute incident wave at panel center
            PRESSURE(i)=p
            NVEL(i)=-(Vx*Mesh%N(1,i)+Vy*Mesh%N(2,i)+Vz*Mesh%N(3,i))  ! Normal velocity: negative of velocity dotted with normal vector
        ELSE
            CALL Compute_Wave(kwave,w,beta,Mesh%XM(1,i-Mesh%Npanels),-Mesh%XM(2,i-Mesh%Npanels),Mesh%XM(3,i-Mesh%Npanels),Phi,p,Vx,Vy,Vz,Environment) 
            PRESSURE(i)=p
            NVEL(i)=-(Vx*Mesh%N(1,i-Mesh%Npanels)-Vy*Mesh%N(2,i-Mesh%Npanels)+Vz*Mesh%N(3,i-Mesh%Npanels))  
        END IF        
!        PRESSURE(i)=Environment%RHO*w*II*PRESSURE(i)
   END DO
   END SUBROUTINE ComputeDiffractionCondition
!-- 
END MODULE
!  NOTE: X0 function moved to MathUtils module (Common/MathUtils.f90)