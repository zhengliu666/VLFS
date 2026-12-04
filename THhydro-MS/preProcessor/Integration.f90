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
! Upstream file(s): preProcessor/Integration.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
MODULE Integration

IMPLICIT NONE

CONTAINS
!-----------------------------------------------------------------------
!   Compute Normal Dipole Strength (NDS) for force integration on panels
!-----------------------------------------------------------------------
    SUBROUTINE ComputeNDS(Mesh,c,iCase,Direction,Axis,Mode,NDS,ID)  
    USE PreMMesh
	USE MIdentification
    IMPLICIT NONE
	TYPE(TID) :: ID     ! Calculation identification data
    TYPE(TMesh) :: Mesh
    INTEGER :: c,iCase,Mode
    REAL,DIMENSION(3) :: Direction,Axis
    REAL,DIMENSION(*) :: NDS
    REAL,DIMENSION(3) :: VEL
    INTEGER :: i,j
	character(len = 2) :: cTemp1,cTemp2
    iCase=3
    SELECT CASE (iCase)
    ! Currently only CASE (3) is used - read mode shape from file
    CASE (1)
        DO i=1,Mesh%Npanels
            IF (Mesh%cPanel(i).EQ.c) THEN
                VEL(1)=Direction(1)
                VEL(2)=Direction(2)
                VEL(3)=Direction(3)
                NDS(i)=(Mesh%N(1,i)*VEL(1)+Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3))*Mesh%A(i)
            ELSE
                NDS(i)=0.
            END IF
            IF (Mesh%iSym.EQ.1) THEN
                IF (Mesh%cPanel(i).EQ.c) THEN
                    VEL(1)=Direction(1)
                    VEL(2)=Direction(2)
                    VEL(3)=Direction(3)
                    NDS(i+Mesh%Npanels)=(Mesh%N(1,i)*VEL(1)-Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3))*Mesh%A(i)
                 ELSE
                    NDS(i+Mesh%Npanels)=0.
                 END IF          
            END IF
        END DO
    CASE (2)
        DO i=1,Mesh%Npanels
            IF (Mesh%cPanel(i).EQ.c) THEN
                VEL(1)=Direction(2)*(Mesh%XM(3,i)-Axis(3))-Direction(3)*(Mesh%XM(2,i)-Axis(2))
                VEL(2)=Direction(3)*(Mesh%XM(1,i)-Axis(1))-Direction(1)*(Mesh%XM(3,i)-Axis(3))
                VEL(3)=Direction(1)*(Mesh%XM(2,i)-Axis(2))-Direction(2)*(Mesh%XM(1,i)-Axis(1))  
                NDS(i)=(Mesh%N(1,i)*VEL(1)+Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3))*Mesh%A(i)
            ELSE
                NDS(i)=0.
            END IF
            IF (Mesh%iSym.EQ.1) THEN
                IF (Mesh%cPanel(i).EQ.c) THEN
                    VEL(1)=Direction(2)*(Mesh%XM(3,i)-Axis(3))-Direction(3)*(-Mesh%XM(2,i)-Axis(2))
                    VEL(2)=Direction(3)*(Mesh%XM(1,i)-Axis(1))-Direction(1)*(Mesh%XM(3,i)-Axis(3))
                    VEL(3)=Direction(1)*(-Mesh%XM(2,i)-Axis(2))-Direction(2)*(Mesh%XM(1,i)-Axis(1))  
                    NDS(i+Mesh%Npanels)=(Mesh%N(1,i)*VEL(1)-Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3))*Mesh%A(i)
                ELSE
                    NDS(i+Mesh%Npanels)=0.
                 END IF 
            END IF
        END DO
    CASE (3)     ! Read mode shape from panel mode file
        ! doesn't consider symmetry temporarily
        write( cTemp1,'(i2)' ) c   ! Body index
        write( cTemp2,'(i2)' ) Mode   ! Mode number
        OPEN(13,FILE=ID%ID(1:ID%lID)//'/mesh/pmode'//TRIM(adjustL(cTemp1))//'_'//TRIM(adjustL(cTemp2))//'.dat')
        DO i=1,Mesh%Npanels  
            READ(13,*) (VEL(j),j=1,3)   ! Read panel mode velocity from file
            IF (Mesh%cPanel(i).EQ.c) THEN   ! Check if panel belongs to current body
                NDS(i)=(Mesh%N(1,i)*VEL(1)+Mesh%N(2,i)*VEL(2)+Mesh%N(3,i)*VEL(3))*Mesh%A(i)  ! NDS = (N dot V) * area
            ELSE
                NDS(i+Mesh%Npanels)=0.
            END IF
        END DO
        CLOSE(13)
!        WRITE(*,*) 'Error: force case 3 not implemented yet'
!        STOP
    CASE DEFAULT
        WRITE(*,*) 'Error: unknown radiation case'
        STOP
    END SELECT
    END SUBROUTINE ComputeNDS
!------------------------------------------------------------------------------------------	
!   Convert node-based mode file to panel-based mode file
!   Average node velocities to get panel-centered mode velocities
!------------------------------------------------------------------------------------------
    SUBROUTINE ComputePmode(Mesh,infile,outfile)
    USE PreMMesh
    IMPLICIT NONE
    TYPE(TMesh) :: Mesh
    CHARACTER(LEN=80) :: infile,outfile
    ! Convert node-based mode file (modec_X.dat) to panel-based mode file (pmodec_X.dat)
    ! infile format: ux, uy, uz, rotx, roty, rotz for each node
    
    REAL,DIMENSION(:,:),ALLOCATABLE :: coord  ! Store 6 DOF for each node
    REAL,DIMENSION(3) :: VEL                 ! Temporary panel velocity
    INTEGER :: i,j
    
    ALLOCATE(coord(Mesh%Npoints,6))  ! Allocate: Npoints nodes, 6 DOF each
    OPEN(13,FILE=infile)             ! Open input file: modec_X.dat
    DO i=1,Mesh%Npoints
        READ(13,*) (coord(i,j),j=1,6)  ! Read 6 DOF for each node
    END DO
    CLOSE(13)
    OPEN(13,FILE=outfile)            ! Open output file: pmodec_X.dat
    DO i=1,Mesh%Npanels              ! Process each panel
        ! Average velocities from 4 corner nodes to get panel velocity
        ! Only use translational components (first 3 DOF), ignore rotational components
        VEL(1)=1./4.*(coord(Mesh%P(1,i),1)+coord(Mesh%P(2,i),1)+coord(Mesh%P(3,i),1)+coord(Mesh%P(4,i),1))
        VEL(2)=1./4.*(coord(Mesh%P(1,i),2)+coord(Mesh%P(2,i),2)+coord(Mesh%P(3,i),2)+coord(Mesh%P(4,i),2))
        VEL(3)=1./4.*(coord(Mesh%P(1,i),3)+coord(Mesh%P(2,i),3)+coord(Mesh%P(3,i),3)+coord(Mesh%P(4,i),3))
        WRITE(13,*) (VEL(j),j=1,3)
    END DO
    CLOSE(13)
    END SUBROUTINE ComputePmode 
	
END MODULE Integration