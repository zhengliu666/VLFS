!--------------------------------------------------------------------------------------
!
!   NEMOH V1.0 - postProcessor - January 2014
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
! Upstream file(s): postProcessor/Main.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   THhydro V1.0 - postProcessor
!
!--------------------------------------------------------------------------------------
!
!   @author: Xiaoqiang Wang
!
!--------------------------------------------------------------------------------------
!
MODULE POSTMAIN

  IMPLICIT NONE
 
  CONTAINS
!---------------------------------------------------------------------------!
    SUBROUTINE postProcessor()
!   
    USE MIdentification
    USE MEnvironment
    USE MResults
    USE MIRF
#ifndef GNUFORT
    USE iflport
#endif
!    
    IMPLICIT NONE
!   ID
    TYPE(TID)               :: ID
!   Environment
    TYPE(TEnvironment) :: Environment
!   Hydrodynamic coefficients cases
    TYPE(TResults) :: Results
!   IRFs
    TYPE(TIRF) :: IRF
!   RAOs
    COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: RAOs
!   Plot Wave elevation
    REAL :: Switch_Plot_WaveElevation
!   Locals
    REAL                    :: PI
    INTEGER			        :: c,d,M,l,i,j,k
    REAL                    :: Discard
    COMPLEX,PARAMETER       :: II=CMPLX(0.,1.)
      
!
!   --- Initialisation -------------------------------------------------------------------------------------------------------------------------------------------------------------------
!     
    PI=4.*ATAN(1.)
    WRITE(*,*) ' '
    WRITE(*,'(A,$)') '  -> Initialisation ' 
!   Read case ID
    CALL ReadTID(ID,'ID.dat')    
    WRITE(*,'(A,$)') '.'
!   Read environement
    CALL ReadTEnvironment(Environment,ID%ID(1:ID%lID)//'/THhydro.inp') 
!   Read results
    CALL ReadTResults(Results,ID%ID(1:ID%lID)//'/results/Forces.dat',ID%ID(1:ID%lID)//'/results/index.dat',ID%ID(1:ID%lID)//'/results/FKForce.tec',ID%ID(1:ID%lID)//'/mesh/modeFreq1.dat',ID%ID(1:ID%lID)//'/results/hydrostatic.dat')
    CALL SaveTResults(Results,ID%ID(1:ID%lID)//'/results')
    WRITE(*,*) '. Done !'
    WRITE(*,*) ' '
!
!   --- Compute IRFs -------------------------------------------------------------------------------------------------------------------------------------------------------------------
!
    CALL Initialize_IRF(IRF,Results,ID%ID(1:ID%lID)//'/THhydro.inp')  
    IF (IRF%Switch.EQ.1) THEN
        CALL Compute_IRF(IRF,Results)
        CALL Save_IRF(IRF,ID%ID(1:ID%lID)//'/results/IRF.tec')
    END IF
!
!   --- Compute RAOs -------------------------------------------------------------------------------------------------------------------------------------------------------------------
!    
    ALLOCATE(RAOs(Results%Nw,Results%Nbeta,Results%Nintegration))
    CALL Compute_RAOs(RAOs,Results)
!
!   --- Save results -------------------------------------------------------------------------------------------------------------------------------------------------------------------------
!
    WRITE(*,*) ' -> Save results ' 
    WRITE(*,*) ' '
    OPEN(10,FILE=ID%ID(1:ID%lID)//'/results/RAOs.tec')
    WRITE(10,'(A)') 'VARIABLES="w (rad/s)"'
    DO k=1,Results%Nintegration
        WRITE(10,'(A,I4,I4,A,I4,I4,A)') '"real(q',Results%IndxForce(k,2),Results%IndxForce(k,3),')" "imag(q',Results%IndxForce(k,2),Results%IndxForce(k,3),')"'
    END DO
    DO j=1,Results%Nbeta
        WRITE(10,'(A,F7.3,A,I6,A)') 'Zone t="RAOs - beta = ',Results%beta(j)*180./(4.*ATAN(1.0)),' deg",I=',Results%Nw,',F=POINT'
        DO i=1,Results%Nw
            WRITE(10,'(80(X,E14.7))') Results%w(i),(REAL(Raos(i,j,k)),IMAG(Raos(i,j,k)),k=1,Results%Nintegration)
        END DO
    END DO
    CLOSE(10)
    CALL Initialize_Plot_WaveElevation(Switch_Plot_WaveElevation,ID%ID(1:ID%lID)//'/THhydro.inp')   
    IF (Switch_Plot_WaveElevation.GT.1) THEN
        CALL Plot_WaveElevation(ID,Environment,1,1,RAOs,Results)
    END IF
     
!
!   --- Finalize -------------------------------------------------------------------------------------------------------------------------------------------------------------------------
!
    CALL DeleteTResults(Results)
    DEALLOCATE(RAOs)
!
    END SUBROUTINE

END MODULE 
!      
