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
! Upstream file(s): postProcessor/Compute_RAOs.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!
!
!--------------------------------------------------------------------------------------
    SUBROUTINE Compute_RAOs(RAOS,Results)
!    
    USE MResults
!    
    IMPLICIT NONE
!
!   Inputs/outputs
    TYPE(TResults) :: Results
    COMPLEX,DIMENSION(Results%Nw,Results%Nbeta,Results%Nintegration) :: RAOs
    COMPLEX,DIMENSION(Results%Nintegration,Results%Nintegration) :: Keb
    REAL,DIMENSION(Results%Nintegration,Results%Nintegration) :: Mbb,Kbb
    COMPLEX,DIMENSION(Results%Nintegration) :: Feb
    INTEGER,DIMENSION(Results%Nintegration) :: ipvt
!   Locals
    INTEGER :: j,i,k,info
    REAL :: PI, ww
    COMPLEX :: II
!
    PI=4.*ATAN(1.)
    II=CMPLX(0.,1.)
    Mbb = 0.
    Kbb = 0.
    DO i=1,Results%Nintegration
        Mbb(i,i) = Results%mb(i)
        Kbb(i,i) = Results%kb(i)
    END DO
    DO j=1,Results%Nw
        ww=Results%w(j)
        Keb=0.
        Keb=-(ww**2)*(Mbb+Results%AddedMass(j,:,:))+II*ww*Results%RadiationDamping(j,:,:)+(Kbb+Results%hydStatic)
        call cgefa ( Keb, Results%Nintegration, Results%Nintegration, ipvt, info )
        IF (info /= 0) THEN
            WRITE(*,*) 'Singular RAO matrix: omega, pivot = ', ww, info
            ERROR STOP 1
        END IF
        DO i=1,Results%Nbeta
            Feb=Results%ExcitationForce(j,i,:)
            Feb=REAL(Feb)-II*IMAG(Feb)
            call cgesl ( Keb, Results%Nintegration, Results%Nintegration, ipvt, Feb, 0 )
            RAOs(j,i,:)=Feb(:)
        END DO
    END DO    
!
    END SUBROUTINE Compute_RAOs