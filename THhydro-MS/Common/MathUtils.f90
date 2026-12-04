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
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): preProcessor/Mesh.f90, Solver/Core/COMPUTE_GREEN_FD.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!   MathUtils - Common mathematical utility functions
!
!   Provides shared implementations of:
!     PL2          - Lagrange quadratic interpolation
!     CrossProduct - 3D vector cross product
!     calNorme     - 3D vector Euclidean norm
!     X0           - Solve dispersion relation k*h*tanh(kh) = w^2*h/g
!
!   These were previously duplicated across multiple files.
!
!--------------------------------------------------------------------------------------
MODULE MathUtils

  IMPLICIT NONE

CONTAINS

  !--------------------------------------------------------------------
  !   Lagrange quadratic interpolation
  !   Given three points (U1,U2,U3) and a target XU, return the
  !   interpolated value of the Lagrange basis polynomial L3.
  !--------------------------------------------------------------------
  REAL FUNCTION PL2(U1, U2, U3, XU)
    REAL, INTENT(IN) :: U1, U2, U3, XU
    PL2 = ((XU - U1) * (XU - U2)) / ((U3 - U1) * (U3 - U2))
  END FUNCTION PL2

  !--------------------------------------------------------------------
  !   3D vector cross product: W = U x V
  !--------------------------------------------------------------------
  SUBROUTINE CrossProduct(U, V, W)
    REAL, DIMENSION(3), INTENT(IN)  :: U, V
    REAL, DIMENSION(3), INTENT(OUT) :: W
    W(1) = U(2)*V(3) - U(3)*V(2)
    W(2) = U(3)*V(1) - U(1)*V(3)
    W(3) = U(1)*V(2) - U(2)*V(1)
  END SUBROUTINE CrossProduct

  !--------------------------------------------------------------------
  !   3D vector Euclidean norm: |W| = sqrt(Wx^2 + Wy^2 + Wz^2)
  !--------------------------------------------------------------------
  REAL FUNCTION calNorme(W)
    REAL, DIMENSION(3), INTENT(IN) :: W
    calNorme = SQRT(W(1)*W(1) + W(2)*W(2) + W(3)*W(3))
  END FUNCTION calNorme

  !--------------------------------------------------------------------
  !   Solve the water wave dispersion relation: x*tanh(x) = AK
  !
  !   This finds the positive root x > 0 satisfying x*tanh(x) = AK.
  !   Used for finite-depth wavenumber calculation where
  !   AK = w^2 * h / g  (dimensionless), and the wavenumber k = x / h.
  !
  !   Algorithm: doubling search for bracket, then bisection refinement.
  !   Maximum 1000 iterations for each phase.
  !--------------------------------------------------------------------
  REAL FUNCTION X0(AK)
    REAL, INTENT(IN) :: AK
    INTEGER :: ITOUR, IITER
    REAL :: XS, XI, XM, VAL1, VAL2, VALM
    REAL, PARAMETER :: EPS = 5.0E-6

    ITOUR = 0
    XI = 0.0
    XS = AK
    VAL1 = AK - XI*TANH(XI)      ! = AK  (since tanh(0)=0)
    VAL2 = AK - XS*TANH(XS)

    ! Doubling search for initial bracket
    DO WHILE ((ITOUR .LT. 1000) .AND. (VAL1*VAL2 .GT. 0.0))
      ITOUR = ITOUR + 1
      XI = XS
      XS = XS * 2.0
      VAL1 = AK - XI*TANH(XI)
      VAL2 = AK - XS*TANH(XS)
    END DO

    IF (ITOUR .GE. 1000) THEN
      WRITE(*,*) 'Error: unable to find bracket for wavenumber (X0)'
      STOP
    END IF

    ! Bisection refinement
    IITER = 0
    XM = (XI + XS) * 0.5
    DO WHILE ((IITER .LT. 1000) .AND. (ABS((XS - XI) / XM) .GT. EPS))
      IITER = IITER + 1
      XM = (XI + XS) * 0.5
      VAL1 = AK - XI*TANH(XI)
      VALM = AK - XM*TANH(XM)
      VAL2 = AK - XS*TANH(XS)
      IF (VAL1*VALM .GE. 0.0) THEN
        XI = XM
      ELSE
        XS = XM
      END IF
    END DO

    IF (IITER .GE. 1000) THEN
      WRITE(*,*) 'Error: unable to converge wavenumber (X0)'
      STOP
    END IF

    X0 = XM
  END FUNCTION X0

END MODULE MathUtils
