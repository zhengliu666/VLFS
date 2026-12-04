! Auxiliary LINPACK functions needed by cgefa/cgesl
! Must be standalone (not in a module) because linear_sol.f90
! calls them as external functions.

REAL(KIND=4) FUNCTION SCABS1(Z)
  IMPLICIT NONE
  COMPLEX(KIND=4), INTENT(IN) :: Z
  SCABS1 = ABS(REAL(Z)) + ABS(AIMAG(Z))
  RETURN
END FUNCTION SCABS1

INTEGER(KIND=4) FUNCTION ICAMAX(N, CX, INCX)
  IMPLICIT NONE
  INTEGER(KIND=4), INTENT(IN) :: N, INCX
  COMPLEX(KIND=4), INTENT(IN) :: CX(*)
  REAL(KIND=4) :: SCABS1, SMAX, X
  INTEGER(KIND=4) :: I, IX
  ICAMAX = 0
  IF (N .LT. 1 .OR. INCX .LE. 0) RETURN
  ICAMAX = 1
  IF (N .EQ. 1) RETURN
  IF (INCX .EQ. 1) THEN
    SMAX = SCABS1(CX(1))
    DO I = 2, N
      X = SCABS1(CX(I))
      IF (X .GT. SMAX) THEN
        SMAX = X
        ICAMAX = I
      END IF
    END DO
  ELSE
    IX = 1
    SMAX = SCABS1(CX(1))
    IX = IX + INCX
    DO I = 2, N
      X = SCABS1(CX(IX))
      IF (X .GT. SMAX) THEN
        SMAX = X
        ICAMAX = I
      END IF
      IX = IX + INCX
    END DO
  END IF
  RETURN
END FUNCTION ICAMAX
