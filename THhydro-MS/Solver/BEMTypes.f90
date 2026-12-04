!--------------------------------------------------------------------------------------
!
!   BEMTypes - Per-frequency BEM solver state
!
!   Replaces the per-frequency global variables previously in COM_VAR
!   with an instantiable type, enabling parallel execution over frequencies.
!
!--------------------------------------------------------------------------------------
MODULE BEMTypes

  USE COM_VAR, ONLY: NFA, IMX, NSYMY

  IMPLICIT NONE

  ! Per-frequency boundary element solver state
  TYPE TBEMSolver
    COMPLEX, ALLOCATABLE :: flat_s(:,:), flat_k(:,:)
    REAL :: grid_h = 0.0
    COMPLEX, ALLOCATABLE :: deep_s(:,:), deep_k(:,:)
    REAL :: deep_h
    REAL    :: T              = 0.0    ! Wave period
    REAL    :: w_previous     = -1.0   ! Previous frequency (for matrix caching)
    COMPLEX, ALLOCATABLE :: ZPB(:)     ! Potential on original boundary  (size NFA)
    COMPLEX, ALLOCATABLE :: ZPS(:)     ! Potential on symmetric boundary (size NFA)
    COMPLEX, ALLOCATABLE :: ZIGB(:)    ! Source on original boundary  (size NFA)
    COMPLEX, ALLOCATABLE :: ZIGS(:)    ! Source on symmetric boundary (size NFA)
    COMPLEX, ALLOCATABLE :: ZIJ(:,:)   ! Influence coefficient matrix (IMX x 2*IMX)
    COMPLEX, ALLOCATABLE :: AInv(:,:,:) ! Inverse matrix cache (IMX x IMX x 2)
  CONTAINS
    PROCEDURE :: Init => TBEMSolver_Init
    PROCEDURE :: Free => TBEMSolver_Free
  END TYPE TBEMSolver

CONTAINS

  ! Allocate all per-frequency arrays
  SUBROUTINE TBEMSolver_Init(this)
    CLASS(TBEMSolver), INTENT(INOUT) :: this
    INTEGER :: alloc_stat

    ALLOCATE(this%ZPB(NFA), this%ZPS(NFA), &
             this%ZIGB(NFA), this%ZIGS(NFA), STAT=alloc_stat)
    IF (alloc_stat /= 0) STOP 'TBEMSolver_Init: allocation failed for source/potential'

    this%ZPB  = CMPLX(0., 0.)
    this%ZPS  = CMPLX(0., 0.)
    this%ZIGB = CMPLX(0., 0.)
    this%ZIGS = CMPLX(0., 0.)

    ! ZIJ and AInv — large matrices, allocate on heap
    ALLOCATE(this%ZIJ(IMX, 2*IMX), this%AInv(IMX, IMX, 2**NSYMY), STAT=alloc_stat)
    IF (alloc_stat /= 0) STOP 'TBEMSolver_Init: allocation failed for matrix'

    this%ZIJ  = CMPLX(0., 0.)
    this%AInv = CMPLX(0., 0.)
    this%w_previous = -1.0
  END SUBROUTINE TBEMSolver_Init

  ! Deallocate all per-frequency arrays
  SUBROUTINE TBEMSolver_Free(this)
    CLASS(TBEMSolver), INTENT(INOUT) :: this
    IF (ALLOCATED(this%flat_s)) DEALLOCATE(this%flat_s, this%flat_k)
    IF (ALLOCATED(this%deep_s)) DEALLOCATE(this%deep_s,this%deep_k)
    IF (ALLOCATED(this%ZPB))  DEALLOCATE(this%ZPB)
    IF (ALLOCATED(this%ZPS))  DEALLOCATE(this%ZPS)
    IF (ALLOCATED(this%ZIGB)) DEALLOCATE(this%ZIGB)
    IF (ALLOCATED(this%ZIGS)) DEALLOCATE(this%ZIGS)
    IF (ALLOCATED(this%ZIJ))  DEALLOCATE(this%ZIJ)
    IF (ALLOCATED(this%AInv)) DEALLOCATE(this%AInv)
  END SUBROUTINE TBEMSolver_Free

END MODULE BEMTypes
