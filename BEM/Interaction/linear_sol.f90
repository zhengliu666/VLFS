
subroutine cgefa ( a, lda, n, ipvt, info )

!*****************************************************************************80
!
!! CGEFA factors a complex matrix by Gaussian elimination.
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    07 May 2006
!
!  Author:
!
!    FORTRAN90 version by John Burkardt
!
!  Reference:
!
!    Jack Dongarra, Jim Bunch, Cleve Moler, Pete Stewart,
!    LINPACK User's Guide,
!    SIAM, 1979,
!    ISBN13: 978-0-898711-72-1,
!    LC: QA214.L56.
!
!  Parameters:
!
!    Input/output, complex ( kind = 4 ) A(LDA,N); on input, the matrix to be
!    factored.  On output, an upper triangular matrix and the multipliers which
!    were used to obtain it.  The factorization can be written A = L*U where
!    L is a product of permutation and unit lower triangular matrices and
!    U is upper triangular.
!
!    Input, integer ( kind = 4 ) LDA, the leading dimension of A.
!
!    Input, integer ( kind = 4 ) N, the order of the matrix.
!
!    Output, integer ( kind = 4 ) IPVT(N), the pivot indices.
!
!    Output, integer ( kind = 4 ) INFO,
!    0, normal value.
!    K, if U(K,K) == 0.0.  This is not an error condition for this
!    subroutine, but it does indicate that CGESL or CGEDI will divide by zero
!    if called.  Use RCOND in CGECO for a reliable indication of singularity.
!
  implicit none

  integer ( kind = 4 ) lda
  integer ( kind = 4 ) n

  complex ( kind = 4 ) a(lda,n)
  real ( kind = 4 ) scabs1
  integer ( kind = 4 ) icamax
  integer ( kind = 4 ) info
  integer ( kind = 4 ) ipvt(n)
  integer ( kind = 4 ) j
  integer ( kind = 4 ) k
  integer ( kind = 4 ) l
  complex ( kind = 4 ) t
!
!  Gaussian elimination with partial pivoting.
!
  info = 0

  do k = 1, n - 1
!
!  Find L = pivot index.
!
    l = icamax ( n-k+1, a(k:n,k), 1 ) + k - 1
    ipvt(k) = l
!
!  Zero pivot implies this column already triangularized.
!
    if ( scabs1 ( a(l,k) ) == 0.0E+00 ) then
      info = k
      cycle
    end if
!
!  Interchange if necessary.
!
    if ( l /= k ) then
      t      = a(l,k)
      a(l,k) = a(k,k)
      a(k,k) = t
    end if
!
!  Compute multipliers
!
    t = - cmplx ( 1.0E+00, 0.0E+00 ) / a(k,k)
    a(k+1:n,k) = a(k+1:n,k) * t
!
!  Row elimination with column indexing
!
    do j = k+1, n
      t = a(l,j)
      if ( l /= k ) then
        a(l,j) = a(k,j)
        a(k,j) = t
      end if
      a(k+1:n,j) = a(k+1:n,j) + t * a(k+1:n,k)
    end do

  end do

  ipvt(n) = n

  if ( scabs1 ( a(n,n) ) == 0.0E+00 ) then
    info = n
  end if

  return
end


subroutine cgesl ( a, lda, n, ipvt, b, job )

!*****************************************************************************80
!
!! CGESL solves a complex system factored by CGECO or CGEFA.
!
!  Discussion:
!
!    A division by zero will occur if the input factor contains a
!    zero on the diagonal.  Technically this indicates singularity
!    but it is often caused by improper arguments or improper
!    setting of LDA.  It will not occur if the subroutines are
!    called correctly and if CGECO has set 0.0 < RCOND
!    or CGEFA has set INFO == 0.
!
!    To compute inverse(A) * C where C is a matrix with P columns:
!
!      call cgeco(a,lda,n,ipvt,rcond,z)
!
!      if (rcond is not too small) then
!        do j = 1, p
!          call cgesl ( a, lda, n, ipvt, c(1,j), 0 )
!        end do
!      end if
!
!  Licensing:
!
!    This code is distributed under the GNU LGPL license.
!
!  Modified:
!
!    07 May 2006
!
!  Author:
!
!    FORTRAN90 version by John Burkardt
!
!  Reference:
!
!    Jack Dongarra, Jim Bunch, Cleve Moler, Pete Stewart,
!    LINPACK User's Guide,
!    SIAM, 1979,
!    ISBN13: 978-0-898711-72-1,
!    LC: QA214.L56.
!
!  Parameters:
!
!    Input, complex ( kind = 4 ) A(LDA,N), the factored matrix information,
!    as output from CGECO or CGEFA.
!
!    Input, integer ( kind = 4 ) LDA, the leading dimension of A.
!
!    Input, integer ( kind = 4 ) N, the order of the matrix.
!
!    Input, integer ( kind = 4 ) IPVT(N), the pivot vector from CGECO or CGEFA.
!
!    Input/output, complex ( kind = 4 ) B(N).  On input, the right hand side.
!    On output, the solution.
!
!    Input, integer ( kind = 4 ) JOB.
!    0, to solve A*X = B,
!    nonzero, to solve hermitian(A)*X = B where hermitian(A) is the
!    conjugate transpose.
!
  implicit none

  integer ( kind = 4 ) lda
  integer ( kind = 4 ) n

  complex ( kind = 4 ) a(lda,n)
  complex ( kind = 4 ) b(n)
  complex ( kind = 4 ) cdotc
  integer ( kind = 4 ) ipvt(n)
  integer ( kind = 4 ) job
  integer ( kind = 4 ) k
  integer ( kind = 4 ) l
  complex ( kind = 4 ) t

  if ( job == 0 ) then
!
!  JOB = 0, solve A * X = B.
!
!  First solve L * Y = B.
!
    do k = 1, n-1
      l = ipvt(k)
      t = b(l)
      if ( l /= k ) then
        b(l) = b(k)
        b(k) = t
      end if
      b(k+1:n) = b(k+1:n) + t * a(k+1:n,k)
    end do
!
!  Now solve U * X = Y.
!
    do k = n, 1, -1
      b(k) = b(k) / a(k,k)
      t = -b(k)
      b(1:k-1) = b(1:k-1) + t * a(1:k-1,k)
    end do

  else
!
!  JOB nonzero, solve hermitian(A) * X = B.
!
!  First solve hermitian(U) * Y = B.
!
    do k = 1, n
!     t = cdotc ( k-1, a(1:k-1,k), 1, b(1:k-1), 1 )
      t = dot_product ( a(1:k-1,k), b(1:k-1) )
      b(k) = ( b(k) - t ) / conjg ( a(k,k) )
    end do
!
!  Now solve hermitian(L) * X = Y.
!
    do k = n-1, 1, -1
!     b(k) = b(k) + cdotc ( n-k, a(k+1:n,k), 1, b(k+1:n), 1 )
      b(k) = b(k) + dot_product ( a(k+1:n,k), b(k+1:n) )
      l = ipvt(k)
      if ( l /= k ) then
        t    = b(l)
        b(l) = b(k)
        b(k) = t
      end if
    end do

  end if

  return
end


subroutine zgesv_dp ( a, n, b )

!*****************************************************************************80
!
!! ZGESV_DP solves the double-precision complex system A*X = B.
!
!  Self-contained Gaussian elimination with partial pivoting.
!  A is overwritten with the LU factorization; B is overwritten with X.
!
!  This is the complex*16 counterpart of the single-precision cgefa/cgesl
!  pair above.  It is used by the FEM stage, where the structural stiffness
!  (from the equivalent-plate elastic modulus E ~ 1e13) is several orders of
!  magnitude larger than the inertia/hydrostatic terms, so single precision
!  loses the rigid-body restoring and cgesl divides by (near-)zero pivots.
!
  implicit none

  integer :: n
  DOUBLE COMPLEX :: a(n,n), b(n)
  DOUBLE COMPLEX :: t
  DOUBLE PRECISION :: mx, v
  integer :: i, j, k, ipiv
!
!  Forward elimination with partial pivoting (full row swaps).
!
  do k = 1, n - 1
    ipiv = k
    mx = abs(a(k,k))
    do i = k + 1, n
      v = abs(a(i,k))
      if (v > mx) then
        mx = v
        ipiv = i
      end if
    end do
    if (ipiv /= k) then
      do j = 1, n
        t = a(k,j)
        a(k,j) = a(ipiv,j)
        a(ipiv,j) = t
      end do
      t = b(k)
      b(k) = b(ipiv)
      b(ipiv) = t
    end if
    do i = k + 1, n
      t = a(i,k) / a(k,k)
      a(i,k) = t
      do j = k + 1, n
        a(i,j) = a(i,j) - t * a(k,j)
      end do
      b(i) = b(i) - t * b(k)
    end do
  end do
!
!  Back substitution.
!
  do k = n, 1, -1
    t = b(k)
    do j = k + 1, n
      t = t - a(k,j) * b(j)
    end do
    b(k) = t / a(k,k)
  end do

  return
end

