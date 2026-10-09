MODULE fourier
IMPLICIT NONE
CONTAINS
      subroutine fft( A, N ) 
      integer N 
      complex A(N) 
! Routine to compute discrete Fourier transform using FFT algorithm 
! Inputs 
!    A         Complex data vector 
! Outputs 
!    A         Complex transform of input data vector 
 
      integer M, NN, N_half, Nm1, i, j, k, ke, ke1, ip 
      real pi, angle, temp 
      complex U, W, T 
 
      !* Determine size of input data and check that it is power of 2 
      M = int( alog(float(N))/alog(2.0) + 0.5)  ! N = 2^M 
      NN = int( 2.0**M + 0.5 ) 
      if( N .ne. NN ) then 
        write(*,*) "ERROR in fft(): Number of points not power of 2" 
        return 
      endif 
      PI=4.*ATAN(1.)
      N_half = N/2 
      Nm1 = N-1 
 
      !* Bit-scramble the input data by swapping elements 
      j=1 
      do i=1,Nm1 
        if( i .lt. j ) then 
          T = A(j)     ! Swap elements i and j 
          A(j) = A(i)  ! of RealA and ImagA 
          A(i) = T 
        endif 
        k = N_half 
        do while ( k .lt. j)
          j = j-k
          k = k/2
        end do
        j = j+k 
      enddo 
 
      !* Loop over number of layers, M = log_2(N) 
      do k=1,M 
        ke = 2**k 
        ke1 = ke/2 
        !* Compute lowest, non-zero power of W for this layer 
        U = (1.0, 0.0) 
        angle = -pi/ke1 
        W = cmplx(cos(angle), sin(angle)) 
        !* Loop over elements in binary order (outer loop) 
        do j=1,ke1 
          !* Loop over elements in binary order (inner loop) 
          do i=j,N,ke 
            ip = i + ke1 
            !* Compute the y(.)*W^. factor for this element 
            T = A(ip)*U 
            !* Update the current element and its binary pair 
            A(ip) = A(i)-T 
            A(i)  = A(i)+T 
          enddo 
          !* Increment the power of W for next set of elements 
          U = U*W 
        enddo 
      enddo 
      return 
      end subroutine
      
      subroutine ifft( A, N )
      integer N
      complex A(*)
! Routine to compute inverse Fourier transform using FFT algorithm
! Inputs
!    A         Complex transform data vector
!    N         Number of data points
! Outputs
!    A         Complex time series

      integer i

      !* Take complex conjugate of input transform
      do i=1,N
        A(i) = conjg(A(i))     ! Complex conjugate
      enddo

      !* Evaluate fast fourier transform
      call fft( A, N )

      !* Take complex conjugate and normalize by N
      do i=1,N
        A(i) = conjg(A(i))/N  ! Normalize and complex conjugate
      enddo

      return
      end subroutine
      
END MODULE