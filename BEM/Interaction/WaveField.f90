

MODULE MWaveField
! Definition of TYPE
TYPE TCylWaveField
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: presure
    REAL,DIMENSION(:,:),ALLOCATABLE :: points
    INTEGER :: nP, nT, nB
END TYPE TCylWaveField

TYPE TCylWaveFields
    TYPE(TCylWaveField),DIMENSION(:),ALLOCATABLE :: fields
    INTEGER :: nF
END TYPE TCylWaveFields

CONTAINS
    SUBROUTINE MakeCylWaveField(wavefield, presure, points, nT, nB, nP)
    IMPLICIT NONE  
    TYPE(TCylWaveField) :: wavefield
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: presure
    REAL,DIMENSION(:,:),ALLOCATABLE :: points
    INTEGER :: nT, nB, nP
    ALLOCATE(wavefield%presure(nT,nP))
    ALLOCATE(wavefield%points(nP,3))
    wavefield%presure=presure
    wavefield%points=points
    wavefield%nT=nT
    wavefield%nB=nB
    wavefield%nP=nP
    END SUBROUTINE
    
    SUBROUTINE MakeCylWaveFields(wavefields, iwavefields, nf)
    IMPLICIT NONE
    TYPE(TCylWaveFields) :: wavefields
    TYPE(TCylWaveField),DIMENSION(:),ALLOCATABLE :: iwavefields
    INTEGER :: nf
    ALLOCATE(wavefields%fields(nf))
    wavefields%fields=iwavefields
    wavefields%nF=nf
    END SUBROUTINE
    
    SUBROUTINE ComputeK(k, omega, h, g)
    IMPLICIT NONE
    REAL :: omega, h, g, k, tol, const, k0h, tanhk0h, f0, kh, m
    INTEGER :: i
    IF (h.eq.0) THEN
        k=omega*omega/g
    ELSE
        tol = 1.0e-10
        k=omega*omega/g
        const = h*k
        k0h = k*h
        tanhk0h = tanh(k0h)
        f0 = const - k0h*tanhk0h
        i=0
        DO WHILE (f0>tol .and. i<50)
            i=i+1
            k0h = k*h
            tanhk0h = tanh(k0h)
            f0 = const - k0h*tanhk0h
            m = k0h*tanhk0h*tanhk0h - tanhk0h - k0h
            kh = k0h - f0/m
            k = kh/h
        END DO
    END IF
    END SUBROUTINE
        
    SUBROUTINE ifunc(x, y, z)
    REAL :: x, y, vm
    COMPLEX :: z, cbjv, cdjv, cbyv, cdyv
    COMPLEX,DIMENSION(:),ALLOCATABLE :: jv, yv, tt1, tt2
    INTEGER :: xx0, xx
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    xx0 = int(x)
    xx = abs(xx0)
    ALLOCATE(jv(0:xx+1))
    ALLOCATE(yv(0:xx+1))
    ALLOCATE(tt1(0:xx+1))
    ALLOCATE(tt2(0:xx+1))
    CALL cjyva ( real(xx), y+0.0*II, vm, jv, tt1, yv, tt2 )
    z = jv(xx)-II*yv(xx)
    IF(xx0<0) THEN
        z = z*( (-1)**xx )
    END IF
    END SUBROUTINE
    
    SUBROUTINE IncAmps(M, x, y, n, beta, k, a, eps, exps )
    IMPLICIT NONE
    INTEGER :: M, n, mm
    REAL :: x, y, k, beta, a   !! beta, k, a, eps are all wav params
    REAL:: vall, eps
    COMPLEX :: A0, exps(:)
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    REAL :: PI=4.*ATAN(1.)
    vall = x*cos(beta)+y*sin(beta)
    exps(:) = 0.
    DO mm=-M,M
        exps(mm+M+1) = exp(-II*mm*(beta + pi/2))
    END DO
    A0 = a*exp(II*eps)*exp(-II*k*vall)
    exps = A0*exps
    END SUBROUTINE
    
        
    SUBROUTINE BasisTH(M, xi, yi, xj, yj, k0, Tij)
    IMPLICIT NONE
    INTEGER :: M, i, j
    REAL :: k0, xi, yi, xj, yj, L, k0L, alpha
    COMPLEX :: F, Tij(:,:)
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    L = sqrt((xi-xj)**2+(yi-yj)**2)
    k0L = k0*L
    alpha = atan2(yi-yj, xi-xj)
    DO i=-M,M
        DO j=-M,M
            CALL ifunc(real(i-j), k0L, F)
            Tij(i+M+1,j+M+1) = F*exp(II*(i-j)*alpha)
        END DO
    END DO
    END SUBROUTINE
    

    SUBROUTINE rAmps(aIj, iT, M, incBod, radBod, radMode, k0, hbs, AR)
    IMPLICIT NONE
    REAL :: hbs(:,:), k0
    COMPLEX :: AR(:,:,:), aIj(:)
    COMPLEX,DIMENSION(:),ALLOCATABLE :: air
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: airM, Tij, aIjjj
    INTEGER :: Mj, incBod, radBod, radMode, iT, M
    ALLOCATE(airM(2*M+1,1))
    ALLOCATE(Tij(2*M+1,2*M+1))
    ALLOCATE(aIjjj(2*M+1,1))
    CALL BasisTH(M, hbs(incBod,1), hbs(incBod,2), hbs(radBod,1), hbs(radBod,2), k0, Tij)
    !!!!!! hydro body's default angle relative to global system is 0
    airM(:,1) = AR(iT,radMode,:)
    aIj(:) = reshape(matmul(transpose(Tij),airM),[2*M+1])
    END SUBROUTINE
    
    
    SUBROUTINE solveScatAmps(aS, aI, elnum, n1, n2, D, T, aIa)
    IMPLICIT NONE
    INTEGER :: elnum, i, j, info, job, n1, n2
    COMPLEX :: D(:,:,:), T(:,:,:), aIa(:,:), aS(:,:), aI(:,:)
    INTEGER, DIMENSION(:), ALLOCATABLE :: ipvt
    COMPLEX, DIMENSION(:,:), ALLOCATABLE :: A
    
    ALLOCATE(ipvt(elnum))
    ALLOCATE(A(elnum,elnum))
    A(:,:) = 0.
    ipvt = 0
    DO i=1,elnum
        A(i,i) = 1.
    END DO
    A = A-matmul(D(n1,1:n2,1:n2), T(n1,1:n2,1:n2))
    aS = matmul(D(n1,1:n2,1:n2), aIa)
    call cgefa ( A, elnum, elnum, ipvt, info )
    call cgesl ( A, elnum, elnum, ipvt, aS(:,1), 0 )
    aI = aIa + matmul(T(n1,1:n2,1:n2),aS)
    END SUBROUTINE
    
    SUBROUTINE incRadAmps(Aii, Arr, iT, iBod, iMode, bnum, d2, D, T, Mm, hbs, k0, AR)
    IMPLICIT NONE
    INTEGER :: iT, iBod, iMode, Mm, n, bnum, n1, n2, Mi, d2
    COMPLEX :: D(:,:,:), T(:,:,:), Aii(:,:), Arr(:,:), AR(:,:,:)
    COMPLEX,DIMENSION(:),ALLOCATABLE :: aRi
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: aRiM, aIa, aS, aI
    REAL :: hbs(:,:), k0(:)
    
    ALLOCATE(aRi(2*Mm+1))
    ALLOCATE(aIa(bnum*(2*Mm+1),1))
    ALLOCATE(aS(bnum*(2*Mm+1),1))
    ALLOCATE(aI(bnum*(2*Mm+1),1))
    aRi = 0.
    aIa = 0.
    aS = 0.
    aI = 0.
    DO n=1,bnum
        n1 = (n-1)*(2*Mm+1)+1
        n2 = n1+2*Mm
        IF (n .ne. iBod) THEN
            CALL rAmps(aIa(n1:n2,1), iT, Mm, n, iBod, iMode, k0(iT), hbs, AR)
        END IF
    END DO
    CALL solveScatAmps(aS, aI, bnum*(2*Mm+1), iT, bnum*(2*Mm+1), D, T, aIa)
    aRi = AR(iT,iMode,:)
    DO n=1,bnum
        n1 = (n-1)*(2*Mm+1)+1
        n2 = n1+2*Mm
        IF(n==iBod) THEN
            Arr(n,:) = aS(n1:n2,1)+aRi
        ELSE
            Arr(n,:) = aS(n1:n2,1)
        END IF
        Aii(n,:) = aI(n1:n2,1)
    END DO
    END SUBROUTINE
    

    SUBROUTINE ComputePlaneWave(p, rho, g, h, wi, beta, points, nP)
    !!! only calculated presure but velocity
    IMPLICIT NONE
    REAL,DIMENSION(:,:),ALLOCATABLE :: points
    COMPLEX :: p(:)
    COMPLEX,DIMENSION(:),ALLOCATABLE :: eta
    REAL,DIMENSION(:),ALLOCATABLE :: x, y, z, Kp, Kpw
    REAL :: rho, g, h, wi, bi, a, k, eps, kcbeta, ksbeta, beta
    INTEGER :: nP
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    a=1.
    CALL ComputeK(k, wi, h, g)
    eps=0.   ! phase
    kcbeta = k*cos(beta)
    ksbeta = k*sin(beta)
    ALLOCATE(x(nP))
    ALLOCATE(y(nP))
    ALLOCATE(z(nP))
    ALLOCATE(eta(nP))
    x = points(:,1)
    y = points(:,2)
    z = points(:,3)
    eta = a*exp(-II*(kcbeta*x + ksbeta*y - eps))
    ALLOCATE(Kp(nP))
    ALLOCATE(Kpw(nP))
    IF (h.eq.0) THEN    ! inf
        Kp = exp(k*z)
        Kpw=Kp
    ELSE
        Kp = cosh(k*(h + z))/cosh(k*h)
        Kpw = sinh(k*(h + z))/cosh(k*h)
    END IF
    p = rho*g*Kp*eta
    END SUBROUTINE
    
    function trapz(x, y) result(r)
    !! Calculates the integral of an array y with respect to x using the trapezoid
    !! approximation. Note that the mesh spacing of x does not have to be uniform.
    real, intent(in)  :: x(:)         !! Variable x
    complex, intent(in)  :: y(size(x))   !! Function y(x)
    complex              :: r            !! Integral ∫y(x)·dx

    ! Integrate using the trapezoidal rule
    associate(n => size(x))
      r = sum((y(1+1:n-0) + y(1+0:n-1))*(x(1+1:n-0) - x(1+0:n-1)))/2
    end associate
    end function
    
    !recursive subroutine fft(x)
    !integer,       parameter :: dp=selected_real_kind(15,300)
    !real(kind=dp), parameter :: pi=3.141592653589793238460_dp
    !complex(kind=dp), dimension(:), intent(inout)  :: x
    !complex(kind=dp)                               :: t
    !integer                                        :: N
    !integer                                        :: i
    !complex(kind=dp), dimension(:), allocatable    :: even, odd
    !N=size(x)
    !if(N .le. 1) return
    !allocate(odd((N+1)/2))
    !allocate(even(N/2))
    ! divide
    !odd =x(1:N:2)
    !even=x(2:N:2)
    ! conquer
    !call fft(odd)
    !call fft(even)
    ! combine
    !do i=1,N/2
    !   t=exp(cmplx(0.0_dp,-2.0_dp*pi*real(i-1,dp)/real(N,dp),kind=dp))*even(i)
    !   x(i)     = odd(i) + t
    !   x(i+N/2) = odd(i) - t
    !end do
    !deallocate(odd)
    !deallocate(even)
    !end subroutine fft
    
    
    SUBROUTINE waveDecomp(k, r0, theta, z, h, eta, M, Nz, Ntheta, A, eta0, isInc, sigFig)
    USE fourier
    IMPLICIT NONE
    COMPLEX :: eta(:,:), A(:), eta0(:)
    REAL :: theta(:), z(:)
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: etaL
    COMPLEX,DIMENSION(:),ALLOCATABLE :: tetaL, X, A0, Hm, Hm0, ttt, Hnm
    REAL,DIMENSION(:),ALLOCATABLE :: tmp, coshkz, work, wsave
    REAL :: k, const0, h, r0, maxVall, k0, vm, Am, Anm
    COMPLEX*8 :: H0
    INTEGER :: round2, isInc, Nz, Ntheta, M, Mold, sigFig, trimM, mm, i, n, nm, lensav, lenwrk, cutOffVal, expV
    integer, parameter :: dp=kind(0.d0)
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    
    round2 = 0
    ! integrate over the depth first
    k0 = k
    IF (Nz == 1) THEN
        etaL = eta
    ELSE
        z = z(nZ:1:-1)
        eta = eta(nZ:1:-1,:)
        ALLOCATE(etaL(1,Ntheta))
        ALLOCATE(coshkz(Nz))
        etaL(:,:) = 0.
        coshkz = cosh(k0*(z + h))
        const0 = 2.*cosh(k0*h)/(h*(1+sinh(2.*k0*h)/(2.*k0*h)))
        DO n=1,Ntheta
            etaL(1, n) = const0*trapz(z, eta(:,n)*coshkz)
        END DO
        z = z(nZ:1:-1)
        eta = eta(nZ:1:-1,:)
    END IF

    ! then find the circular coefficients
    ALLOCATE(Hm(M))
    ALLOCATE(Hm0(0:M))
    ALLOCATE(ttt(0:M))
    ALLOCATE(tmp(M))
    ALLOCATE(Hnm(M))
    DO i=1,M
        tmp(i)=i+0.
    END DO
    IF (isInc.ne.1) THEN
        CALL ch12n ( M, k0*r0+0.0*II, nm, ttt, ttt, Hm0, ttt )
        Hm(1:M) = Hm0(1:M)
        H0 = Hm0(0)
        Hnm = (-1.)**tmp*Hm
    ELSE
        CALL cjyva ( M+0., k0*r0+0.0*II, vm, Hm0, ttt, ttt, ttt )
        Hm(1:M) = Hm0(1:M)
        H0 = Hm0(0)
        Hnm = (-1.)**tmp*Hm
    END IF
    ALLOCATE(tetaL(size(etaL(1,:))))
    tetaL=etaL(1,:)
    
    !lenwrk = 2*Ntheta
    !lensav = 2*Ntheta + int(log( real(n))/log( 2.0E+00)) + 4
    !ALLOCATE(work(1:lenwrk))
    !ALLOCATE(wsave(1:lensav))
    !CALL cfft1f(Ntheta, 1, tetaL, Ntheta, )
    CALL fft(tetaL, size(tetaL))
    
    ALLOCATE(X(size(tetaL)))
    X = 1./Ntheta*tetaL
    ALLOCATE(A0(2*M+1))
    A0(:) = 0.
    A0(M+1) = X(1)/H0
    A0(M+2:2*M+1) = X(2:M+1)/Hm
    A0(M:1:-1) = X(Ntheta:Ntheta-M+1:-1)/Hnm
    Mold = M
    IF (sigFig > 0) THEN
        maxVall = MaxVal(abs(etaL(1,:)))
        expV = floor(log10(maxVall))
        cutOffVal = 10**(expV-sigFig)
        trimM = M
        DO mm=M,1,-1
            Am = abs(A0(M+1+mm))
            Anm = abs(A0(M+1-mm))
            IF ((cutOffVal >= Am) .and. (cutOffVal >= Anm)) THEN
                trimM = mm-1
            ELSE
                EXIT
            END IF
        END DO
        M = trimM
    END IF
    ! the output coeffcient matrix
    A(:)=0.
    A(:) = A0(Mold+1-M:Mold+1+M)
    eta0 = etaL(1,:)
    END SUBROUTINE
    
    
END MODULE
    

