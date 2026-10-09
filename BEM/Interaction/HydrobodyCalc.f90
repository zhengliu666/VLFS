
MODULE MHydroBody
USE MPullResult
USE MWaveField
CONTAINS
    SUBROUTINE HydroCalc(infile, cutOff, accTrim, DTM, DTML, FTM, FTML, AR)
    USE fourier
    IMPLICIT NONE  
    character(len=100) :: infile, outpath 
    TYPE(TCylWaveFields) :: rwf, swf, iwf
    REAL :: rho, g, h, r0
    INTEGER :: it, nT, nB, nInc, nP, Mb, Mb2, i, Ntheta, Nz, cutOff, accTrim, M, q, doft
    INTEGER,DIMENSION(:),ALLOCATABLE :: trimMs, DTML, FTML, ARL
    REAL,DIMENSION(:),ALLOCATABLE :: ws, bs, k0, theta, z, tM, betas
    REAL,DIMENSION(:,:),ALLOCATABLE :: points
    COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: Fe, etaR, etaS, etaI, AR, DTM, FTM
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: etaq, aSb, D, fbeta
    COMPLEX,DIMENSION(:),ALLOCATABLE :: aS, eta0, bm, expinpi, X
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    REAL,PARAMETER :: PI=4.*ATAN(1.)
    
    CALL getBaseInfo(infile, rho, g, h, nT, nInc, nB, ws, betas, bs, nP, outpath)
    CALL getFe(infile, Fe)
    CALL getCylWaveField(infile, rwf, swf, iwf, points)
    CALL getCylSurface(infile, r0, theta, z, Ntheta, Nz)
    
    ALLOCATE(etaS(nT,nB,nP))
    DO i=1,nB
        etaS(:,i,:)=swf%fields(i)%presure/(rho*g)
    END DO
    doft=6
    ALLOCATE(etaR(nT,doft,nP))
    DO i=1,doft
        etaR(:,i,:)=rwf%fields(i)%presure/(rho*g)
    END DO
    
    Mb = nB
    IF (mod(Mb,2) .eq. 1) THEN
        Mb2 = (Mb-1)/2 
    ELSE
        Mb2 = Mb/2-1
    END IF
    ALLOCATE(k0(nT))
    DO i=1,nT
        CALL ComputeK(k0(i), ws(i), h, g)
    END DO

    ALLOCATE(aSb(2*Mb2+1, Mb))
    ALLOCATE(AR(nT, doft, 2*Mb2+1))
    ALLOCATE(ARL(nT))
    ALLOCATE(trimMs(Mb+doft))
    ALLOCATE(aS(2*Mb2+1))
    ALLOCATE(eta0(Ntheta))
    ALLOCATE(DTM(nT,2*Mb2+1,2*Mb2+1))
    DTM(:,:,:)=0.
    ALLOCATE(DTML(nT))
    ALLOCATE(FTM(nT,doft,2*Mb2+1))
    FTM(:,:,:)=0.
    ALLOCATE(FTML(nT))
    ALLOCATE(etaq(Nz, Ntheta))
    ALLOCATE(fbeta(nB, doft))
    DO it=1,nT
        aSb(:,:) = 0.
        trimMs(:) = 0
        DO q=1,Mb
            etaq = transpose(reshape(etaS(it,q,:), (/Ntheta, Nz/)))
            CALL waveDecomp(k0(it), r0, theta, z, h, etaq, Mb2, Nz, Ntheta, aS, eta0, 0, -1)            
            CALL getTrimM(aS, eta0, cutOff, accTrim, theta, k0(it), r0, trimMs(q), Mb2)
            aSb(:,q) = aS
        end DO
        ! Get radiation coeffs
        DO q=1,doft
            etaq = transpose(reshape(etaR(it,q,:), (/Ntheta, Nz/)))
            CALL waveDecomp(k0(it), r0, theta, z, h, etaq, Mb2, Nz, Ntheta, aS, eta0, 0, -1)
            CALL getTrimM(aS, eta0, cutOff, accTrim, theta, k0(it), r0, trimMs(Mb+q), Mb2)
            AR(it, q, :) = aS
        end DO
        M = MaxVal(trimMs)
        aSb(1:2*M+1,1:Mb) = aSb(Mb2-M+1:Mb2+M+1,:)
        DO q=1,doft
            AR(it, q, 1:2*M+1) = AR(it, q, Mb2-M+1:Mb2+M+1)
        end DO
        ARL(it) = 2*M+1
        ALLOCATE(D(2*M+1, 2*M+1))
        D(:,:) = 0.
        ALLOCATE(tM(2*M+1))
        ALLOCATE(expinpi(2*M+1))
        tM = 0.
        expinpi = 0.
        DO q=1,2*M+1
            tM(q)=0.+q-1-M
        END DO
        expinpi = exp(II*tM*pi/2)
        ALLOCATE(bm(2*M+1))
        ALLOCATE(X(Mb))
        DO q=-M,M
            X = aSb(q+M+1,:)
            CALL ifft(X,size(X))
            bm(:) = 0.
            bm(M+1) =  X(1)
            bm(M+2:2*M+1) = X(2:M+1)
            bm(M:1:-1) = X(nB:nB-M+1:-1)
            D(q+M+1,:) = expinpi*bm
        end do
        if (cutOff .gt. 0) then
            CALL roundSigFig(D, cutOff)
        end if
        DTM(it,1:2*M+1,1:2*M+1) = D
        DTML(it) = 2*M+1
        DEALLOCATE(D)
        DEALLOCATE(X)
        fbeta = Fe(it,:,:)
        ALLOCATE(D(doft, 2*M+1))
        D(:,:) = 0.
        ALLOCATE(X(nB))
        DO q=1,doft
            X = fbeta(:,q)
            CALL ifft(X,size(X))
            bm(:) = 0.
            bm(M+1) = X(1)
            bm(M+2:2*M+1) = X(2:M+1)
            bm(M:1:-1) = X(nB:nB-M+1:-1)
            D(q,:) = expinpi*bm
        end DO
        if (cutOff .gt. 0) then
            CALL roundSigFig(D, cutOff)
        end if
        FTM(it,1:doft,1:2*M+1) = D
        FTML(it) = 2*M+1
        DEALLOCATE(D)
        DEALLOCATE(X)
        DEALLOCATE(tM)
        DEALLOCATE(expinpi)
        DEALLOCATE(bm)
    END DO

    OPEN(10,FILE='bem_run/results/DTM.dat')
    WRITE(10,*) nT,2*Mb2+1,2*Mb2+1
    WRITE(10,'(<nT>I)') DTML(:)
    DO it=1,nT
        M = DTML(it)
        WRITE(10, *) M        
        ALLOCATE(tM(2*M))
        DO q=1,M
            tM(1:2*M:2) = real(DTM(it,q,1:M))
            tM(2:2*M:2) = AIMAG(DTM(it,q,1:M))
            WRITE(10,'(<2*M>E16.7)') tM
        END DO
        DEALLOCATE(tM)
    END DO
    CLOSE(10)
    
    OPEN(10,FILE='bem_run/results/FTM.dat')
    WRITE(10,*) nT,doft,2*Mb2+1
    WRITE(10,'(<nT>I)') FTML(:)
    DO it=1,nT
        M = FTML(it)
        WRITE(10, *) M
        ALLOCATE(tM(2*M))
        DO q=1,doft
            tM(1:2*M:2) = real(FTM(it,q,1:M))
            tM(2:2*M:2) = AIMAG(FTM(it,q,1:M))
            WRITE(10,'(<2*M>E16.7)') tM
        END DO
        DEALLOCATE(tM)
    END DO
    CLOSE(10)
    
    OPEN(10,FILE='bem_run/results/AR.dat')
    WRITE(10,*) nT, doft, 2*Mb2+1
    WRITE(10,'(<nT>I)') ARL(:)
    DO it=1,nT
        M = ARL(it)
        WRITE(10, *) M
        ALLOCATE(tM(2*M))
        DO q=1,doft
            tM(1:2*M:2) = real(AR(it,q,1:M))
            tM(2:2*M:2) = AIMAG(AR(it,q,1:M))
            WRITE(10,'(<2*M>E16.7)') tM
        END DO
        DEALLOCATE(tM)
    END DO
    CLOSE(10)
    
    END SUBROUTINE
        
        
        
    SUBROUTINE getTrimM(A, eta0, sigFigs, accTrim, theta, k0, r0, trimM, M)
    COMPLEX :: A(:), eta0(:)
    REAL :: theta(:)
    COMPLEX,DIMENSION(:),ALLOCATABLE :: Atrim, H, eta, Hm, Hm0, ttt, Hnm
    REAL,DIMENSION(:),ALLOCATABLE :: tmp, errr
    INTEGER :: sigFigs, accTrim, M, im, i, trimM
    REAL :: r0, maxVall, expV, cutOffVal, Am, Anm, k0
    COMPLEX :: H0
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    ALLOCATE(Atrim(2*M+1))
    trimM = M
    IF (sigFigs .gt. 0) THEN
        maxVall = MaxVal(abs(eta0))
        expV = floor(log10(maxVall))
        cutOffVal = 10**(expV-sigFigs)
        DO im=M,1,-1
            Am = abs(A(M+1+im))
            Anm = abs(A(M+1-im))
            IF ((cutOffVal .ge. Am) .and. (cutOffVal .ge. Anm)) THEN
                trimM = im-1
            ELSE
                EXIT
            END IF
        END DO        
        ATrim(:) = 0.
        Atrim(M+1-trimM:M+1+trimM) = A(M+1-trimM:M+1+trimM)
        DO i=1,size(ATrim)
            Atrim(i) = Atrim(i)/cutOffVal
            Atrim(i) = (NINT((real(Atrim(i))))+II*NINT((AIMAG(Atrim(i)))))*cutOffVal
        END DO
    ELSE
        Atrim = A
    END IF

    IF (accTrim) THEN    
        ALLOCATE(Hm(M)) 
        ALLOCATE(Hnm(M))
        ALLOCATE(Hm0(0:M))
        ALLOCATE(ttt(0:M))
        CALL ch12n ( M, k0*r0+0.0*II, nm, ttt, ttt, Hm0, ttt )
        Hm(1:M) = Hm0(1:M)
        H0 = Hm0(0)
        ALLOCATE(tmp(M))
        DO im=1,M
            tmp(im) = im+0.
        END DO
        Hnm = (-1)**(tmp)*Hm
        ALLOCATE(H(2*M+1))
        H(1:M) = Hnm(M:1:-1)
        H(M+1) = H0
        H(M+2:2*M+1) = Hm
        ALLOCATE(eta(size(theta)))
        ALLOCATE(errr(size(theta)))
        DO Mt=0,trimM
            eta(:) = 0.
            DO im=-Mt,Mt
                eta = eta + A(M+1+im)*H(M+1+im)*exp(II*im*theta)
            END DO
            errr = abs(eta - eta0)/abs(eta0)
            IF (sum(errr)/size(errr) < 0.01) THEN
                trimM = Mt
                EXIT
            END IF
        END DO
    END IF
    END SUBROUTINE
        
    SUBROUTINE roundSigFig(Din, sigFig)
    IMPLICIT NONE
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    INTEGER :: sigFig, i, j
    COMPLEX :: Din(:,:)
    REAL :: maxVall, expV, cutOffVal
    maxVall = MaxVal(abs(Din))
    expV = floor(log10(maxVall))
    cutOffVal = 10.**(expV-sigFig)
    DO i=1,size(Din,dim=1)
        DO j=1,size(Din,dim=2)
            Din(i,j) = Din(i,j)/cutOffVal
            Din(i,j) = (NINT((real(Din(i,j))))+II*NINT((AIMAG(Din(i,j)))))*cutOffVal
        END DO
    END DO
    END SUBROUTINE
        
        
END MODULE        
        

