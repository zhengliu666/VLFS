

MODULE MPullResult
USE MWaveField
CONTAINS

    SUBROUTINE getBaseInfo(infile, rho, g, h, nw, nBeta, nB, ws, betas, bs, cylnP, outpath)
    IMPLICIT NONE  
    character(len=100) :: infile, outpath
    INTEGER :: wcnt, iwcnt, Betacnt, iBetacnt, nw, nB, nBeta, n, cylnP, nt_cyl, nz_cyl, ifCyl
    REAL :: rho, g, h, wlim1, wlim2, Betalim1, Betalim2, rk
    REAL,DIMENSION(:),ALLOCATABLE :: ws, betas, bs
    REAL :: PI=4.*ATAN(1.)
    
    OPEN(10,FILE=infile)
    READ(10,*)
    READ(10,*) outpath
    READ(10,*) rho, g, h
    READ(10,*)
    READ(10,*)
    READ(10,*) wcnt, wlim1, wlim2                   
    READ(10,*) iwcnt
    nw=wcnt+iwcnt
    ALLOCATE(ws(nw))
    READ(10,*) ws(wcnt+1:nw)
    IF (wcnt.GT.1) THEN
        DO n=1,wcnt
            ws(n)=(wlim1+(wlim2-wlim1)*(n-1)/(wcnt-1))
        END DO
    ELSEIF (wcnt.EQ.1) THEN
        ws(1)=wlim1
    END IF
    
    READ(10,*) Betacnt, Betalim1, Betalim2
    READ(10,*) iBetacnt
    nBeta=Betacnt+iBetacnt
    ALLOCATE(betas(nBeta))
    READ(10,*) betas(Betacnt+1:nBeta)
    IF (Betacnt.GT.1) THEN
        DO n=1,Betacnt
            betas(n)=(Betalim1+(Betalim2-Betalim1)*(n-1)/(Betacnt-1))
        END DO
    ELSEIF (Betacnt.EQ.1) THEN
        betas(1)=Betalim1
    END IF
    betas=betas*PI/180.
    READ(10,*) nB
    READ(10,*) ifCyl, rk, nt_cyl, nz_cyl
    cylnP = nt_cyl*nz_cyl
    ALLOCATE(bs(nB))
    DO n=1,nB
        bs(n)=((2*PI*(1.-1./nB))*(n-1)/(nB-1))
    END DO
    CLOSE(10)
    
    END SUBROUTINE
    

    SUBROUTINE getCylSurface(infile, r, theta, z, cylNTheta, cylNz)
    IMPLICIT NONE
    character(len=100) :: infile, outpath
    INTEGER :: cylNTheta, cylNz, nPoint, nPanel, i, useCylSurf, Ntheta, Nz
    REAL, DIMENSION(:), ALLOCATABLE :: theta, z
    REAL :: tmp, h, r
    REAL :: PI=4.*ATAN(1.)
    
    OPEN(10,FILE=infile)
    READ(10,*)
    READ(10,*) outpath
    READ(10,*) tmp, tmp, h
    READ(10,*)
    CLOSE(10)
    
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/Nemoh.cal')
    DO i=1,35
        READ(10,*)
    END DO
    READ(10,*) r,cylNTheta,cylNz
    CLOSE(10)

    nPoint=cylNTheta*cylNz
    nPanel=cylNTheta*(cylNz-1)
    ALLOCATE(z(cylNz))
    ALLOCATE(theta(cylNTheta))
    DO i=1,cylNz
        IF (cylNz .EQ. 1) THEN
            z(i) = 0
        ELSE
            z(i) = -h*(1.-COS(PI/2.*(i-1.)/(cylNz-1.)))
        END IF
    END DO
    DO i=1,cylNTheta
        theta(i) = 2.*PI*(i-1)/cylNTheta
    END DO
    
    END SUBROUTINE
    
    
    SUBROUTINE getFe(infile, Fe)
    IMPLICIT NONE  
    character(len=100) :: infile, outpath
    INTEGER :: Tcnt, iTcnt, doft, nT, nB, m, l, n, i
    REAL,DIMENSION(:),ALLOCATABLE :: tline
    REAL,DIMENSION(:,:,:),ALLOCATABLE :: Famp, Fphi
    COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: Fe
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    
    OPEN(10,FILE=infile)
    READ(10,*)
    READ(10,*) outpath
    READ(10,*)
    READ(10,*)
    READ(10,*)
    READ(10,*) Tcnt           
    READ(10,*) iTcnt
    READ(10,*)
    READ(10,*)
    READ(10,*)
    READ(10,*)
    READ(10,*) nB
    CLOSE(10)
    
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/results/ExcitationForce.tec')
    DO i=1,7
        READ(10,*)
    END DO
    doft=6
    nT=Tcnt+iTcnt
    ALLOCATE(Famp(nT,nB,doft))
    ALLOCATE(Fphi(nT,nB,doft))
    ALLOCATE(Fe(nT,nB,doft))
    ALLOCATE(tline(1+2*doft))
    DO m=1,nB
        READ(10,*)
        DO l=1,nT
            READ(10,*) tline
            DO n=1,doft
                Famp(l,m,n)=tline(2*n)
                Fphi(l,m,n)=tline(2*n+1)
            END DO
        END DO
        !!!!!!!! read a blank line?
    END DO
    CLOSE(10)
    Fe=Famp*exp(-II*Fphi)
    
    END SUBROUTINE

    
    SUBROUTINE getAB(infile, A, B)
    IMPLICIT NONE
    character(len=100) :: infile, outpath
    INTEGER :: Tcnt, iTcnt, doft, nT, nB, m, l, n, i
    REAL,DIMENSION(:),ALLOCATABLE :: tline
    REAL,DIMENSION(:,:,:),ALLOCATABLE :: A, B
    
    OPEN(10,FILE=infile)
    READ(10,*)
    READ(10,*) outpath
    READ(10,*)
    READ(10,*)
    READ(10,*)
    READ(10,*) Tcnt             
    READ(10,*) iTcnt
    READ(10,*)
    READ(10,*)
    READ(10,*)
    READ(10,*)
    READ(10,*) nB
    CLOSE(10)
    
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/results/RadiationCoefficients.tec')
    DO i=1,7
        READ(10,*)
    END DO
    doft=6
    nT=Tcnt+iTcnt
    ALLOCATE(A(nT, doft, doft))
    ALLOCATE(B(nT, doft, doft))
    ALLOCATE(tline(2*doft+1))
    DO m=1,doft
        READ(10,*)
        DO l=1,nT
            READ(10,*) tline
            DO n=1,doft
                A(l,m,n)=tline(2*n)
                B(l,m,n)=tline(2*n+1)
            END DO
        END DO
    END DO
    CLOSE(10)
    
    END SUBROUTINE
    
    SUBROUTINE getM(infile, M)
    IMPLICIT NONE
    character(len=100) :: infile, outpath
    INTEGER :: n
    REAL,DIMENSION(6,6) :: M
    
    OPEN(10,FILE=infile)
    READ(10,*)
    READ(10,*) outpath
    CLOSE(10)
    
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/Mesh/M.dat')
    DO n=1,6
        READ(10,*) M(n,:)
    END DO
    CLOSE(10)
    
    END SUBROUTINE
    
    SUBROUTINE getC(infile, C)
    IMPLICIT NONE
    character(len=100) :: infile, outpath
    INTEGER :: n
    REAL,DIMENSION(6,6) :: C
    
    OPEN(10,FILE=infile)
    READ(10,*)
    READ(10,*) outpath
    CLOSE(10)
    
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/Mesh/KH.dat')
    DO n=1,6
        READ(10,*) C(n,:)
    END DO
    CLOSE(10)
    
    END SUBROUTINE
    
    SUBROUTINE getmm(mm)
    IMPLICIT NONE
    INTEGER :: nT
    INTEGER,DIMENSION(:),ALLOCATABLE :: mm
    OPEN(10,FILE='bem_run/results/DTM.dat')
    READ(10,*) nT
    ALLOCATE(mm(nT))
    READ(10,*) mm
    CLOSE(10)
    mm = (mm-1)/2
    END SUBROUTINE
    
    SUBROUTINE getDTM(DTM)
    IMPLICIT NONE
    COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: DTM
    INTEGER :: nT, mmax, n, i, tm
    INTEGER,DIMENSION(:),ALLOCATABLE :: mm
    REAL,DIMENSION(:),ALLOCATABLE :: tmp
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    OPEN(10,FILE='bem_run/results/DTM.dat')
    READ(10,*) nT
    ALLOCATE(mm(nT))
    READ(10,*) mm
    mmax = maxVal(mm)
    ALLOCATE(DTM(nT,mmax,mmax))
    DTM(:,:,:) = 0.
    DO n=1,nT
        READ(10,*) tm
        ALLOCATE(tmp(tm*2))
        DO i=1,tm
            READ(10,*) tmp
            DTM(n,i,1:tm) = tmp(1:2*tm:2) + II*tmp(2:2*tm:2)
        END DO
        DEALLOCATE(tmp)
    END DO
    END SUBROUTINE
    
    SUBROUTINE getFTM(FTM)
    IMPLICIT NONE
    COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: FTM
    INTEGER :: nT, mmax, n, i, tm, doft
    INTEGER,DIMENSION(:),ALLOCATABLE :: mm
    REAL,DIMENSION(:),ALLOCATABLE :: tmp
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    OPEN(10,FILE='bem_run/results/FTM.dat')
    READ(10,*) nT, doft
    ALLOCATE(mm(nT))
    READ(10,*) mm
    mmax = maxVal(mm)
    ALLOCATE(FTM(nT,doft,mmax))
    FTM(:,:,:) = 0.
    DO n=1,nT
        READ(10,*) tm
        ALLOCATE(tmp(tm*2))
        DO i=1,doft
            READ(10,*) tmp
            FTM(n,i,1:tm) = tmp(1:2*tm:2) + II*tmp(2:2*tm:2)
        END DO
        DEALLOCATE(tmp)
    END DO
    END SUBROUTINE
    
    SUBROUTINE getAR(AR)
    IMPLICIT NONE
    COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: AR
    INTEGER :: nT, mmax, n, i, tm, doft
    INTEGER,DIMENSION(:),ALLOCATABLE :: mm
    REAL,DIMENSION(:),ALLOCATABLE :: tmp
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    OPEN(10,FILE='bem_run/results/AR.dat')
    READ(10,*) nT, doft
    ALLOCATE(mm(nT))
    READ(10,*) mm
    mmax = maxVal(mm)
    ALLOCATE(AR(nT,doft,mmax))
    AR(:,:,:) = 0.
    DO n=1,nT
        READ(10,*) tm
        ALLOCATE(tmp(tm*2))
        DO i=1,doft
            READ(10,*) tmp
            AR(n,i,1:tm) = tmp(1:2*tm:2) + II*tmp(2:2*tm:2)
        END DO
        DEALLOCATE(tmp)
    END DO
    END SUBROUTINE
    
    !SUBROUTINE readCylnP(ifile, nP)
    !IMPLICIT NONE
    !character(len=100) :: ifile, tmp
    !INTEGER :: nP
    !REAL :: line(7)
    !OPEN(10,FILE=ifile)
    !READ(10,*)
    !READ(10,*) tmp, tmp, nP
    !CLOSE(10)
    !END SUBROUTINE
    
    
    SUBROUTINE readCylField(iprob, nP, eta, points)
    IMPLICIT NONE
    character(len=100) :: ifile, tmp
    INTEGER :: nP, n, iprob
    !COMPLEX,DIMENSION(:),ALLOCATABLE :: eta
    COMPLEX eta(:)
    REAL,DIMENSION(:,:),ALLOCATABLE :: points
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    REAL :: line(7)
    CHARACTER*5 :: str  
    
    WRITE(str,'(I5)') iprob
    OPEN(10,FILE='bem_run/results/cylsurface.'//str//'.dat')
    READ(10,*)
    READ(10,*)
    DO n=1,nP
        READ(10,*) line
        points(n,1:3)=line(1:3)
        eta(n)=line(4)*exp(-II*line(5))
    END DO
    CLOSE(10)
    END SUBROUTINE
    
    
    
    SUBROUTINE getCylWaveField(infile, rwfds, swfds, iwfds, points)
    IMPLICIT NONE
    character(len=100) :: infile, outpath, ifile
    INTEGER :: nbod, i, doft, nT, nB, nBeta, m, l, n, nProb, iprob, nP
    REAL,DIMENSION(:),ALLOCATABLE :: ws, bs, betas, ts, tline
    TYPE(TCylWaveFields) :: rwfds, swfds, iwfds
    COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: etaS, etaR
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: P
    COMPLEX,DIMENSION(:),ALLOCATABLE :: eta, tP
    REAL,DIMENSION(:,:),ALLOCATABLE :: presure
    REAL,DIMENSION(:,:,:,:),ALLOCATABLE :: vel
    REAL,DIMENSION(:,:),ALLOCATABLE :: points
    REAL :: Tlim1, Tlim2, wlim1, wlim2, Blim1, Blim2, rho, g, h      
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    REAL,PARAMETER :: PI=4.D0*DATAN(1.D0)
    
    CALL getBaseInfo(infile, rho, g, h, nT, nBeta, nB, ws, betas, bs, nP, outpath)
    ALLOCATE(ts(nT))
    ts=2.*PI/ws
    doft=6
    nProb = nT*(doft + nB)
    ALLOCATE(presure(nT,nP))
    ALLOCATE(vel(nT,nB,3,nP))
    ALLOCATE(points(nP,3))
    ALLOCATE(etaS(nT,nB,nP))
    ALLOCATE(etaR(nT,doft,nP))
    ALLOCATE(P(nT,nP))
    ALLOCATE(eta(nP))
    ALLOCATE(tP(nP))
                
    iprob=0
    DO m=1,nT
        ! diffraction
        DO n=1,nB   
            iprob=iprob+1
            !CALL readCylField(TRIM(adjustL(outpath))//'/bem_run/results/cylsurface.'//str//'.dat', nP, eta, points)
            !CALL readCylField(TRIM(adjustL(outpath))//'/bem_run/results/cylsurface.'//'.dat', nP, eta, points)
            CALL readCylField(iprob, nP, etaS(m,n,:), points)
        END DO
        ! radiation
        DO n=1,doft
            iprob=iprob+1
            CALL readCylField(iprob, nP, etaR(m,n,:), points)
            etaR(m,n,:) = II*(2.*PI)/ts(m)*etaR(m,n,:)
        END DO
    END DO
    ! r wavefield
    ALLOCATE(rwfds%fields(doft))
    DO m=1,doft
        P(:,:)=0.
        DO n=1,nT
            P(n,:)=rho*g*etaR(n,m,:)
        END DO
        CALL MakeCylWaveField(rwfds%fields(m), P, points, nT, nB, nP) 
    END DO
    ! 
    ALLOCATE(swfds%fields(nB))
    ALLOCATE(iwfds%fields(nB))
    DO m=1,nB
        P(:,:)=0.
        DO n=1,nT
            P(n,:)=rho*g*etaS(n,m,:)
        END DO
        CALL MakeCylWaveField(swfds%fields(m), P, points, nT, nB, nP) 
        P(:,:)=0.
        DO n=1,nT
            CALL ComputePlaneWave(P(n,:), rho, g, h, ws(n), bs(m), points, nP)
        END DO
        CALL MakeCylWaveField(iwfds%fields(m), P, points, nT, nB, nP)
    END DO
    END SUBROUTINE
    

END MODULE
    