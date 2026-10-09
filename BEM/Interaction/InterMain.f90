
MODULE MInteraction
USE MPullResult
USE MWaveField
CONTAINS
    SUBROUTINE InterCalc(infile, conn_file, cent_file, motions)
    IMPLICIT NONE 
    character(len=100) :: infile, conn_file, cent_file, outpath
    REAL, DIMENSION(:,:), ALLOCATABLE :: hbs, M_, C_, M0, C0
    REAL, DIMENSION(:), ALLOCATABLE :: k0, ws, bs, betas
    REAL, DIMENSION(:,:,:), ALLOCATABLE :: A, B, A_, B_
    COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: DTM, AR, Fex, FTM, D_, T_, motions
    COMPLEX, DIMENSION(:,:,:,:), ALLOCATABLE :: Ar_
    REAL :: rho, g, h
    INTEGER :: n, bnum, nT, mmax, m1, m2, mCent, nB, cylnP, nInc
    INTEGER,DIMENSION(:),ALLOCATABLE :: mms
    
    nInc = 1
    ALLOCATE(M0(6,6))
    ALLOCATE(C0(6,6))
    
    CALL getBaseInfo(infile, rho, g, h, nT, nInc, nB, ws, betas, bs, cylnP, outpath)
    CALL get_hbs(conn_file, cent_file, hbs)
    CALL getM(infile, M0)   ! Mass mat
    CALL getC(infile, C0)   ! Hydrostatic mat
    CALL getDTM(DTM)
    CALL getFTM(FTM)
    CALL getAR(AR)
    
    ALLOCATE(k0(nT))
    DO n=1,nT
        CALL ComputeK(k0(n), ws(n), h, g)
    END DO
    
    bnum = size(hbs,dim=1)
    ALLOCATE(M_(6*bnum,6*bnum))
    ALLOCATE(C_(6*bnum,6*bnum))
    M_ = 0.
    C_ = 0.
    DO n=1,bnum
        M_( (6*(n-1)+1):(6*n), (6*(n-1)+1):(6*n) ) = M0(:,:)
        C_( (6*(n-1)+1):(6*n), (6*(n-1)+1):(6*n) ) = C0(:,:)
    END DO
    
    CALL getmm(mms)
    CALL get_D_T_M(D_, T_, nT, mms, bnum, DTM, hbs, k0)
    CALL get_diffraction(Fex, nT, nInc, betas, mms, bnum, hbs, k0, D_, T_, FTM)
    CALL getAB(infile, A, B)
    ALLOCATE(A_(nT,6*bnum,6*bnum))
    ALLOCATE(B_(nT,6*bnum,6*bnum))
    ALLOCATE(Ar_(nT,6*bnum,bnum,maxVal(mms)*2+1))
    CALL get_radiation(A_, B_, Ar_, nT, ws, bnum, A, B, D_, T_, mms, hbs, FTM, k0, AR)
    ALLOCATE(motions(nT, nInc, bnum*6))
    CALL calc_motions(motions, nT, nInc, ws, bnum, M_, C_, Fex, A_, B_)
    CALL write_files(nT, nInc, M_, C_, Fex, A_, B_, motions, bnum)
    END SUBROUTINE
    
    
    SUBROUTINE calc_motions(motions, nT, nInc, ws, bnum, M_, C_, Fex, A_, B_)
    IMPLICIT NONE
    INTEGER :: n,j,p,nT, bnum, nInc, info
    INTEGER, DIMENSION(:), ALLOCATABLE :: ipvt
    COMPLEX :: motions(:,:,:), Fex(:,:,:)
    COMPLEX, DIMENSION(:), ALLOCATABLE :: f
    COMPLEX, DIMENSION(:,:), ALLOCATABLE :: lhs
    REAL :: ws(:), M_(:,:), C_(:,:), A_(:,:,:), B_(:,:,:)
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    
    ALLOCATE(ipvt(6*bnum))
    ALLOCATE(lhs(6*bnum,6*bnum))
    ALLOCATE(f(6*bnum))
    
    motions = 0.
    DO n=1,nT
        lhs = -ws(n)**2.*(M_ + A_(n,:,:)) + II*ws(n)*B_(n,:,:) + C_
        DO j=1,nInc
            f = Fex(n,j,:)
            call cgefa ( lhs, 6*bnum, 6*bnum, ipvt, info )
            call cgesl ( lhs, 6*bnum, 6*bnum, ipvt, f, 0 )
            motions(n,j,:) = f
        END DO 
    END DO    
    
    END SUBROUTINE
    
    
    SUBROUTINE write_files(nT, nInc, M_, C_, Fex, A_, B_, motions, bnum)
    IMPLICIT NONE
    INTEGER :: n,j,p,nT, bnum, nInc
    COMPLEX :: motions(:,:,:), Fex(:,:,:)
    REAL :: M_(:,:), C_(:,:), A_(:,:,:), B_(:,:,:)
    
    OPEN(10,FILE='bem_run/results/inter_motions.dat')
    WRITE(10,*) nT,nInc,6*bnum
    DO n=1,nT
        DO j=1,nInc
            WRITE(10,'(<12*bnum>E16.7)')  motions(n,j,:)
        END DO
    END DO
    CLOSE(10)
    
    OPEN(10,FILE='bem_run/results/inter_M.dat')
    WRITE(10,*) 6*bnum,6*bnum
    DO n=1,6*bnum
        WRITE(10,'(<6*bnum>E16.7)')  M_(n,:)
    END DO
    CLOSE(10)
    
    OPEN(10,FILE='bem_run/results/inter_C.dat')
    WRITE(10,*) 6*bnum,6*bnum
    DO n=1,6*bnum
        WRITE(10,'(<6*bnum>E16.7)')  C_(n,:)
    END DO
    CLOSE(10)
    
    OPEN(10,FILE='bem_run/results/inter_Fex.dat')
    WRITE(10,*) nT,nInc,6*bnum
    DO n=1,nT
        DO j=1,nInc
            WRITE(10,'(<12*bnum>E16.7)')  Fex(n,j,:)
        END DO
    END DO
    CLOSE(10)
    
    OPEN(10,FILE='bem_run/results/inter_A.dat')
    WRITE(10,*) nT,6*bnum,6*bnum
    DO n=1,nT
        DO j=1,6*bnum
            WRITE(10,'(<6*bnum>E16.7)')  A_(n,j,:)
        END DO
    END DO
    CLOSE(10)
    
    OPEN(10,FILE='bem_run/results/inter_B.dat')
    WRITE(10,*) nT,6*bnum,6*bnum
    DO n=1,nT
        DO j=1,6*bnum
            WRITE(10,'(<6*bnum>E16.7)')  B_(n,j,:)
        END DO
    END DO
    CLOSE(10)    
    
    END SUBROUTINE
    
    
    SUBROUTINE get_D_T_M(D_, T_, nT, mms, bnum, DTM, hbs, k0)
    IMPLICIT NONE
    COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: D_, T_
    COMPLEX, DIMENSION(:,:), ALLOCATABLE :: Tij, aIa, GG
    COMPLEX :: DTM(:,:,:)
    INTEGER :: nT, nInc, n, m, i, j, bnum, mms(:), Mm, j1, j2, mCent, dofStart, dofStop, mmax, m1, m2
    REAL :: hbs(:,:), k0(:)
    ! get diffraction    
    mmax = maxVal(mms)*2+1
    ALLOCATE(D_(nT,mmax*bnum,mmax*bnum))
    D_ = 0.
    ALLOCATE(T_(nT,mmax*bnum,mmax*bnum))
    T_ = 0.
    DO n=1,nT
        Mm = mms(n)
        ALLOCATE(Tij(2*Mm+1, 2*Mm+1))        
        DO i=1,bnum
            m1 = (i-1)*(2*Mm+1)+1
            mCent = m1 + Mm
            m2 = m1 + 2*Mm
            D_(n,m1:m2,m1:m2) = DTM(n,1:2*Mm+1,1:2*Mm+1)
            DO j=1,bnum
                IF (j .ne. i) THEN
                    j1 = (j-1)*(2*Mm+1)+1
                    j2 = j1+2*Mm                    
                    CALL BasisTH(Mm, hbs(i,1), hbs(i,2), hbs(j,1), hbs(j,2), k0(n), Tij)
                    T_(n,m1:m2,j1:j2) = transpose(Tij)
                END IF
            END DO
        END DO
        DEALLOCATE(Tij)
    END DO
    END SUBROUTINE
    
    SUBROUTINE get_diffraction(Fex, nT, nInc, betas, mms, bnum, hbs, k0, D_, T_, FTM)
    IMPLICIT NONE
    COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: FEX
    COMPLEX, DIMENSION(:,:), ALLOCATABLE :: Tij, aIa, aS, aI
    COMPLEX :: D_(:,:,:), T_(:,:,:), FTM(:,:,:)
    COMPLEX, DIMENSION(:,:,:,:), ALLOCATABLE :: As_, Ai_
    INTEGER :: nT, nInc, n, m, i, j, bnum, mms(:), Mm, j1, j2, mCent, dofStart, dofStop, mmax
    REAL :: hbs(:,:), k0(:), betas(:)
    ! get diffraction    
    mmax = maxVal(mms)*2+1
    ALLOCATE(As_(nT,nInc,bnum,mmax))
    As_ = 0.
    ALLOCATE(Ai_(nT,nInc,bnum,mmax))
    Ai_ = 0.
    ALLOCATE(Fex(nT,nInc,6*bnum))
    Fex = 0.
    DO n=1,nT
        DO m=1,nInc
            Mm = mms(n)
            ALLOCATE(aIa(bnum*(2*Mm+1),1))
            aIa(:,:) = 0.
            DO j=1,bnum
               j1 = (j-1)*(2*Mm+1)+1
               j2 = j1+2*Mm
               CALL IncAmps(Mm, hbs(j,1), hbs(j,2), n, betas(m), k0(n), 1., 0., aIa(j1:j2,1))  ! beta=0 ??????? a and eps.....
            END DO
         
            ALLOCATE(aS(bnum*(2*Mm+1),1))
            aS(:,:) = 0.
            ALLOCATE(aI(bnum*(2*Mm+1),1))
            aI(:,:) = 0.
            CALL solveScatAmps(aS, aI, bnum*(2*Mm+1), n, bnum*(2*Mm+1), D_, T_, aIa)
            DO j=1,bnum
                j1 = (j-1)*(2*Mm+1)+1
                j2 = j1+2*Mm
                As_(n,m,j,1:2*Mm+1) = aS(j1:j2,1)
                Ai_(n,m,j,1:2*Mm+1) = aI(j1:j2,1)
            END DO
            dofStart = 1
            DO j=1,bnum
                dofStop = dofStart + 6-1
                Fex(n,m,dofStart:dofStop) = reshape( matmul(FTM(n,:,1:2*Mm+1), reshape(Ai_(n,m,j,1:2*Mm+1),[2*Mm+1,1])), [6] )
                dofStart = dofStop+1
            END DO
            DEALLOCATE(aIa)
            DEALLOCATE(aS)
            DEALLOCATE(aI)
        END DO
    END DO
    END SUBROUTINE
    
    SUBROUTINE get_radiation(A_, B_, Ar_, nT, ws, bnum, A, B, D_, T_, mms, hbs, FTM, k0, AR)
    IMPLICIT NONE
    INTEGER :: n, colDof, ldof1, bnum, m, q, mms(:), qdof1, p, qdof2, nT, dofm, ldof2, Mn, mmax
    COMPLEX :: D_(:,:,:), T_(:,:,:), FTM(:,:,:), AR(:,:,:)
    REAL :: A(:,:,:), B(:,:,:), A_(:,:,:), B_(:,:,:), ws(:), ww, hbs(:,:), k0(:)
    COMPLEX :: Ar_(:,:,:,:), aIlmqn
    COMPLEX,DIMENSION(:,:),ALLOCATABLE :: aIlmq, aRlmq, Z, Zm
    COMPLEX,DIMENSION(:),ALLOCATABLE :: zq, zn
    COMPLEX,PARAMETER :: II=CMPLX(0.,1.)
    
    ALLOCATE(Z(bnum*6,bnum*6))
    ALLOCATE(Zm(6,6))
    ALLOCATE(zq(6*bnum))
    ALLOCATE(zn(6))
    
    A_ = 0.
    B_ = 0.
    Ar_ = 0.
    
    mmax = maxVal(mms)*2+1
    DO n=1,nT
        ALLOCATE(aIlmq(bnum,2*mms(n)+1))
        ALLOCATE(aRlmq(bnum,2*mms(n)+1))
        colDof = 1
        ldof1 = 1
        ww = ws(n)
        Z(:,:) = 0.
        Zm = II*ww*A(n,:,:)+B(n,:,:)
        DO m=1,bnum
            dofm = 6
            ldof2 = ldof1+dofm-1
            DO q=1,6
                CALL incRadAmps(aIlmq, aRlmq, n, m, q, bnum, mmax*bnum, D_, T_, mms(n), hbs, k0, AR)
                zq(:) = 0.
                zq(ldof1:ldof2) = Zm(:,q)
                qdof1 = 1
                DO p=1,bnum
                    Mn = mms(n)
                    qdof2 = qdof1+6-1
                    zn = II/ww*matmul(FTM(n,:,1:2*mms(n)+1),aIlmq(p,:))
                    zq(qdof1:qdof2) = zq(qdof1:qdof2)+zn
                    qdof1 = qdof2+1
                END DO
                Z(:,colDof) = zq
                Ar_(n,colDof,:,1:2*mms(n)+1) = aRlmq(:,:)
                colDof = colDof +1
            END DO
            ldof1 = ldof2+1
        END DO
        A_(n,:,:) = AIMAG(Z)/ww
        B_(n,:,:) = real(Z)
        DEALLOCATE(aIlmq)
        DEALLOCATE(aRlmq)
    END DO
    END SUBROUTINE
           
    
    
    SUBROUTINE get_hbs(conn_file, cent_file, hbs)
    IMPLICIT NONE
    character(len=100) :: conn_file, cent_file
    REAL, DIMENSION(:,:), ALLOCATABLE :: hbs, nodes
    INTEGER :: num_mat, num_node, num_elem, num_cnode, i, inode
    
    OPEN(10,FILE=conn_file)
    READ(10,*) num_mat, num_node, num_elem
    DO i=1,num_mat
        READ(10,*)
    END DO
    ALLOCATE(nodes(num_node,3))
    DO i=1,num_node
        READ(10,*) nodes(i,1:3)
    END DO
    CLOSE(10)
    
    OPEN(10,FILE=cent_file)
    READ(10,*) num_node, num_cnode
    ALLOCATE(hbs(num_cnode,3))
    DO i=1,num_cnode
        READ(10,*) inode
        hbs(i,:) = nodes(inode,:)
    END DO
    CLOSE(10)
    
    END SUBROUTINE
        
END MODULE