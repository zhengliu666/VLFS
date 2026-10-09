!--------------------------------------------------------------------------------------
!
!   THhydro V1.0 - FEM
!
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
!
MODULE FEMMAIN

  IMPLICIT NONE
 
  CONTAINS
!---------------------------------------------------------------------------!
    SUBROUTINE fem_main()!
    USE FEMStiff
    USE MPullResult
!
    character(len=100) :: infile, conn_file, cent_file, outpath
    REAL, DIMENSION(:), ALLOCATABLE :: ws, bs, betas
    DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: m_, c_, ks, centL, a_, b_ , m_0, c_0
    DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: a, b
    DOUBLE COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: fex, motions
    DOUBLE COMPLEX, DIMENSION(:,:), ALLOCATABLE :: lhs, f0, tforce
    DOUBLE COMPLEX, DIMENSION(:,:,:,:), ALLOCATABLE :: forces
    DOUBLE COMPLEX, DIMENSION(:), ALLOCATABLE :: X, f
    REAL :: rho, g, h
    INTEGER :: n, j, i, p, bnum, nT, nB, nInc, cylnP, dof, dof0, num_node, num_elem, iT, ibeta
    DOUBLE COMPLEX,PARAMETER :: II=DCMPLX(0.d0,1.d0)

    infile='floatingbody.txt'
    conn_file='connection/connection.dat'
    cent_file='connection/centroid.dat'
    
    CALL conn_stiff(conn_file,ks,num_node,num_elem)
    CALL centMapL(cent_file,centL,bnum)
    CALL getBaseInfo(infile, rho, g, h, nT, nInc, nB, ws, betas, bs, cylnP, outpath)
    CALL getInterResult(m_0,c_0,a,b,fex)
    
    dof = 6*num_node
    dof0 = 6*bnum
    ALLOCATE(m_(dof,dof))
    ALLOCATE(c_(dof,dof))
    ALLOCATE(a_(dof,dof))
    ALLOCATE(b_(dof,dof))
    ALLOCATE(lhs(dof,dof))
    ALLOCATE(f(dof))
    ALLOCATE(f0(dof0,1))
    ALLOCATE(motions(nT,nInc,dof))
    motions = 0.
    m_ = matmul(matmul(centL,m_0),transpose(centL))
    c_ = matmul(matmul(centL,c_0),transpose(centL))
    DO n = 1,nT           
        a_ = matmul(matmul(centL,a(n,:,:)),transpose(centL))
        b_ = matmul(matmul(centL,b(n,:,:)),transpose(centL))        
        DO j = 1,nInc
            f0 = 0.
            f0(1:dof0,1) = fex(n,j,1:dof0)
            f = reshape(matmul(centL,f0),[dof])
            lhs = -(ws(n)**2.)*(m_ + a_) + II*ws(n)*b_ + c_ + ks
            call zgesv_dp ( lhs, dof, f )
            motions(n, j, :) = f
        END DO
    END DO
    
    ALLOCATE(forces(nT,nInc,12,num_elem))
    ALLOCATE(tforce(12,num_elem))
    ALLOCATE(X(dof))  !! 
    DO iT=1,nT
        DO ibeta=1,nInc
            X = motions(iT,ibeta,:)    ! motions, [nT,nbeta,nDof]
            CALL conn_force(conn_file, X, tforce)  ! [n_elem_dof, n_elem]
            forces(iT,ibeta,:,:) = tforce         ! [nT, nbeta] 
        END DO
    END DO
    
    
    OPEN(10,FILE='bem_run/results/fem_motions.dat')
    WRITE(10,*) nT,nInc,dof
    DO n=1,nT
        DO j=1,nInc
            WRITE(10,'(<2*dof>E16.7)')  motions(n,j,:)
        END DO
    END DO
    CLOSE(10)
    
    OPEN(10,FILE='bem_run/results/fem_forces.dat')
    WRITE(10,*) nT,nInc,12,num_elem
    DO n=1,nT
        DO j=1,nInc
            DO i=1,12
                WRITE(10,'(<2*num_elem>E16.7)')  forces(n,j,i,:)
            END DO
        END DO
    END DO
    CLOSE(10)
    
    END SUBROUTINE
    
    
    SUBROUTINE centMapL(centFile,centL,num_cnodes)
    ! matrix centL maps the BEM matrixes to the FEM global coordinate  
    character(len=100) :: centFile
    integer :: i,j,num_nodes, num_cnodes
    INTEGER,DIMENSION(:),ALLOCATABLE :: cnodes
    DOUBLE PRECISION,DIMENSION(:,:),ALLOCATABLE :: centL
    DOUBLE PRECISION :: diagone(6,6)
    
    OPEN(10,FILE=centFile)
    READ(10,*) num_nodes, num_cnodes
    ALLOCATE(cnodes(num_cnodes))
    DO i=1,num_cnodes
        READ(10,*) cnodes(i)
    END DO
    
    ALLOCATE(centL(num_nodes*6,num_cnodes*6))
    centL = 0.
    diagone = 0.
    DO j=1,6
        diagone(j,j) = 1.
    END DO
    DO j=1,num_cnodes
        i = cnodes(j)
        centL((i-1)*6+1:i*6,(j-1)*6+1:j*6) = diagone
    END DO
    
    END SUBROUTINE
    
    
    SUBROUTINE getInterResult(m_,c_,a,b,fex)
    DOUBLE PRECISION, DIMENSION(:,:), ALLOCATABLE :: m_, c_
    DOUBLE PRECISION, DIMENSION(:), ALLOCATABLE :: tline
    DOUBLE PRECISION, DIMENSION(:,:,:), ALLOCATABLE :: a, b
    DOUBLE COMPLEX, DIMENSION(:,:,:), ALLOCATABLE :: fex
    INTEGER :: i,j,n1,n2,n3
    DOUBLE COMPLEX,PARAMETER :: II=DCMPLX(0.d0,1.d0)
    
    ! m_
    OPEN(10,FILE='bem_run/results/inter_M.dat')
    READ(10,*) n1,n2
    ALLOCATE(m_(n1,n2))
    DO i=1,n1
        READ(10,*) m_(i,:)
    END DO
    CLOSE(10)
    ! c_
    OPEN(10,FILE='bem_run/results/inter_C.dat')
    READ(10,*) n1,n2
    ALLOCATE(c_(n1,n2))
    DO i=1,n1
        READ(10,*) c_(i,:)
    END DO
    CLOSE(10)
    ! a
    OPEN(10,FILE='bem_run/results/inter_A.dat')
    READ(10,*) n1,n2,n3
    ALLOCATE(a(n1,n2,n3))
    DO i=1,n1
        DO j=1,n2
            READ(10,*) a(i,j,:)     ! 
        END DO
    END DO
    CLOSE(10)
    ! b
    OPEN(10,FILE='bem_run/results/inter_B.dat')
    READ(10,*) n1,n2,n3
    ALLOCATE(b(n1,n2,n3))
    DO i=1,n1
        DO j=1,n2
            READ(10,*) b(i,j,:)
        END DO
    END DO
    CLOSE(10)
    ! fex
    OPEN(10,FILE='bem_run/results/inter_Fex.dat')
    READ(10,*) n1,n2,n3
    ALLOCATE(fex(n1,n2,n3))
    ALLOCATE(tline(n3*2))
    DO i=1,n1
        DO j=1,n2
            READ(10,*) tline
            fex(i,j,:) = tline(1:2*n3:2) + II*tline(2:2*n3:2)
        END DO
    END DO
    CLOSE(10)    
    
    END SUBROUTINE
    

END MODULE
    
