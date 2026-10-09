!--------------------------------------------------------------------------------------
!
!   THhydro V1.0
!
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
!
MODULE FEMStiff

  IMPLICIT NONE
 
  CONTAINS
!---------------------------------------------------------------------------!
    SUBROUTINE conn_stiff(conn_file, K, num_node, num_elem)
    USE Elements

    character(len=100) :: conn_file
    DOUBLE PRECISION,DIMENSION(:,:),ALLOCATABLE :: mats, nodes, elems, K
    DOUBLE COMPLEX,DIMENSION(:,:),ALLOCATABLE :: f
    DOUBLE PRECISION :: ke(12,12), ke1(12,12)
    INTEGER,DIMENSION(:,:),ALLOCATABLE :: IEN, LM
    INTEGER,DIMENSION(:),ALLOCATABLE :: IDD
    INTEGER :: i, e, num_elem, num_mat, num_node, nen, ndof, neq
    DOUBLE COMPLEX :: fe(12,1)
    
    OPEN(10,FILE=conn_file)
    READ(10,*) num_mat, num_node, num_elem
    ALLOCATE(mats(num_mat, 7))
    DO i=1,num_mat
        READ(10,*) mats(i,:)
    END DO
    ALLOCATE(nodes(num_node, 3))
    DO i=1,num_node
        READ(10,*) nodes(i,:)
    END DO
    ALLOCATE(elems(num_elem, 4))
    DO i=1,num_elem
        READ(10,*) elems(i,:)
    END DO
    CLOSE(10)
    
    ! ID_LM calculation
    nen = 2
    ndof = 6
    ALLOCATE(IEN(2,num_elem))
    IEN = int(transpose(elems(:,1:2)))
    CALL setup_ID_LM(IDD,LM,nen,ndof,num_node,num_elem,IEN)
    
    ! generate stiffness matrix
    neq = maxval(IDD)
    ALLOCATE(K(neq,neq))
    K = 0.
    ALLOCATE(f(neq,1))
    f = 0.
    DO e=1,num_elem
        IF (mats(int(elems(e,3)),1)==2.d0) THEN
            CALL spring_elem(ke,fe,ke1,nodes(int(elems(e,1)),:),nodes(int(elems(e,2)),:),mats(int(elems(e,3)),2:),elems(e,4))
        ELSE IF (mats(int(elems(e,3)),1)==1.d0) THEN
            CALL beam_elem(ke,fe,ke1,nodes(int(elems(e,1)),:),nodes(int(elems(e,2)),:),mats(int(elems(e,3)),2:),elems(e,4))
        ELSE
            WRITE(*,*) ' Element type not supported !!! '
            STOP
        END IF
        CALL assembly(K,f,e,ke,fe,nen,ndof,LM)
    END DO    
    
    END SUBROUTINE
    
    
    SUBROUTINE conn_force(conn_file, motions, tforce)
    ! get the connection (FEM) stiffness matrix from the conn_file
    USE Elements

    character(len=100) :: conn_file
    DOUBLE PRECISION,DIMENSION(:,:),ALLOCATABLE :: mats, nodes, elems, K
    DOUBLE COMPLEX,DIMENSION(:,:),ALLOCATABLE :: f
    DOUBLE PRECISION :: ke(12,12), ke1(12,12)
    INTEGER,DIMENSION(:,:),ALLOCATABLE :: IEN, LM
    INTEGER,DIMENSION(:),ALLOCATABLE :: IDD
    INTEGER :: i, e, num_elem, num_mat, num_node, nen, ndof
    DOUBLE COMPLEX :: motions(:), de(12,1), fe(12,1), tforce(:,:)
    DOUBLE COMPLEX,DIMENSION(:,:),ALLOCATABLE :: forces
    
    ! read data file
    OPEN(10,FILE=conn_file)
    READ(10,*) num_mat, num_node, num_elem
    ALLOCATE(mats(num_mat, 7))
    DO i=1,num_mat
        READ(10,*) mats(i,:)
    END DO
    ALLOCATE(nodes(num_node, 3))
    DO i=1,num_node
        READ(10,*) nodes(i,:)
    END DO
    ALLOCATE(elems(num_elem, 4))
    DO i=1,num_elem
        READ(10,*) elems(i,:)
    END DO
    CLOSE(10)
    
    ! ID_LM calculation
    nen = 2
    ndof = 6
    ALLOCATE(IEN(2,num_elem))
    IEN = int(transpose(elems(:,1:2)))
    CALL setup_ID_LM(IDD,LM,nen,ndof,num_node,num_elem,IEN)
    
    ! force calc
    ALLOCATE(forces(12,num_elem))
    DO e=1,num_elem
        IF (mats(int(elems(e,3)),1)==2.d0) THEN
            CALL spring_elem(ke,fe,ke1,nodes(int(elems(e,1)),:),nodes(int(elems(e,2)),:),mats(int(elems(e,3)),2:),elems(e,4))
        ELSE IF (mats(int(elems(e,3)),1)==1.d0) THEN
            CALL beam_elem(ke,fe,ke1,nodes(int(elems(e,1)),:),nodes(int(elems(e,2)),:),mats(int(elems(e,3)),2:),elems(e,4))
        ELSE
            WRITE(*,*) ' Element type not supported !!! '
            STOP
        END IF
        de = reshape(motions(LM(:,e)),[12,1])
        fe = matmul(ke1,de)
        tforce(:,e) = fe(:,1)
    END DO
    
    END SUBROUTINE
    
    
    
    
    SUBROUTINE setup_ID_LM(IDD,LM,nen,ndof,nnode,nel,IEN)

    INTEGER,DIMENSION(:,:),ALLOCATABLE :: LM
    INTEGER,DIMENSION(:),ALLOCATABLE :: IDD, flags
    INTEGER :: i, j, n, blk, k, nel, nnode, nen, ndof, neq, countt, count1, nd, IEN(:,:)
    
    ! ID, IEN, LM matrix calc
    ! nen, num of element node. 2 for beam.
    ! ndof, num of dof for each node. 6 for beam.
    ! nel, num of elements
    ! nnode, num of nodes of the whole structure
    ! IEN, elements, [nen,nel]
    ! ID, [ndof*nNodes], represents dofs of nodes. neq = ndof*nNodes 
    ! IEN, [nen,nelem], every line of IEN represents nodes of a certain element. 
    ! LM, [nen*ndof, nelem], every line of LM represents all the dofs of a certain element.

    neq = ndof*nnode
    countt = 0 
    count1 = 0
    nd = 0
    ALLOCATE(flags(neq))
    ALLOCATE(IDD(neq))
    ALLOCATE(LM(nen*ndof,nel))
    flags = 0
    DO i=1,neq
       IF (flags(i) == 2) THEN ! check if a node on essential boundary
          countt = countt + 1
          IDD(i) = countt; ! arrange essential B.C nodes first
       ELSE
          count1 = count1 + 1
          IDD(i) = nd + count1
       END IF
    END DO
    DO i=1,nel
       n = 1
       DO j = 1,nen
          blk = ndof*(IEN(j,i)-1)
          DO k = 1,ndof
             LM(n,i) = IDD( blk + k )
             n = n + 1
          END DO
       END DO
    END DO
    END SUBROUTINE
        
    
    SUBROUTINE assembly(K,f,e,ke,fe,nen,ndof,LM) 

    DOUBLE PRECISION,DIMENSION(:,:),ALLOCATABLE :: K
    DOUBLE COMPLEX,DIMENSION(:,:),ALLOCATABLE :: f
    DOUBLE PRECISION :: ke(:,:)
    DOUBLE COMPLEX :: fe(:,:)
    INTEGER :: LM(:,:)
    INTEGER :: e, i, j, nen, ndof, loop1, loop2
    ! assemble element matrices and vectors 
    
    DO loop1 = 1,nen*ndof 
        i = LM(loop1,e)
        f(i,1) =  f(i,1) + fe(loop1,1)   ! assemble element vectors 
        DO loop2 = 1,nen*ndof 
            j = LM(loop2,e)
            K(i,j) = K(i,j) + ke(loop1,loop2)  ! assemble element matrices 
        END DO
    END DO
    
    END SUBROUTINE
    
END MODULE
    
