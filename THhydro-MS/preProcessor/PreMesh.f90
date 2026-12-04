!--------------------------------------------------------------------------------------
!
!   Copyright 2014 Ecole Centrale de Nantes, 1 rue de la Noë, 44300 Nantes, France
!
!   Licensed under the Apache License, Version 2.0 (the "License");
!   you may not use this file except in compliance with the License.
!   You may obtain a copy of the License at
!
!       http://www.apache.org/licenses/LICENSE-2.0
!
!   Unless required by applicable law or agreed to in writing, software
!   distributed under the License is distributed on an "AS IS" BASIS,
!   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!   See the License for the specific language governing permissions and
!   limitations under the License. 
!
!   Contributors list:
!   - A. Babarit  
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): preProcessor/Mesh.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!   PreMMesh Module - Mesh data structure and operations
!   Handles mesh reading, storage, and basic calculations for panel methods
!--------------------------------------------------------------------------------------
    MODULE PreMMesh
!    
!   Mesh data structure for panel method computations
    TYPE TMesh
        INTEGER :: Isym                             ! Symmetry flag about xOz plane (1=symmetric, 0=asymmetric)
        INTEGER :: Npoints                          ! Total number of nodes in mesh
        INTEGER :: Npanels                          ! Total number of panels (quadrilaterals)
        INTEGER :: Nbodies                          ! Total number of bodies in the system
        REAL,ALLOCATABLE :: X(:,:)                  ! Node coordinates (3 x Npoints)
        REAL,ALLOCATABLE :: N(:,:)                  ! Panel normal vectors (3 x Npanels)
        REAL,ALLOCATABLE :: XM(:,:)                 ! Panel center coordinates (3 x Npanels)
        INTEGER,ALLOCATABLE :: P(:,:)               ! Panel connectivity (4 x Npanels), nodes per panel
        INTEGER,ALLOCATABLE :: cPanel(:)            ! Body index for each panel (1 to Nbodies)
        REAL,ALLOCATABLE :: A(:)                    ! Area of each panel
        INTEGER,ALLOCATABLE :: LastPanel(:)         ! Last panel index for each body
        REAL,ALLOCATABLE :: CG(:,:)                 ! Center of gravity for each body (3 x Nbodies)
    END TYPE TMesh
!    
    CONTAINS 
!
!   Module subroutines for mesh operations:
!     - CreateTMesh    : Initialize mesh structure
!     - CopyTMesh      : Copy mesh data from source to target
!     - ReadTMesh      : Read mesh from input files and compute derived quantities
!     - DeleteTMesh    : Deallocate mesh memory
!
!-----------------------------------------------------------------------
!   CreateTMesh - Allocate and initialize mesh structure
!-----------------------------------------------------------------------
        SUBROUTINE CreateTMesh(Mesh,Npoints,Npanels,Nbodies)
        IMPLICIT NONE
        TYPE(TMesh) :: Mesh
        INTEGER :: Npoints,Npanels,Nbodies
        
        ! Set mesh dimensions
        Mesh%Npoints=Npoints   ! Number of nodes
        Mesh%Npanels=Npanels   ! Number of panels
        Mesh%Nbodies=Nbodies   ! Number of bodies
        
        ! Allocate arrays
        ALLOCATE(Mesh%X(3,Mesh%Npoints),Mesh%N(3,Mesh%Npanels),Mesh%XM(3,Mesh%Npanels))
        ALLOCATE(Mesh%P(4,Mesh%Npanels),Mesh%cPanel(Mesh%Npanels),Mesh%A(Mesh%Npanels))
        ALLOCATE(Mesh%LastPanel(Mesh%Nbodies))
        ALLOCATE(Mesh%CG(3,Mesh%Nbodies))
        
        ! Initialize all arrays to zero
        Mesh%X(:,:)=0.
        Mesh%N(:,:)=0.
        Mesh%XM(:,:)=0.
        Mesh%P(:,:)=0 
        Mesh%cPanel(:)=0
        Mesh%A(:)=0.
        Mesh%LastPanel(:)=0
        Mesh%CG(:,:)=0.
        
        END SUBROUTINE CreateTMesh
!-----------------------------------------------------------------------
!   CopyTMesh - Copy mesh data from source to target
!-----------------------------------------------------------------------
        SUBROUTINE CopyTMesh(MeshTarget,MeshSource)
        IMPLICIT NONE
        INTEGER :: i,j
        TYPE(TMesh) :: MeshTarget,MeshSource      
        
        ! Create target mesh with same dimensions as source
        CALL CreateTMesh(MeshTarget,MeshSource%Npoints,MeshSource%Npanels,MeshSource%Nbodies)
        
        ! Copy symmetry flag
        MeshTarget%Isym=MeshSource%Isym
        
        ! Copy node coordinates
        DO j=1,MeshTarget%Npoints
            DO i=1,3
                MeshTarget%X(i,j)=MeshSource%X(i,j)
            END DO
        END DO
        
        ! Copy panel data
        DO j=1,MeshTarget%Npanels
            DO i=1,3
                MeshTarget%N(i,j)=MeshSource%N(i,j)
                MeshTarget%XM(i,j)=MeshSource%XM(i,j)
            END DO
            DO i=1,4
                MeshTarget%P(i,j)=MeshSource%P(i,j)
            END DO
            MeshTarget%cPanel(j)=MeshSource%cPanel(j)
            MeshTarget%A(j)=MeshSource%A(j)
        END DO
        
        ! Copy body-specific data
        DO j=1,MeshTarget%NBodies
            MeshTarget%LastPanel(j)=MeshSource%LastPanel(j)    
            DO i=1,3
                MeshTarget%CG(i,j)=MeshSource%CG(i,j)   
            END DO
        END DO
        
        END SUBROUTINE CopyTMesh
!-----------------------------------------------------------------------
!   ReadTMesh - Read mesh from input files and compute derived quantities
!   Reads: THhydro.inp (control file) and mesh1.dat (mesh geometry)
!   Computes: panel centers, normal vectors, and areas
!   Outputs: L12.dat, L10.dat, Mesh.tec (mesh visualization files)
!-----------------------------------------------------------------------
        SUBROUTINE ReadTMesh(Mesh,ID)

#ifdef GNUFORT
#define DIRECTORY FILE
#endif

#ifndef GNUFORT
        USE iflport
#endif
        USE MIdentification
        USE MathUtils
        IMPLICIT NONE
        TYPE(TMesh) :: Mesh
        TYPE(TID) :: ID
        REAL    :: Lad,Length
        INTEGER :: i,j,c,d
        INTEGER :: Npoints,Npanels,Nbodies,Npoints1,Npanels1
        CHARACTER*80 :: meshfile,line   ! Fixed-length string for file paths
        INTEGER :: lfile
        INTEGER :: M,N
        REAL,DIMENSION(3) :: U,V,W1,W2  ! Vectors for cross product calculation
        REAL :: A1,A2                   ! Areas of two triangles in quadrilateral
        ! calNorme now provided by MathUtils module
        REAL :: tX,tY                   ! Translation offsets (not used)
        LOGICAL :: ex                   ! Existence flag for directory check
!-----------------------------------------------------------------------------------------
!   Step 1: Read control file to determine mesh dimensions
!-----------------------------------------------------------------------------------------
        Npoints=0   ! Initialize node counter
        Npanels=0   ! Initialize panel counter
        OPEN(10,FILE=ID%ID(1:ID%lID)//'/THhydro.inp')   ! Open control file
        ! Skip first 6 header lines
        DO i=1,6
            READ(10,*)
        END DO
        READ(10,*) Nbodies   ! Line 7: number of bodies
        
        ! Read body specifications
        DO c=1,Nbodies
            READ(10,*)   ! Skip body name line
            READ(10,*)   ! Skip mesh file path line
            READ(10,*) M,N   ! Read nodes and panels for this body
            Npoints=Npoints+M   ! Accumulate total nodes
            Npanels=Npanels+N   ! Accumulate total panels
            READ(10,*) N   ! Number of radiation modes
            READ(10,*) N   ! Number of force integration modes
            READ(10,*) N   ! Number of extra lines
            DO i=1,N
                READ(10,*)   ! Skip extra lines
            END DO
        END DO
        CLOSE(10)    
        
        ! Create mesh structure with computed dimensions
        CALL CreateTMesh(Mesh,Npoints,Npanels,Nbodies)
!------------------------------------------------------------------------------------------
!       Read surfacic mesh
!		从Mesh1.dat读入网格信息，并进行相关计算，输入到Mesh结构体中
!------------------------------------------------------------------------------------------
        Npanels=0	! 单元数归零
        Npoints=0	! 节点数归零
        OPEN(10,FILE=ID%ID(1:ID%lID)//'/THhydro.inp')	! 打开THhydro.inp文件
!       以下跳过7行        
		READ(10,*)
        READ(10,*)
        READ(10,*)
        READ(10,*)
        READ(10,*)
        READ(10,*)
        READ(10,*) 
        DO c=1,Nbodies	! 1个浮体，以下只执行1遍
            READ(10,*) meshfile	! 读第8行
            tX=0.
            tY=0.
            READ(10,*) meshfile	! 读第9行，meshfile=mesh\mesh1.dat
            lfile=LNBLNK(meshfile)	! LNBLNK函数：返回字符串中最后一个非空格字符的位置，计算meshfile字符串的实际长度
            OPEN(11,FILE=meshfile(1:lfile))	! 打开mesh\mesh1.dat
            READ(11,*) M,N,Npoints1,Npanels1	! 读取mesh1.dat第一行4个数
            IF ((c.GT.1).AND.(N.NE.Mesh%Isym)) THEN	! 此处只有一个浮体，c不可能大于1，所以不走这个分支，走ELSE
                WRITE(*,*) ' Error: there is an inconsistency in the mesh files regarding the xOz symmetries'  
                STOP     
            ELSE
                Mesh%Isym=N	! N=0，没有对称性
            END IF          
            READ(10,*) M,N	! 读THhydro.inp第10行，M是节点数，N是单元数
            DO i=1,M
                READ(11,*) d,(Mesh%X(j,Npoints+i),j=1,3)	! 将mesh1.dat的节点3个坐标赋给Mesh%X
                Mesh%X(1,Npoints+i)=Mesh%X(1,Npoints+i)+tX	! tX=0跳过
                Mesh%X(2,Npoints+i)=Mesh%X(2,Npoints+i)+tX	! tX=0跳过
            END DO            
            READ(11,*)	! 读完mesh1.dat的所有节点坐标后，跳一行
            DO i=1,N
                READ(11,*) (Mesh%P(j,Npanels+i),j=1,4)	! 将mesh1.dat的构成单元的4个节点号赋给Mesh%P
                DO j=1,4
                    Mesh%P(j,Npanels+i)=Mesh%P(j,Npanels+i)+Npoints	! Npoints=0，跳过
                END DO
                Mesh%cPanel(Npanels+i)=c	! 单元属于的浮体号，此处c=1,1个浮体
            END DO 
            CLOSE(11)
            Npoints=Npoints+M	! 更新节点数Npoints
            Npanels=Npanels+N	! 更新单元数Npanels
            mesh%LastPanel(c)=Npanels	! 第c个浮体的最后一个单元号，这里c=1，就是第c个浮体的最后一个单元号，也就是单元数Npanels
            READ(10,*) N	! 读第11行，模态数
            READ(10,*) N	! 读第12行，力数
            READ(10,*) N	! 读第13行，其他信息的行数，这里为0，没有其他信息
            DO i=1,N		! 跳过其他信息，这里N为0，不执行
                READ(10,*)	
            END DO
        END DO
        CLOSE(10)
!       Perform additional calculations (normal vectors, areas, ...)
        DO i=1,Mesh%Npanels	! 遍历所有面元（四边形）
!           Surface of panel, centre and normal vector
!			计算第i个面元节点12和节点24两个矢量U和V
            DO j=1,3
                U(j)=Mesh%X(j,Mesh%P(2,i))-Mesh%X(j,Mesh%P(1,i))
                V(j)=Mesh%X(j,Mesh%P(4,i))-Mesh%X(j,Mesh%P(2,i))
            END DO
            CALL CrossProduct(U,V,W1)	! 计算U和V的叉积，得到W1
            A1=0.5*calNorme(W1)	! calNorme为模，W1的模*0.5即为第一个三角形的面积
!			计算第i个面元节点34和节点32两个矢量U和V
            DO j=1,3
                U(j)=Mesh%X(j,Mesh%P(4,i))-Mesh%X(j,Mesh%P(3,i))
                V(j)=Mesh%X(j,Mesh%P(2,i))-Mesh%X(j,Mesh%P(3,i))
            END DO
            CALL CrossProduct(U,V,W2)	! 计算U和V的叉积，得到W2
            A2=0.5*calNorme(W2)	! 同样的步骤得到第二个三角形的面积
            Mesh%A(i)=A1+A2	! 四边形的总面积由两个三角形面积加和得到
            IF (Mesh%A(i).LT.1.0E-07) THEN	! 检查网格面积过小
                WRITE(*,'(A,I6,A,E14.7)') 'Error: surface of panel ',i,' is too small (',Mesh%A(i),')'
                STOP
            END IF 
!           计算面元中心（加权平均）XM=(A1*Centroid1+A2*Centroid2)/(A1+A2)
            DO j=1,3
                Mesh%XM(j,i)=1./3*(Mesh%X(j,Mesh%P(1,i))+Mesh%X(j,Mesh%P(2,i))+Mesh%X(j,Mesh%P(4,i)))*A1/Mesh%A(i)+1./3*(Mesh%X(j,Mesh%P(2,i))+Mesh%X(j,Mesh%P(3,i))+Mesh%X(j,Mesh%P(4,i)))*A2/Mesh%A(i)
            END DO
!           W1和W2是两个三角形的面积向量（大小=面积，方向=法向），U=W1+W2是四边形的面积向量，单位化后得到单位法向量
            U=W1+W2
            DO j=1,3
                Mesh%N(j,i)=U(j)/calNorme(U)
            END DO
        END DO
!---------------------------------------------------------------------------------
!       Export mesh
!		将Mesh结构体中的各分量网格信息输出到L12.dat，L10.dat，Mesh.tec
!---------------------------------------------------------------------------------
!       这句代码是检查指定路径下的/mesh子目录是否存在，并将结果存储在逻辑变量ex中
		INQUIRE (DIRECTORY=ID%ID(1:ID%lID)//'/mesh', EXIST=ex) 
        IF (.NOT.ex) M=SYSTEM('mkdir '//ID%ID(1:ID%lID)//'/mesh')	! 如果/mesh文件夹不存在，则创建一个
        OPEN(10,FILE=ID%ID(1:ID%lID)//'/mesh/L12.dat')	! 在/mesh文件夹中创建L12.dat文件
        WRITE(10,'(I3,X,I3)') 2,Mesh%Isym	! 输出镜像标识，这里没有对称镜像
        DO i=1,Mesh%Npoints	! 输出节点坐标
            WRITE(10,'(I6,3(X,E14.7))') i,(Mesh%X(j,i),j=1,3)    
        END DO
        WRITE(10,'(I6,3(X,E14.7))') 0,0.,0.,0.
        DO i=1,Mesh%Npanels	! 输出单元的节点编号
            WRITE(10,'(4(X,I6))') (Mesh%P(j,i),j=1,4) 
        END DO
        WRITE(10,'(4(X,I6))') 0,0,0,0
        CLOSE(10)
        OPEN(10,FILE=ID%ID(1:ID%lID)//'/mesh/L10.dat')	! 在/mesh文件夹中创建L10.dat
        WRITE(10,*) 
        WRITE(10,'(4(X,I6))') Mesh%Isym,Mesh%Npoints,Mesh%Npanels,Mesh%Nbodies	! 输出镜像标识，节点数，单元数，浮体数
        DO i=1,Mesh%Npanels	! 输出所属浮体cPanel，单元中点坐标XM，单元单位法向量N，单元面积A
            WRITE(10,'(I5,7(X,E14.7))') Mesh%cPanel(i),(Mesh%XM(j,i),j=1,3),(Mesh%N(j,i),j=1,3),Mesh%A(i)
        END DO
        WRITE(10,*) 0
        CLOSE(10)
        OPEN(10,file=ID%ID(1:ID%lID)//'/mesh/Mesh.tec')	! 在/mesh文件夹中打开Mesh.tec
        WRITE(10,'(A)') 'VARIABLES="X" "Y" "Z" "NX" "NY" "NZ" "A"'
	    WRITE(10,*) 'ZONE N=',Mesh%Npoints,', E=',Mesh%Npanels,' , F=FEPOINT,ET=QUADRILATERAL'
	    DO i=1,Mesh%Npoints	! 输出节点坐标，前三个为XYZ,后四个都为0
		    WRITE(10,'(7(2X,E14.7))') (Mesh%X(j,i),j=1,3),0.0,0.0,0.0,0.
	    END DO
	    DO i=1,Mesh%Npanels	! 输出单元的节点编号
		    WRITE(10,'(I6,3(2X,I6))') (Mesh%P(j,i),j=1,4) 
	    END DO
	    WRITE(10,*) 'ZONE t="normales", F=POINT, I=',Mesh%Npanels
	    DO i=1,Mesh%Npanels	! 输出单元中点坐标XM，单元单位法向量N，单元面积A
		    WRITE(10,'(7(2X,E14.7))') (Mesh%XM(j,i),j=1,3),(Mesh%N(j,i),j=1,3),Mesh%A(i) 
	    END DO
	    CLOSE(10)
	    INQUIRE (DIRECTORY=ID%ID(1:ID%lID)//'/results', EXIST=ex)
	    IF (.NOT.ex) M=SYSTEM('mkdir '//ID%ID(1:ID%lID)//'/results')	! 如果没有results文件夹，就创建一个	    
        END SUBROUTINE ReadTMesh
!       --- 
        SUBROUTINE DeleteTMesh(Mesh)
        IMPLICIT NONE
        TYPE(TMesh) :: Mesh
        DEALLOCATE(Mesh%X,Mesh%N,Mesh%P,Mesh%XM,Mesh%A,Mesh%cPanel,Mesh%LastPanel,Mesh%CG)
        END SUBROUTINE DeleteTMesh  
!       ---
    END MODULE PreMMesh
!   NOTE: CrossProduct and calNorme are now provided by MathUtils (Common/MathUtils.f90)