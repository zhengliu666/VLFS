

MODULE MFloatingBody
use MPanel
! Definition of TYPE TFloatingBody
TYPE TFloatingBody
    REAL :: rho
    REAL :: g
    REAL :: positionn(3)    ! position of body origin in global coordinates
    REAL :: m(6,6)
    REAL :: cg(3)       ! Center of gravity in body cordinates
    REAL :: rcir
    TYPE(TGeo) :: geo
END TYPE TFloatingBody

TYPE TFloatingBox
    REAL :: length
    REAL :: beam
    REAL :: height
    REAL :: draft
    INTEGER :: Nx, Ny, Nz
END TYPE TFloatingBox


CONTAINS
!   Read Environment data from file 
    SUBROUTINE MakeTFloatingBox(FloatingBody, rho, length, beam, height, draft, Nx, Ny, Nz)
    IMPLICIT NONE  
    TYPE(TFloatingBody) :: FloatingBody
    TYPE(TFloatingBox) :: FloatingBox
    REAL :: rho, length, beam, height, draft
    REAL :: m(6,6)
    REAL :: positionn(3)
    INTEGER :: Nx, Ny, Nz, i
    FloatingBody%rho=rho
    FloatingBody%cg=(/ 0.,0.,height/2.-draft /)
    FloatingBody%rcir=sqrt(length/2.*length/2.+beam/2.*beam/2.)
    FloatingBox%length=length
    FloatingBox%beam=beam
    FloatingBox%height=height
    FloatingBox%draft=draft
    FloatingBox%Nx=Nx
    FloatingBox%Ny=Ny
    FloatingBox%Nz=Nz
    CALL MassMatrix(m, rho, length, beam, height, draft)
    OPEN(10,FILE='bem_run/Mesh/M.dat')
    DO i=1,6
        WRITE(10,*) m(i,:)
    END DO
    CLOSE(10)
    FloatingBody%m=m
    positionn(:)=0.
    FloatingBody%positionn=positionn
    CALL MakePanel_box(FloatingBody, FloatingBox)
    END SUBROUTINE
    
    SUBROUTINE MassMatrix(M, rho, length, beam, height, draft)
    IMPLICIT NONE
    REAL :: rho, length, beam, height, draft, mm, Vsub, Ixx, Iyy, Izz
    REAL :: M(6,6), verts(4,3)
    Vsub = length*beam*draft
    mm = rho*Vsub
    Ixx = 1./12.*mm*(beam*beam + height*height)
    Iyy = 1./12.*mm*(length*length + height*height)
    Izz = 1./12.*mm*(length*length + beam*beam)
    M(:,:)=0.
    M(1,1) = mm
    M(2,2) = mm
    M(3,3) = mm
    M(4,4) = Ixx
    M(5,5) = Iyy
    M(6,6) = Izz
    END SUBROUTINE
    
    SUBROUTINE MakePanel_box(FloatingBody, FloatingBox)
    IMPLICIT NONE
    TYPE(TFloatingBox) :: FloatingBox
    TYPE(TFloatingBody) :: FloatingBody
    TYPE(TPanel) :: panel
    TYPE(TGeo) :: geo
    TYPE(TPanel),DIMENSION(:),ALLOCATABLE :: pans
    REAL :: dx, dy, dz, verts(4,3)
    REAL,DIMENSION(:),ALLOCATABLE :: x, y, z
    INTEGER :: n, m, np, Nx, Ny, Nz
    
    Nx=FloatingBox%Nx
    Ny=FloatingBox%Ny
    Nz=FloatingBox%Nz
    dx = FloatingBox%length/Nx
    ALLOCATE(x(Nx+1))
    !x=(/ -FloatingBox%length/2:FloatingBox%length/2:dx /)
    DO n=1,Nx+1
        x(n)=-FloatingBox%length/2+dx*(n-1)
    END DO
    dy = FloatingBox%beam/Ny
    ALLOCATE(y(Ny+1))
    !y=(/ -FloatingBox%width/2:FloatingBox%width/2:dy /)
    DO n=1,Ny+1
        y(n)=-FloatingBox%beam/2+dy*(n-1)
    END DO
    dz = FloatingBox%draft/Nz
    ALLOCATE(z(Nz+1))
    !z=(/0:-draft:-dz/)
    DO n=1,Nz+1
        z(n)=-dz*(n-1)
    END DO
    ALLOCATE(pans(2*Ny*Nz + 2*Nx*Nz + Ny*Nx))
    
    np = 0
    
    ! front
    DO n=1,Nz
        DO m=1,Ny
            verts = 0.
            verts(1,:) = (/x(Nx+1), y(m+1), z(n)/)    ! top right
            verts(2,:) = (/x(Nx+1), y(m), z(n)/)        ! top left
            verts(3,:) = (/x(Nx+1), y(m), z(n+1)/)       ! bottom left
            verts(4,:) = (/x(Nx+1), y(m+1), z(n+1)/)     ! bottom right

            np = np + 1
            CALL MakePanel(pans(np),verts)
        END DO
    END DO

    ! right - going from +x to -x
    DO n=1,Nz
        DO m=Nx,1,-1
            verts = 0.
            verts(1,:) = (/x(m), y(Ny+1), z(n)/)      ! top right
            verts(2,:) = (/x(m+1), y(Ny+1), z(n)/)    ! top left
            verts(3,:) = (/x(m+1), y(Ny+1), z(n+1)/)  ! bottom left
            verts(4,:) = (/x(m), y(Ny+1), z(n+1)/)    ! bottom right

            np = np + 1
            CALL MakePanel(pans(np),verts)
        END DO
    END DO

    ! back - going from +y to -y
    DO n=1,Nz
        DO m=Ny,1,-1
            verts = 0.
            verts(1,:) = (/x(1), y(m), z(n)/)       ! top right
            verts(2,:) = (/x(1), y(m+1), z(n)/)     ! top left
            verts(3,:) = (/x(1), y(m+1), z(n+1)/)   ! bottom left
            verts(4,:) = (/x(1), y(m), z(n+1)/)     ! bottom right

            np = np + 1
            CALL MakePanel(pans(np),verts)
        END DO
    END DO

    ! left
    DO n=1,Nz
        DO m=1,Nx
            verts = 0.
            verts(1,:) = (/x(m+1), y(1), z(n)/)     ! top right
            verts(2,:) = (/x(m), y(1), z(n)/)       ! top left
            verts(3,:) = (/x(m), y(1), z(n+1)/)     ! bottom left
            verts(4,:) = (/x(m+1), y(1), z(n+1)/)   ! bottom right

            np = np + 1
            CALL MakePanel(pans(np),verts)
        END DO
    END DO

    ! bottom - looking up
    DO n=Nx,1,-1
        DO m=1,Ny
            verts = 0.
            verts(1,:) = (/x(n+1), y(m+1), z(Nz+1)/)   ! top right
            verts(2,:) = (/x(n+1), y(m), z(Nz+1)/)     ! top left
            verts(3,:) = (/x(n), y(m), z(Nz+1)/)       ! bottom left
            verts(4,:) = (/x(n), y(m+1), z(Nz+1)/)     ! bottom right

            np = np + 1
            CALL MakePanel(pans(np),verts)
        END DO
    END DO
    
    ! top - looking up
    !DO n=Nx,1,-1
    !    DO m=1,Ny
    !        verts = 0.
    !        verts(1,:) = (/x(n+1), y(m+1), 0/)  ! top right
    !        verts(2,:) = (/x(n), y(m+1), 0/)    ! bottom right
    !        verts(3,:) = (/x(n), y(m), 0/)      ! bottom left
    !        verts(4,:) = (/x(n+1), y(m), 0/)    ! top left

    !        np = np + 1
    !        CALL MakePanel(pans(np),verts)
    !    END DO
    !END DO

    CALL MakeGeo(geo, pans, np)
    FloatingBody%geo=geo
    
    END SUBROUTINE

END MODULE MFloatingBody
    
    
