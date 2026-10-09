

MODULE NemohRun
USE MFloatingBody
USE MPanel
USE PREMAIN
USE SOLMAIN
USE POSTMAIN
USE MPMesh
CONTAINS
    SUBROUTINE WriteNemFiles(infile, rho, g, h, bodytype, floatBody, outpath)
    IMPLICIT NONE
    INTEGER :: nbod, n
    TYPE(TFloatingBody) :: FloatBody
    REAL :: rho, g, h
    character(len=100) :: bodytype, namee, geofile, outpath, infile
    nbod=1
    namee='body1'
    ! write ID file
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/ID.dat')
    WRITE(10,*) '7'
    WRITE(10,*) 'bem_run'
    CLOSE(10)
    ! write input file
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/input.txt')
    WRITE(10,*)
    WRITE(10,*) '0'
    WRITE(10,*)
    CLOSE(10)
    ! write mesh file
    IF (bodytype.EQ.'floatingbox') THEN
        CALL writeMeshFile(floatBody, 1, namee, geofile, outpath)
    END IF
    ! write Mesh.cal
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/Mesh.cal')
    WRITE(10,*) TRIM(adjustL(geofile))
    WRITE(10,*) 0
    WRITE(10,*) 0., 0.
    WRITE(10,*) floatBody%cg(1), floatBody%cg(2), floatBody%cg(3)
    WRITE(10,*) floatBody%geo%pnum
    WRITE(10,*) 2
    WRITE(10,*) 0.
    WRITE(10,*) 1.
    WRITE(10,*) rho
    WRITE(10,*) g
    CLOSE(10)
    ! write calc files
    CALL writeCalcFile(infile, floatBody, namee, geofile, outpath)
    ! write M file
    CALL writeMFile(floatBody)
    END SUBROUTINE

    SUBROUTINE writeMFile(floatBody)
    IMPLICIT NONE
    TYPE(TFloatingBody) :: FloatBody
    INTEGER :: i,j,ii,jj
    OPEN(10,FILE='bem_run/Mesh/M.dat')
    ii = size(FloatBody%m,dim=1)
    jj = size(FloatBody%m,dim=2)
    DO i=1,ii
        write(10,'(<jj>E16.7)') FloatBody%m(i,:)
    END DO
    CLOSE(10)
    END SUBROUTINE
    
    SUBROUTINE writeMeshFile(floatBod, forMesh, namee, geofile, outpath)
    IMPLICIT NONE
    TYPE(TFloatingBody) :: FloatBod
    character(len=100) :: geofile, namee 
    character(len=100) :: outpath
    INTEGER :: forMesh, pnum, m, nn, nstart, inode, n
    REAL,DIMENSION(:,:),ALLOCATABLE :: nodes
    INTEGER,DIMENSION(:,:),ALLOCATABLE :: pans
    TYPE(TGeo) :: geo
    TYPE(TPanel) :: pan
    REAL :: verts(4,3)
    
    geo = floatBod%geo
    CALL TranslateGeo(geo, FloatBod%positionn)  ! transfer from local coordinate to global coordinate
    pnum = geo%pnum
    ALLOCATE(nodes(pnum*4, 3))
    ALLOCATE(pans(pnum, 4))
    m=0
    DO nn=1,pnum
        pan=geo%panels(nn)
        m=m+1
        verts=pan%vertices
        nstart=(m-1)*4
        DO n=1,4
            inode=nstart+n
            nodes(inode,:)=verts(n,:)
            pans(m,n)=inode
        END DO
    END DO
    IF (forMesh.eq.1) THEN
        geofile=TRIM(adjustL(namee))//'_mesh.dat'
    ELSE
        geofile=TRIM(adjustL(namee))//'.dat'
    END IF
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/Mesh/'//TRIM(adjustL(geofile)))
    IF (forMesh.eq.1) THEN
        WRITE(10,*) pnum*4
        WRITE(10,*) pnum
    ELSE
        WRITE(10,*) 2, 0
    END IF
    DO n=1,pnum*4
        IF (forMesh.eq.1) THEN
            WRITE(10,*) nodes(n,:)
        ELSE
            WRITE(10,*) n, nodes(n,:)
        END IF
    END DO
    IF (forMesh.ne.1) THEN
        WRITE(10,*) 0, 0.0, 0.0, 0.0
    END IF
    DO n=1,pnum
        WRITE(10,*) pans(n,:)
    END DO
    CLOSE(10)
    END SUBROUTINE

    SUBROUTINE writeCalcFile(infile, floatBody, namee, geofile, outpath)
    IMPLICIT NONE
    character(len=100) :: geofile, namee, outpath, infile, bodytype
    INTEGER :: nbod, wcnt, iwcnt, Betacnt, iBetacnt, useCylSurf, nth, nz, nB
    REAL,DIMENSION(:),ALLOCATABLE :: iws, ibetas
    TYPE(TFloatingBody) :: floatBody
    REAL :: rho, g, h, PI, wlim1, wlim2, Betalim1, Betalim2, rk
    
    PI=4.D0*DATAN(1.D0)
    
    OPEN(20,FILE=infile)
    READ(20,*)
    READ(20,*)
    READ(20,*) rho, g, h
    READ(20,*) bodytype
    READ(20,*)
    READ(20,*) wcnt, wlim1, wlim2               
    READ(20,*) iwcnt
    ALLOCATE(iws(iwcnt))
    READ(20,*) iws
    READ(20,*) Betacnt, Betalim1, Betalim2
    READ(20,*) iBetacnt
    ALLOCATE(ibetas(iBetacnt))
    READ(20,*) ibetas
    READ(20,*) nB
    READ(20,*) useCylSurf, rk, nth, nz
    CLOSE(20)

    nbod=1
    IF (bodytype.EQ.'floatingbox') THEN
        CALL writeMeshFile(floatBody, 0, namee, geofile, outpath)
    END IF
    OPEN(10,FILE=TRIM(adjustL(outpath))//'/bem_run/Nemoh.cal')
    WRITE(10,'(a)') '--- Environment -------------------------------------------------------'
    WRITE(10,'(f,a)') rho, '      ! RHO               ! KG/M**3'
    WRITE(10,'(f,a)') g,   '      ! G                 ! M/S**2'
    WRITE(10,'(f,a)') h,   '      ! DEPTH             ! M'
    WRITE(10,'(a)') '0.     0.   ! XEFF YEFF         ! M'
    WRITE(10,'(a)') '--- Description of floating bodies ----------------'
    WRITE(10,'(i,a)') nbod, '      ! Number of bodies'
    WRITE(10,'(a)') '--- Body 1 ------'
    WRITE(10,'(a)') TRIM(adjustL(outpath))//'\bem_run\Mesh\'//TRIM(adjustL(geofile))//'    ! Name of mesh file'
    WRITE(10,'(2i,a)') floatBody%geo%ptnum, floatBody%geo%pnum, '    ! Number of points and number of panels'
    WRITE(10,'(a)') '6    ! Number of degrees of freedom'
    WRITE(10,'(a,3f,a)') '1 1. 0. 0. ', floatBody%positionn+floatBody%cg, '    ! Surge'
    WRITE(10,'(a,3f,a)') '1 0. 1. 0. ', floatBody%positionn+floatBody%cg, '    ! Sway'
    WRITE(10,'(a,3f,a)') '1 0. 0. 1. ', floatBody%positionn+floatBody%cg, '    ! Heave'
    WRITE(10,'(a,3f,a)') '2 1. 0. 0. ', floatBody%positionn+floatBody%cg, '    ! Roll'
    WRITE(10,'(a,3f,a)') '2 0. 1. 0. ', floatBody%positionn+floatBody%cg, '    ! Pitch'
    WRITE(10,'(a,3f,a)') '2 0. 0. 1. ', floatBody%positionn+floatBody%cg, '    ! Yaw'
    WRITE(10,'(a)') '6     ! Number of resulting generalised forces'
    WRITE(10,'(a,3f,a)') '1 1. 0. 0. ', floatBody%positionn+floatBody%cg, '    ! Fx'
    WRITE(10,'(a,3f,a)') '1 0. 1. 0. ', floatBody%positionn+floatBody%cg, '    ! Fy'
    WRITE(10,'(a,3f,a)') '1 0. 0. 1. ', floatBody%positionn+floatBody%cg, '    ! Fz'
    WRITE(10,'(a,3f,a)') '2 1. 0. 0. ', floatBody%positionn+floatBody%cg, '    ! Mx'
    WRITE(10,'(a,3f,a)') '2 0. 1. 0. ', floatBody%positionn+floatBody%cg, '    ! My'
    WRITE(10,'(a,3f,a)') '2 0. 0. 1. ', floatBody%positionn+floatBody%cg, '    ! Mz'
    WRITE(10,'(a)') '0   ! Number of lines of additional information'
    WRITE(10,'(a)') '--- Load cases to be solved ---------------------'
    WRITE(10,'(2i,a)') wcnt, iwcnt, '    ! Number of wave frequencies, minmax and individual (rad/s)'
    WRITE(10,'(<2+iwcnt>f)') wlim1, wlim2, iws
    WRITE(10,'(2i,a)') nB, 0, '    ! Number of wave directions, minmax and individual (degrees)'
    WRITE(10,'(2f)') 0, 360.*(1.-1./nB)
    WRITE(10,'(a)') '--- Post processing ----------------------'
    WRITE(10,'(a)') '1  0.1     10.     ! IRF   ! IRF calculation (0 for no calc), time step and duration\n'
    WRITE(10,'(a)') '0                  ! Show pressure'
    WRITE(10,'(a)') '0	0.	180.        ! Kochin function   ! Number of directions of calculation (0 for no calc), Min and Max (degrees)'
    WRITE(10,'(a)') '0 0 0 0    ! Free surface elevation  ! Number of points in x direction (0 for no calc) and y direction and dimensions of domain in x and y direction'
    WRITE(10,'(f,2i,a)') rk*floatBody%rcir, nth, nz, '      ! Cylindrical surface     ! Radius (0 for no calc), Number of points in theta direction, Number of points in z direction'
    WRITE(10,'(a)') '--- End of file ---------------------------------------------------'
    CLOSE(10)
    
    END SUBROUTINE

    SUBROUTINE BEMRun(exepath, runpath)
    !use DFLIB
    IMPLICIT NONE
    character(len=100) :: exepath, runpath
    !LOGICAL(4) res
    !res = SYSTEMQQ(TRIM(adjustL(exepath))//'preProcessor.exe')
    !res = SYSTEMQQ(TRIM(adjustL(exepath))//'Solver.exe')
    !res = SYSTEMQQ(TRIM(adjustL(exepath))//'postProcessor.exe')
    !	PMesh
	WRITE(*,*) ''
	WRITE(*,*) ' ---------- Mesh ----------'
	WRITE(*,*) ''
    CALL PMesh()
    !	Preprocessor
	WRITE(*,*) ''
	WRITE(*,*) ' ---------- Pre-Process ----------'
	WRITE(*,*) ''
    CALL preProcessor()
    !	Solve BVP problem
	WRITE(*,*) ''
	WRITE(*,*) ' ---------- Solve-Process ----------'
	WRITE(*,*) ''
    CALL Solver()
    !	Postprocessor
	WRITE(*,*) ''
	WRITE(*,*) ' ---------- Post-Process ----------'
	WRITE(*,*) ''
    CALL postProcessor()
    END SUBROUTINE
    
END MODULE
    
    
    
    
    
    
    
    
    