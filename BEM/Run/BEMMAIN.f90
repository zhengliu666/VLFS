!--------------------------------------------------------------------------------------
!
!   THhydro V1.0 - preProcessor
!
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
!
MODULE BEMMAIN

  IMPLICIT NONE
 
  CONTAINS
!---------------------------------------------------------------------------!
    SUBROUTINE bem_main(run_status)!
    USE MFloatingBody
    USE NemohRun    
    USE MHydroBody
    USE MInteraction
!
    TYPE(TFloatingBody) :: FloatingBody 
    character(len=100) :: infile, conn_file, cent_file
    character(len=100) :: outpath, exepath, runpath
    character(len=100) :: bodytype
    REAL :: rho, g, h, length, beam, height, draft
    INTEGER :: Nx, Ny, Nz, run_status
    INTEGER,DIMENSION(:),ALLOCATABLE :: DTML, FTML
    COMPLEX,DIMENSION(:,:,:),ALLOCATABLE :: AR, DTM, FTM, motions
    
    infile='floatingbody.txt'
    conn_file='connection/connection.dat'
    cent_file='connection/centroid.dat'
    IF ((run_status .eq. 0) .or. (run_status .eq. 1)) THEN
        WRITE(*,*) ''
	    WRITE(*,*) ' ---------- single body bem '
	    WRITE(*,*) ''
        OPEN(10,FILE=infile)
        READ(10,*) exepath
        READ(10,*) outpath
        READ(10,*) rho, g, h
        READ(10,*) bodytype        
        IF (bodytype.EQ.'floatingbox') THEN
            READ(10,*) length, beam, height, draft, Nx, Ny, Nz
            CALL MakeTFloatingBox(FloatingBody, rho, length, beam, height, draft, Nx, Ny, Nz)
        END IF
        CLOSE(10)
        CALL WriteNemFiles(infile, rho, g, h, bodytype, floatingBody, outpath)
        CALL BEMRun(exepath, outpath)
    END IF
    IF ((run_status .eq. 0) .or. (run_status .eq. 2)) THEN
        WRITE(*,*) ''
	    WRITE(*,*) ' ---------- hydrobody calc '
	    WRITE(*,*) ''
        CALL HydroCalc(infile, 5, 1, DTM, DTML, FTM, FTML, AR)
    END IF
    IF ((run_status .eq. 0) .or. (run_status .eq. 3)) THEN
        WRITE(*,*) ''
	    WRITE(*,*) ' ---------- multi-body interaction calc '
	    WRITE(*,*) ''
        CALL InterCalc(infile, conn_file, cent_file, motions)
    END IF
    
    END SUBROUTINE
    
END MODULE
    
