!--------------------------------------------------------------------------------------
!
!   THhydro V1.0 - Main
!
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
!
    PROGRAM Main
!
    USE BEMMAIN
    USE FEMMAIN
    IMPLICIT NONE
    
    INTEGER :: run_status
    
!   read status file
    OPEN(10,FILE='run.status')
    READ(10,*) run_status
    CLOSE(10)
    
!   run    
    IF ((run_status .eq. 0) .or. (run_status .le. 3)) THEN
        !	BEM run for interaction problem
	    WRITE(*,*) ''
	    WRITE(*,*) ' ---------- BEM-RUN ----------'
	    WRITE(*,*) ''
        CALL bem_main(run_status)
    END IF
    IF ((run_status .eq. 0) .or. (run_status .eq. 4)) THEN
        !	FEM run for multibody problem
	    WRITE(*,*) ''
	    WRITE(*,*) ' ---------- FEM-RUN ----------'
	    WRITE(*,*) ''
        CALL fem_main()
    END IF
    IF ((run_status .eq. 0) .or. (run_status .eq. 5)) THEN
        !	Postprocessor
	    WRITE(*,*) ''
	    WRITE(*,*) ' ---------- Post-Process ----------'
	    WRITE(*,*) ''
        !CALL postProcessor()
    END IF
!
    END PROGRAM Main
