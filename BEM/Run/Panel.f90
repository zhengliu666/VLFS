

MODULE MPanel
! Definition of TYPE TPanel
TYPE TPanel
    REAL :: vertices(4,3)
END TYPE TPanel

TYPE TGeo
    TYPE(TPanel),DIMENSION(:),ALLOCATABLE :: panels
    INTEGER :: pnum, ptnum
END TYPE TGeo

CONTAINS
    SUBROUTINE MakePanel(Panel, verts)
    IMPLICIT NONE  
    TYPE(TPanel) :: Panel
    REAL :: verts(4,3)
    Panel%vertices=verts
    END SUBROUTINE
    
    SUBROUTINE MakeGeo(Geo, pans, pnum)
    IMPLICIT NONE
    TYPE(TGeo) :: Geo
    TYPE(TPanel),DIMENSION(:),ALLOCATABLE :: pans
    INTEGER :: pnum, ptnum
    Geo%pnum=pnum
    Geo%ptnum=pnum*4
    ALLOCATE(Geo%panels(pnum))
    Geo%panels=pans
    END SUBROUTINE
    
    SUBROUTINE TranslatePanel(Panel, vector)
    IMPLICIT NONE  
    TYPE(TPanel) :: Panel
    REAL :: vector(3)
    INTEGER :: i
    DO i=1,3
        Panel%vertices(:,i) = Panel%vertices(:,i)+vector(i)
    END DO
    END SUBROUTINE
    
    SUBROUTINE TranslateGeo(geo, vector)
    IMPLICIT NONE
    TYPE(TGeo) :: geo
    INTEGER :: i
    REAL :: vector(3)
    DO i=1,geo%pnum
        CALL TranslatePanel(geo%panels(i), vector)
    END DO
    END SUBROUTINE
    
END MODULE
    
