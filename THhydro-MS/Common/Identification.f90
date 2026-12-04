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
! Upstream file(s): Common/Identification.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
! 
!
!--------------------------------------------------------------------------------------
MODULE MIdentification
! Definition of TYPE TID
TYPE TID
    CHARACTER*80 :: ID
    INTEGER :: lID
END TYPE TID
!
CONTAINS
!   Read ID data from file
    SUBROUTINE ReadTID(ID,file)
    IMPLICIT NONE
    CHARACTER*(*) :: file
    TYPE(TID) :: ID
    OPEN(10,FILE=file)
    READ(10,*) ID%lID     !是这个名称字符串的长度，也从 ID.dat 文件中读取
    READ(10,*) ID%ID       !是这个名称字符串，也从 ID.dat 文件中读取
    CLOSE(10)  
    END SUBROUTINE
!    
END MODULE MIdentification

