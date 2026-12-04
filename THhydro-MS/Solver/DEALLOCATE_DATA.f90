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
!   - G. Delhommeau
!   - J. Singh  
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Solver/Core/DEALLOCATE_DATA.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
! 
!
!--------------------------------------------------------------------------------------
    SUBROUTINE DEALLOCATE_DATA

      USE COM_VAR

      ! X, Y, Z, M1-M4 are POINTERs to Mesh data — nullify, don't deallocate
      NULLIFY(X, Y, Z, M1, M2, M3, M4)
      DEALLOCATE(XG, YG, ZG, AIRE)
      DEALLOCATE(XN, YN, ZN, DIST, TDIS)
      ! NOTE: ZPB, ZPS, ZIGB, ZIGS, ZIJ are deallocated by TBEMSolver%Free (BEMTypes.f90)

    END SUBROUTINE