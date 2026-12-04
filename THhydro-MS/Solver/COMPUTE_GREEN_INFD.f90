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
!   - P. Guével
!   - J.C. Daubisse
!   - J. Singh  
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Solver/Core/COMPUTE_GREEN_INFD.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
!  
!
!--------------------------------------------------------------------------------------
!
MODULE COMPUTE_GREEN_INFD

  USE COM_VAR
  USE ELEMENTARY_FNS
  USE MathUtils
  USE COMPUTE_GREEN_FD, ONLY: CINT_FD

  IMPLICIT NONE

  CONTAINS   
!-------------------------------------------------------------------------------!
!  VAVINFD is now a thin wrapper around VAVFD (identical except DH=0 for inf depth)
      SUBROUTINE VAVINFD(KKK,XGI,YGI,ZGI,ISP,IFP)
        USE COMPUTE_GREEN_FD, ONLY: VAVFD
        INTEGER, INTENT(IN) :: KKK, ISP, IFP
        REAL,    INTENT(IN) :: XGI, YGI, ZGI
        CALL VAVFD(KKK, XGI, YGI, ZGI, ISP, IFP, IsInfiniteDepth=.TRUE.)
      END SUBROUTINE VAVINFD
!--------------------------------------------------------------------------!

    SUBROUTINE VNSINFD(KKK,ISP,IFP,XGI,YGI,ZGI)  

      INTEGER:: ISP,IFP
      INTEGER:: I,J,L,JJ,KK(5),NJJ,IJUMP,BX,KI,KJ,IT,KKK,IMXX
      REAL:: XGI,YGI,ZGI                                                    
      REAL:: FS1(NFA,2),FS2(NFA,2)                        
      REAL:: VSX1(NFA,2),VSY1(NFA,2),VSZ1(NFA,2)                                
      REAL:: VSX2(NFA,2),VSY2(NFA,2),VSZ2(NFA,2)                                        
      REAL:: PI4,PI,DPI,QPI,DPI2
      REAL:: WH,WR,AK0
      REAL:: EPS,ADPI,ADPI2,AKAIR,AKDPI,AKDPI2,AKP4
      REAL:: AKR,AKZ,DD,PSURR,QJJJ,RRR,ZZZ,YMJJJ,ZMIII,CVX,CVY,VR1,VR2
      REAL:: CSK,DSK,EPZ,F1,F2,F3,CT,ST,TETA
      REAL:: PD1X,PD2X,PD1Z,PD2Z,SIK,SQ,VZ1,VZ2,XL1,XL2,XL3,ZL1,ZL2,ZL3                   
      COMPLEX*8 ZIJ(5),CEX(5),GZ(5)
      COMPLEX*8 ZI,C1,C2,ASD,BSD,CSD,ZA,ZB,ZVS

      PI4=ATAN(1.)
      PI=4.*PI4                                                             
      DPI=2.*PI                                                                 
      QPI=4.*PI
      ZI=(0.,1.)
      DPI2=2.*PI**2                                                             
      EPS=0.0001
                                                             
      IF(KKK.EQ.1)IMXX=IMX
      IF(KKK.EQ.2)IMXX=IXX
      WH=DPI/T  
      WR=WH                                           
      IF(ABS(WR).LT.1.E-4)THEN
       WRITE(*,*)'ABS(WR)  = ',ABS(WR),' < 1.E-4'
       STOP
      ENDIF

      AK0=WR**2/G
      NJJ=NSYMY+1                                     
      IJUMP=0                                                           

      I=ISP  !source point
      J=IFP  !field point
                                               
      IF(I.LE.IMX)THEN !1B  
        ZMIII=ZGI
	    IF(ZGI.GT.ZER)ZMIII=ZER
      ENDIF!1F

 	DO 22 JJ=1,NJJ                                                            
 	 BX=(-1)**(JJ+1)                                                           
 	    IF(ZGI.LT.ZER.AND.ZG(J).LT.ZER)THEN !2B
	      YMJJJ=YG(J)*BX                                                           
	      QJJJ=YN(J)*BX                                                              
	      RRR=SQRT((XGI-XG(J))**2+(YGI-YMJJJ)**2)
	      AKR=AK0*RRR               
	      ZZZ=ZMIII+ZG(J)
	      AKZ=AK0*ZZZ
	      DD=SQRT(RRR**2+ZZZ**2)
	      IF(DD.GT.EPS)THEN
            PSURR=PI/(AK0*DD)**3
	      ELSE
		    PSURR=0.
	      ENDIF
	      IF(AKZ.GT.-1.5E-6)THEN !3B
		    IF(IJUMP.NE.1)THEN
		        WRITE(*,*)'AKZ < -1.5 E-6'
		        IJUMP=1
		    ENDIF
	      ELSE !3E
		    IF(AKZ.GT.-16.)THEN !4B
		        IF(AKR.LT.99.7)THEN !5B
		            IF(AKZ.LT.-1.E-2)THEN
                        KJ=8*(ALOG10(-AKZ)+4.5)
		            ELSE
		                KJ=5*(ALOG10(-AKZ)+6)
		            ENDIF
		            KJ=MAX(KJ,2)
		            KJ=MIN(KJ,45)
		            IF(AKR.LT.1.)THEN
		                KI=5*(ALOG10(AKR+1.E-20)+6)+1
		            ELSE
		                KI=3*AKR+28
		            ENDIF        
		            KI=MAX(KI,2)
		            KI=MIN(KI,327)
		            XL1=PL2(XR(KI),XR(KI+1),XR(KI-1),AKR)
		            XL2=PL2(XR(KI+1),XR(KI-1),XR(KI),AKR)
		            XL3=PL2(XR(KI-1),XR(KI),XR(KI+1),AKR)
		            ZL1=PL2(XZ(KJ),XZ(KJ+1),XZ(KJ-1),AKZ)
		            ZL2=PL2(XZ(KJ+1),XZ(KJ-1),XZ(KJ),AKZ)
		            ZL3=PL2(XZ(KJ-1),XZ(KJ),XZ(KJ+1),AKZ)
		            F1=XL1*APD1Z(KI-1,KJ-1)+XL2*APD1Z(KI,KJ-1)+XL3*APD1Z(KI+1,KJ-1)
		            F2=XL1*APD1Z(KI-1,KJ)+XL2*APD1Z(KI,KJ)+XL3*APD1Z(KI+1,KJ)
		            F3=XL1*APD1Z(KI-1,KJ+1)+XL2*APD1Z(KI,KJ+1)+XL3*APD1Z(KI+1,KJ+1) 
		            PD1Z=ZL1*F1+ZL2*F2+ZL3*F3
		            F1=XL1*APD2Z(KI-1,KJ-1)+XL2*APD2Z(KI,KJ-1)+XL3*APD2Z(KI+1,KJ-1)
		            F2=XL1*APD2Z(KI-1,KJ)+XL2*APD2Z(KI,KJ)+XL3*APD2Z(KI+1,KJ)
		            F3=XL1*APD2Z(KI-1,KJ+1)+XL2*APD2Z(KI,KJ+1)+XL3*APD2Z(KI+1,KJ+1) 
		            PD2Z=ZL1*F1+ZL2*F2+ZL3*F3
		        ELSE !5E
		            EPZ=EXP(AKZ)
		            AKP4=AKR-PI4                                        
		            SQ=SQRT(DPI/AKR)
		            CSK=COS(AKP4)
		            SIK=SIN(AKP4)
		            PD1Z=PSURR*AKZ-PI*EPZ*SQ*SIK
		            PD2Z=EPZ*SQ*CSK
		        ENDIF !5F
		        VZ1=PD1Z-PSURR*AKZ
		        VZ2=PD2Z
		    ELSE !4E
		        PD1Z=PSURR*AKZ
                PD2Z=0.
		        VZ1=0.
		        VZ2=0.           
		    ENDIF !4F
 	      ENDIF !3F
 	      FS1(J,JJ)=PD1Z                                        
 	      FS2(J,JJ)=PD2Z                                    
! 	      IF(I.LE.IMX)THEN !6B
          IF(RRR.GT.EPS)THEN !7B
		    IF(AKZ.LE.-1.5E-6)THEN !8B
		        IF(AKZ.GT.-16.)THEN !9B
		            IF(AKR.LT.99.7)THEN !10B
			            F1=XL1*APD1X(KI-1,KJ-1)+XL2*APD1X(KI,KJ-1)+XL3*APD1X(KI+1,KJ-1)
			            F2=XL1*APD1X(KI-1,KJ)+XL2*APD1X(KI,KJ)+XL3*APD1X(KI+1,KJ)
			            F3=XL1*APD1X(KI-1,KJ+1)+XL2*APD1X(KI,KJ+1)+XL3*APD1X(KI+1,KJ+1) 
			            PD1X=ZL1*F1+ZL2*F2+ZL3*F3
			            F1=XL1*APD2X(KI-1,KJ-1)+XL2*APD2X(KI,KJ-1)+XL3*APD2X(KI+1,KJ-1)
			            F2=XL1*APD2X(KI-1,KJ)+XL2*APD2X(KI,KJ)+XL3*APD2X(KI+1,KJ)
			            F3=XL1*APD2X(KI-1,KJ+1)+XL2*APD2X(KI,KJ+1)+XL3*APD2X(KI+1,KJ+1) 
			            PD2X=ZL1*F1+ZL2*F2+ZL3*F3
		            ELSE !10E
			            DSK=0.5/AKR
!                       PD1X=-PSURR*AKR-PI*EPZ*SQ*(CSK-DSK*SIK) !coorection par GD le 17/09/2010
                        PD1X=-PSURR*AKR+PI*EPZ*SQ*(CSK-DSK*SIK)
			            PD2X=EPZ*SQ*(SIK+DSK*CSK)
		            ENDIF !10F
		            VR1=-PD1X-PSURR*AKR
		            VR2=-PD2X
		        ELSE !9E
		            PD1X=-PSURR*AKR
		            PD2X=0.
		            VR1=0.
		            VR2=0.
		        ENDIF !9F
		    ENDIF !8F
		    CVX=(XGI-XG(J))/RRR
		    CVY=(YGI-YMJJJ)/RRR
		    VSX1(J,JJ)=VR1*CVX                                   
		    VSX2(J,JJ)=VR2*CVX                                    
		    VSY1(J,JJ)=VR1*CVY                                 
		    VSY2(J,JJ)=VR2*CVY                                    
		    VSZ1(J,JJ)=VZ1                                        
		    VSZ2(J,JJ)=VZ2
		  ELSE !7E  
		    VSX1(J,JJ)=0.
		    VSX2(J,JJ)=0.                                         
		    VSY1(J,JJ)=0.                                      
		    VSY2(J,JJ)=0.                                         
		    VSZ1(J,JJ)=VZ1                                        
		    VSZ2(J,JJ)=VZ2
		  ENDIF !7F
! 	      ENDIF !6F	  
	   ELSE !2E            
	      FS1(J,JJ)=0.                                        
	      FS2(J,JJ)=0.                                    
	      VSX1(J,JJ)=0.
	      VSX2(J,JJ)=0.                                         
	      VSY1(J,JJ)=0.                                      
	      VSY2(J,JJ)=0.                                         
	      VSZ1(J,JJ)=0.                                       
	      VSZ2(J,JJ)=0.
	      KK(1)=M1(J)
	      KK(2)=M2(J)
	      KK(3)=M3(J)
	      KK(4)=M4(J)
	      KK(5)=KK(1)
          DO 30 IT=1,NQ
	        TETA=QQ(IT)
	        CT=COS(TETA)
	        ST=SIN(TETA)
	      DO 20 L=1,4
		    ZIJ(L)=AK0*(ZMIII+Z(KK(L))+ZI*((XGI-X(KK(L)))*CT+(YGI-Y(KK(L))*BX)*ST))
		  IF(REAL(ZIJ(L)).GT.-25.)THEN
		    CEX(L)=CEXP(ZIJ(L))
		  ELSE
		    CEX(L)=(0.,0.)
		  ENDIF
		  GZ(L)=GG(ZIJ(L),CEX(L))
	      20 CONTINUE
	      ZIJ(5)=ZIJ(1)
	      CEX(5)=CEX(1)
	      GZ(5)=GZ(1)
	      ZA=(0.,0.)
	      ZB=(0.,0.)
	      ZVS=(0.,0.)
	      DO 37 L=1,4
            C1=ZIJ(L+1)-ZIJ(L)
            IF(ABS(AIMAG(C1)).LT.EPS.AND.ABS(REAL(C1)).LT.EPS)THEN
		        ASD=(GZ(L+1)+GZ(L))*0.5
		        BSD=(CEX(L+1)+CEX(L))*0.5
		        CSD=ASD-(0.5/ZIJ(L+1)+0.5/ZIJ(L))
		    ELSE
		        CSD=(GZ(L+1)-GZ(L))/C1
		        ASD=(GZ(L+1)-GZ(L)+CLOG(ZIJ(L+1)/ZIJ(L)))/C1
		        BSD=(CEX(L+1)-CEX(L))/C1
            ENDIF
		  C2=(YN(J)*BX-ZI*ZN(J)*ST)*(X(KK(L+1))-X(KK(L)))-&
	      & (XN(J)-ZI*ZN(J)*CT)*(Y(KK(L+1))-Y(KK(L)))*BX
		  ZA=ZA+ASD*C2
		  ZB=ZB+BSD*C2
		  ZVS=ZVS+CSD*C2
 	      37 CONTINUE
	      FS1(J,JJ)=FS1(J,JJ)+CQ(IT)*REAL(ZA)
	      FS2(J,JJ)=FS2(J,JJ)+CQ(IT)*REAL(ZB)
	      VSX1(J,JJ)=VSX1(J,JJ)-CQ(IT)*CT*AIMAG(ZVS)
	      VSX2(J,JJ)=VSX2(J,JJ)-CQ(IT)*CT*AIMAG(ZB)
	      VSY1(J,JJ)=VSY1(J,JJ)-CQ(IT)*ST*AIMAG(ZVS)
	      VSY2(J,JJ)=VSY2(J,JJ)-CQ(IT)*ST*AIMAG(ZB)
	      VSZ1(J,JJ)=VSZ1(J,JJ)+CQ(IT)*REAL(ZVS)
	      VSZ2(J,JJ)=VSZ2(J,JJ)+CQ(IT)*REAL(ZB)
 	      30 CONTINUE                 
	      AKAIR=AK0*AIRE(J)            
	      FS1(J,JJ)=FS1(J,JJ)*BX/AKAIR
	      FS2(J,JJ)=FS2(J,JJ)*BX/AKAIR
	      VSX1(J,JJ)=VSX1(J,JJ)*BX/AKAIR
	      VSX2(J,JJ)=VSX2(J,JJ)*BX/AKAIR
	      VSY1(J,JJ)=VSY1(J,JJ)*BX/AKAIR
	      VSY2(J,JJ)=VSY2(J,JJ)*BX/AKAIR
	      VSZ1(J,JJ)=VSZ1(J,JJ)*BX/AKAIR
	      VSZ2(J,JJ)=VSZ2(J,JJ)*BX/AKAIR
 	   ENDIF !2F                                                             
    22 CONTINUE    
                                                              
      IF(NSYMY.EQ.1)THEN !11B        
        AKAIR=AK0*AIRE(J)                  
	    ADPI2=AKAIR/DPI2
	    ADPI=AKAIR/DPI
	    SM1=FSM-(FS1(J,1)-FS1(J,2))*ADPI2                             
	    SP1=FSP-(FS1(J,1)+FS1(J,2))*ADPI2
	    SM2=-(FS2(J,1)-FS2(J,2))*ADPI                                   
	    SP2=-(FS2(J,1)+FS2(J,2))*ADPI
	    AKDPI2=ADPI2*AK0
	    AKDPI=ADPI*AK0
	    VSXP1=VSXP-(VSX1(J,1)+VSX1(J,2))*AKDPI2                             
	    VSXM1=VSXM-(VSX1(J,1)-VSX1(J,2))*AKDPI2                            
	    VSYP1=VSYP-(VSY1(J,1)+VSY1(J,2))*AKDPI2                           
	    VSYM1=VSYM-(VSY1(J,1)-VSY1(J,2))*AKDPI2                            
	    VSZP1=VSZP-(VSZ1(J,1)+VSZ1(J,2))*AKDPI2                            
	    VSZM1=VSZM-(VSZ1(J,1)-VSZ1(J,2))*AKDPI2
	    VSXP2=-(VSX2(J,1)+VSX2(J,2))*AKDPI                                    
	    VSXM2=-(VSX2(J,1)-VSX2(J,2))*AKDPI                                    
	    VSYP2=-(VSY2(J,1)+VSY2(J,2))*AKDPI                                    
	    VSYM2=-(VSY2(J,1)-VSY2(J,2))*AKDPI                                    
	    VSZP2=-(VSZ2(J,1)+VSZ2(J,2))*AKDPI                                    
	    VSZM2=-(VSZ2(J,1)-VSZ2(J,2))*AKDPI                                 
      ELSE   !11E
	    AKAIR=AK0*AIRE(J)                  
	    ADPI2=AKAIR/DPI2
	    ADPI=AKAIR/DPI
	    SP1=FSP-FS1(J,1)*ADPI2                                              
	    SM1=SP1                                                             
	    SP2=-FS2(J,1)*ADPI                                                    
	    SM2=SP2
	    AKDPI2=ADPI2*AK0
	    AKDPI=ADPI*AK0
	    VSXP1=VSXP-VSX1(J,1)*AKDPI2                                        
	    VSXM1=VSXP1                                                        
	    VSYP1=VSYP-VSY1(J,1)*AKDPI2                                        
	    VSYM1=VSYP1                                                        
	    VSZP1=VSZP-VSZ1(J,1)*AKDPI2                                       
	    VSZM1=VSZP1                                                        
	    VSXP2=-VSX2(J,1)*AKDPI                                            
	    VSXM2=VSXP2                                                        
	    VSYP2=-VSY2(J,1)*AKDPI                                             
	    VSYM2=VSYP2                                                      
	    VSZP2=-VSZ2(J,1)*AKDPI                                             
	    VSZM2=VSZP2                                                         
      ENDIF !11F
                            
      RETURN                                                                    
      END SUBROUTINE
!-------------------------------------------------------------------------------!
!  CINT_INFD is now a thin wrapper around CINT_FD (identical implementations)
      SUBROUTINE CINT_INFD(AKK, N)
        REAL, INTENT(IN)  :: AKK
        INTEGER, INTENT(OUT) :: N
        CALL CINT_FD(AKK, N)
      END SUBROUTINE CINT_INFD
!  NOTE: PL2 is now provided by MathUtils module (Common/MathUtils.f90)

END MODULE