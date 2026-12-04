!--------------------------------------------------------------------------------------
!
!   NEMOH V1.0 - BVP solver - January 2014
!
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
!   - A. Babarit  
!
!--------------------------------------------------------------------------------------
! THhydro-MS local derivative: formatting, interfaces, organization and/or numerical implementation adapted.
! Upstream file(s): Solver/NEMOH.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
! 
!
!--------------------------------------------------------------------------------------
!
MODULE SOLCommonFunc

  IMPLICIT NONE
 
  CONTAINS
 
!----------------------------------------------------------------

    SUBROUTINE CREK
    USE COM_VAR
    IMPLICIT NONE
    INTEGER:: I,J,JZ,IR
    REAL:: AKZ,AKR
    JZ=46	! Z方向网格点数，共46个网格点
    IR=328	! R方向网格点数，共328个网格点
    DO 8006 J=1,JZ	! 计算Z方向网格
      AKZ=AMIN1(10**(J/5.-6),10**(J/8.-4.5),16.)	! 非均匀网格，靠近原点很密，远离原点处网格变稀
      XZ(J)=-AKZ	! Z轴坐标向负向延伸
8006 CONTINUE
    XR(1)=0.	! 计算R方向网格，第一个点在原点
    DO 8007 I=2,IR
      IF(I.LT.40)THEN
	AKR=AMIN1(10**((I-1.)/5-6),4./3.+ABS((I-32.)/3.))	! R方向网格在I=32附近最密，向两端逐渐变稀
      ELSE
	AKR=4./3.+ABS((I-32.)/3.)
      ENDIF
      XR(I)=AKR
8007 CONTINUE

    DO 8009 J=1,JZ
      DO 8008 I=1,IR
	CALL VNS(XZ(J),XR(I),I,J)                                           
8008 CONTINUE
8009 CONTINUE

    RETURN

    END SUBROUTINE
!---------------------------------------------------------                                                                    

      SUBROUTINE VNS(AKZ,AKR,I,J) 
      USE COM_VAR
      USE ELEMENTARY_FNS
    IMPLICIT NONE         
      INTEGER:: I,J,IT
      REAL:: AKZ,AKR,PI,CT,ST,CQIT,TETA
      REAL:: QQT(NPINTE),CQT(NPINTE)
      REAL:: FD1JX,FD1JZ,FD2JX,FD2JZ
      COMPLEX:: IM,C1,C2,ZIK,GZ,CEX            
      IM=(0.,1.)	! 虚数单位                                                                
      PI=4.*ATAN(1.)
      CALL COFINT(CQT,QQT)         
      FD1JX=0.	! 四个积分结果，初始化为零
      FD1JZ=0.                                                              
      FD2JX=0.                                                              
      FD2JZ=0.                                                              
      DO 30 IT=1,NPINTE	! NPINTE是积分点总数
	TETA=QQT(IT)	! 当前积分节点θ（角度，从-π/2到π/2）
	CQIT=CQT(IT)	! 当前积分权重
	CT=COS(TETA)    ! cos(θ)
	ST=SIN(TETA)	! sin(θ)（这里声明了但没用到，可能是代码遗留）
	ZIK=AKZ+IM*AKR*CT	! 构造复数参数：z = AKZ + i·AKR·cos(θ)
	IF(REAL(ZIK)+30.)2,2,1
      2 CEX=(0.,0.)	 ! 当实部 < -30 时，exp(z)极小，近似为0
	GOTO 3 
      1 CEX=CEXP(ZIK)	! 否则正常计算 e^z
      3 GZ=GG(ZIK,CEX)	! GG函数见Solver文件夹的ELEMENTARY_FNS.f90文件                  
	C1=CQIT*(GZ-1./ZIK)	! 被积函数1：权重 × (G(z) - 1/z)	
	C2=CQIT*CEX			! 被积函数2：权重 × e^z
	FD1JX=FD1JX+CT*AIMAG(C1)	! 积累 cos(θ)×Im[G(z)-1/z] 的加权和
	FD1JZ=FD1JZ+REAL(C1)		! 积累 Re[G(z)-1/z] 的加权和
	FD2JX=FD2JX+CT*AIMAG(C2)	! 积累 cos(θ)×Im[e^z] 的加权和
	FD2JZ=FD2JZ+REAL(C2)		! 积累 Re[e^z] 的加权和
   30 CONTINUE                                                                
      APD1X(I,J)=FD1JX	  ! 结果存储，这些二维数组就是预计算的查找表，后续计算格林函数时可以通过插值直接查表，避免重复计算耗时的积分。
      APD1Z(I,J)=FD1JZ                                               
      APD2X(I,J)=FD2JX                                               
      APD2Z(I,J)=FD2JZ                                              
      RETURN 
                                                                   
      END SUBROUTINE  
!-------------------------------------------------------------------

      SUBROUTINE COFINT(CQT,QQT)	!  生成辛普森积分节点和权重  
      USE COM_VAR
    IMPLICIT NONE 
      INTEGER :: J
      REAL:: PI,QQT(NPINTE),CQT(NPINTE)

      PI=4.*ATAN(1.)
      DO 160 J=1,NPINTE   
      QQT(J)=-PI/2.+(J-1.)/(NPINTE-1.)*PI	! QQT：积分节点数组，节点：从-π/2均匀分布到+π/2
      IF(J-1)161,161,162					! CQT：积分权重数组
  161 CQT(J)=PI/(3.*(NPINTE-1.))			! 端点权重（最小）
      GOTO 160
  162 IF(J-NPINTE)163,161,161				! 如果 J=NPINTE，也用端点权重
  163 IF(MOD(J,2))164,165,164				! 奇数点还是偶数点？
  164 CQT(J)=2./(3.*(NPINTE-1.))*PI			! 奇数内部点权重
      GOTO 160
  165 CQT(J)=4./(3.*(NPINTE-1.))*PI			! 偶数内部点权重
  160 CONTINUE

      RETURN                                                                    
      END SUBROUTINE   
!------------------------------------------------------------------

END MODULE