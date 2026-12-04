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
! Upstream file(s): Solver/Core/PREPARE_MESH.f90
! See SOURCE_ORIGINS.md and NOTICE.txt.
!--------------------------------------------------------------------------------------
!
! 
!
!--------------------------------------------------------------------------------------
MODULE PREPARE_MESH

USE COM_VAR

IMPLICIT NONE

CONTAINS
!-------------------------------------------------------------------------------------!
    SUBROUTINE PRE_PROC_MESH(Mesh)
    
    USE MMesh
     
    IMPLICIT NONE

    INTEGER:: I,J,K,L,NC1 
    REAL :: GL,BL 
    REAL,DIMENSION(3) :: N13,N24  
    REAL :: DPOINT 
    REAL :: XL,YL,ZL  
    TYPE(TMesh), TARGET :: Mesh           ! TARGET required for pointer assignment

!-------------------------------------------------------------------------------------!
!   Point to Mesh data (zero-copy, eliminates ~4*(NP+4*NFA) bytes of duplicate storage)
    X => Mesh%X(1,:)
    Y => Mesh%X(2,:)
    Z => Mesh%X(3,:)
    M1 => Mesh%P(1,:)
    M2 => Mesh%P(2,:)
    M3 => Mesh%P(3,:)
    M4 => Mesh%P(4,:)
!-------------------------------------------------------------------------------------!
!   这段代码计算整个网格在X和Y方向的最大跨度，并基于此设置一个很小的数值阈值ZER，用于后续计算中的零值判断。
    IMX=NFA	! IMX=面元总数（NFA）
    GL=0.	! 初始化X方向的最大距离为0，Global Length
    BL=0.	! 初始化y方向的最大距离为0，Breadth Length
    DO I=1,NP	! 外循环：遍历所有节点（1到NP）
        DO J=I+1,NP  	! 内循环：遍历当前节点之后的所有节点                                                    
	        GL=AMAX1(ABS(X(J)-X(I)),GL)	! 这行代码不断更新GL，使其始终保持X方向的最大距离  
	        IF(NSYMY.EQ.0) BL=AMAX1(ABS(Y(J)-Y(I)),BL)	! 对于无对称情况网格在Y方向的最大距离      
	        IF(NSYMY.EQ.1) BL=AMAX1(ABS(Y(J)),ABS(Y(I)),BL)	! 对于对称情况计算半边模型的最大Y坐标绝对值  
	    END DO
	END DO                          
    IF(NSYMY.EQ.1)BL=2.*BL	! 对于对称情况，实际完整模型的宽度应该是半边模型最大Y坐标绝对值的两倍
    GL=AMAX1(GL,BL)	! 取X方向跨度（GL）和Y方向跨度（BL）的最大值作为网格的全局特征尺寸
    ZER=-1.E-5*GL	! 定义数值计算的零阈值
!-------------------------------------------------------------------------------------!
    IXX=IMX	! 将面元总数IMX赋值给IXX
!-------------------------------------------------------------------------------------!
    CALL GOMG
    
    RETURN
    
    END SUBROUTINE
!----------------------------------------------------------------------------

    SUBROUTINE GOMG
    
    USE COM_VAR
    
    IMPLICIT NONE

    INTEGER :: I,K,L,M,N,IJJ,NJJ
    REAL :: XAVER,YAVER,ZAVER
    REAL:: EPPM,D1,T1,T1X,T1Y,T1Z,T2X,T2Y,T2Z,XNQ,XNX,XNY,XNZ
    REAL:: ETA1,ETA2,ETA3,ETA4,ETAN1,ETAN2,ETAN3,ETAN4,ETAO
    REAL:: T1UNX,T1UNY,T1UNZ,T2UNX,T2UNY,T2UNZ
    REAL:: PSCA,XI1,XI2,XI3,XI4,XIN1,XIN2,XIN3,XIN4,XIO
    REAL:: DPOINT,T2,TI1,TT1,TT2,TT3,TT4,BA,BB,BC,BD,DNUL,DST,U
    INTEGER :: NSYM                                             
       
    NSYM=NSYMY+1	! 对称面数量（1或2）
    EPPM=1.E-25		! 极小值阈值，用于检测面元面积是否为零
    DO I=1,IMX	! 主循环：遍历所有面元
	    K=M1(I)	! 获取面元顶点索引
	    L=M2(I)                                                                   
	    M=M3(I)                                                                   
	    N=M4(I)                                                                   
	    T1X=X(M)-X(K)	! 计算对角线向量
	    T1Y=Y(M)-Y(K)                                                             
	    T1Z=Z(M)-Z(K)                                                             
	    T2X=X(N)-X(L)                                                             
	    T2Y=Y(N)-Y(L)                                                             
	    T2Z=Z(N)-Z(L)                                                             
	    XNX=T1Y*T2Z-T2Y*T1Z	! 计算法向量（T1叉积T2）
	    XNY=T1Z*T2X-T2Z*T1X
	    XNZ=T1X*T2Y-T2X*T1Y                                                       
	    XNQ=SQRT(XNX**2+XNY**2+XNZ**2)	! 法向量长度（面积的两倍）
	    IF(XNQ.LE.EPPM)THEN	! 面元面积XNQ太小（小于EPPM），输出错误信息并停止
	        WRITE(*,*) 
            WRITE(*,'(A,I7,A)') 'Error: area of panel ',i,' is too small'
            WRITE(*,'(A,E14.7)') '       - Area = ',0.5*XNQ
            WRITE(*,'(A,E14.7)') '       - XG   = ',0.25*(X(M1(I))+X(M2(I))+X(M3(I))+X(M4(I)))
            WRITE(*,'(A,E14.7)') '       - YG   = ',0.25*(Y(M1(I))+Y(M2(I))+Y(M3(I))+Y(M4(I)))
            WRITE(*,'(A,E14.7)') '       - ZG   = ',0.25*(Z(M1(I))+Z(M2(I))+Z(M3(I))+Z(M4(I)))
            STOP          
        ENDIF
        XN(I)=XNX/XNQ	! 计算单位法向量
        YN(I)=XNY/XNQ                                                             
        ZN(I)=XNZ/XNQ                                                             
        XAVER=(X(K)+X(M)+X(L)+X(N))*0.25	! 计算面元几何中心
        YAVER=(Y(K)+Y(M)+Y(N)+Y(L))*0.25                                          
        ZAVER=(Z(K)+Z(M)+Z(N)+Z(L))*0.25                                          
        D1=ABS(XN(I)*(XAVER-X(K))+YN(I)*(YAVER-Y(K))+ZN(I)*(ZAVER-Z(K)))	! 计算中心点到面元平面的距离
        T1=SQRT(T1X**2+T1Y**2+T1Z**2)	! 建立局部坐标系，T1：沿第一条对角线的切线
        T1UNX=T1X/T1                                                              
        T1UNY=T1Y/T1                                                              
        T1UNZ=T1Z/T1                                                              
        T2UNX=YN(I)*T1UNZ-ZN(I)*T1UNY	! 建立局部坐标系，T2：垂直于T1和法向，在面元平面内。构成右手坐标系：（T1,T2,n）
        T2UNY=ZN(I)*T1UNX-XN(I)*T1UNZ                                             
        T2UNZ=XN(I)*T1UNY-YN(I)*T1UNX   
        PSCA=-YN(I)*YAVER	! 检查面元的法向量是否指向正确的方向（通常应指向流体域外部），如果指向错误方向则发出警告
        IF(PSCA.GT.0.)THEN  
            WRITE(*,*) 
            WRITE(*,'(A,I7,A)') 'Warning: normal vector of panel ',i,' points towards the x axis'                                                     
        ENDIF                                                                                         
        XI1=T1UNX*(X(K)-XAVER)+T1UNY*(Y(K)-YAVER)+T1UNZ*(Z(K)-ZAVER)	! 计算每个顶点在局部坐标系中的坐标(ξ, η)
        XI2=T1UNX*(X(L)-XAVER)+T1UNY*(Y(L)-YAVER)+T1UNZ*(Z(L)-ZAVER)              
        XI3=T1UNX*(X(M)-XAVER)+T1UNY*(Y(M)-YAVER)+T1UNZ*(Z(M)-ZAVER)              
        XI4=T1UNX*(X(N)-XAVER)+T1UNY*(Y(N)-YAVER)+T1UNZ*(Z(N)-ZAVER)            
        ETA1=T2UNX*(X(K)-XAVER)+T2UNY*(Y(K)-YAVER)+T2UNZ*(Z(K)-ZAVER)             
        ETA2=T2UNX*(X(L)-XAVER)+T2UNY*(Y(L)-YAVER)+T2UNZ*(Z(L)-ZAVER)             
        ETA3=T2UNX*(X(M)-XAVER)+T2UNY*(Y(M)-YAVER)+T2UNZ*(Z(M)-ZAVER)             
        ETA4=T2UNX*(X(N)-XAVER)+T2UNY*(Y(N)-YAVER)+T2UNZ*(Z(N)-ZAVER)             
        XIO=(XI4*(ETA1-ETA2)+XI2*(ETA4-ETA1))/(3.*(ETA2-ETA4))	! 计算优化积分点坐标(XIO,ETA0)
        ETAO=-ETA1/3.                                                
        ETAN1=ETA1-ETAO	! 计算相对优化积分点的坐标
        ETAN2=ETA2-ETAO                                                           
        ETAN3=ETA3-ETAO                                                           
        ETAN4=ETA4-ETAO                                                           
        XIN1=XI1-XIO                                                              
        XIN2=XI2-XIO                                                              
        XIN3=XI3-XIO                                                              
        XIN4=XI4-XIO                                                              
        XG(I)=XAVER+T1UNX*XIO+T2UNX*ETAO	! 计算积分点在整体坐标系中的坐标
        YG(I)=YAVER+T1UNY*XIO+T2UNY*ETAO                                          
        ZG(I)=ZAVER+T1UNZ*XIO+T2UNZ*ETAO                                         
!       以下计算每个面元I到所有节点的最大投影距离
        DIST(I)=0.                                                                
        DO IJJ=1,NSYM	! NSYM为1或2，无对称则循环1次，有对称则循环2次
            NJJ=(-1)**(IJJ+1)	! IJJ=1时，NJJ=1；IJJ=2时，NJJ=-1
            DO K=1,NP                                                            
                DPOINT=AMAX1(ABS(XG(I)-X(K)),ABS(YG(I)-Y(K)*NJJ))	! 注意考虑对称性，要检验两次，一次是原始模型，一次是关于Y=0平面镜像后的模型
                DIST(I)=AMAX1(DIST(I),DPOINT)                                             
            END DO
        END DO                                                                
       T1=(XIN3-XIN1)*(XIN3-XIN1)	! 计算对角线1长度的平方，对角线1和ξ轴平行，所有η不变，只有一项
       T2=(XIN4-XIN2)*(XIN4-XIN2)+(ETAN4-ETAN2)*(ETAN4-ETAN2)	! 计算对角线2长度的平方
       TI1=SQRT(MAX(T1,T2))	! 取最大对角线长度作为面元的特征尺寸
       AIRE(I)=(XIN3-XIN1)*(ETAN4-ETAN2)*0.5	! 计算面元面积，注意：ξ是沿对角线的方向，这个式子是计算ξ轴上下两个三角形的面积之和
       TT1=SQRT(XIN1*XIN1+ETAN1*ETAN1)	! 计算四个顶点到优化积分点之间的距离
       TT2=SQRT(XIN2*XIN2+ETAN2*ETAN2)                                         
       TT3=SQRT(XIN3*XIN3+ETAN3*ETAN3)                                         
       TT4=SQRT(XIN4*XIN4+ETAN4*ETAN4)                                         
       TDIS(I)=MAX(TT1,TT2,TT3,TT4)	! 四个距离取最大值，得到优化积分点到最远顶点的距离。
    END DO
    RETURN
    END SUBROUTINE

END MODULE