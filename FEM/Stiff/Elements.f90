!--------------------------------------------------------------------------------------
!
!   THhydro V1.0
!
!--------------------------------------------------------------------------------------
!
!   
!
!--------------------------------------------------------------------------------------
!
MODULE Elements

  IMPLICIT NONE
 
  CONTAINS
!---------------------------------------------------------------------------!
    SUBROUTINE spring_elem(k,f,kk,node1,node2,mat,beta)
    ! generate stiffness matrix of a spring elem
    ! node1, [x1,y1,z1]
    ! node2, [x2,y2,z2]
    ! mat, [K1,K2,K3,K4,K5,K6]
    DOUBLE PRECISION :: beta, ll, node1(3), node2(3), k(12,12), kk(12,12), mat(6), Ks(12,12), L(12,12)
    DOUBLE PRECISION :: K1,K2,K3,K4,K5,K6
    DOUBLE COMPLEX :: f(12,1)

    ll = sqrt(sum(((node1-node2)**2)))
    K1=mat(1)
    K2=mat(2)
    K3=mat(3)
    K4=mat(4)
    K5=mat(5)
    K6=mat(6)
    CALL springK(Ks,K1,K2,K3,K4,K5,K6)
    CALL transL(L,node1,node2,beta)
    k = 0.d0
    k = matmul(matmul(transpose(L),Ks),L)
    f = 0.d0
    f = matmul(transpose(L),f)
    kk = matmul(Ks,L)
  
    END SUBROUTINE
    
    
    SUBROUTINE beam_elem(k,f,kk,node1,node2,mat,beta)
    ! generate stiffness matrix of a beam elem
    ! node1, [x1,y1,z1]
    ! node2, [x2,y2,z2]
    ! mat, [E,G,A,Iy,Iz,J]
    DOUBLE PRECISION :: beta, ll, node1(3), node2(3), k(12,12), kk(12,12), mat(6), Ks(12,12), L(12,12)
    DOUBLE PRECISION :: E,G,A,Iy,Iz,J
    DOUBLE COMPLEX :: f(12,1)

    ll = sqrt(sum(((node1-node2)**2)))
    E=mat(1)
    G=mat(2)
    A=mat(3)
    Iy=mat(4)
    Iz=mat(5)
    J=mat(6)
    CALL beamK(Ks,ll,E,G,A,Iy,Iz,J)
    CALL transL(L,node1,node2,beta)
    k = 0.d0
    k = matmul(matmul(transpose(L),Ks),L)
    f = 0.d0
    f = matmul(transpose(L),f)
    kk = matmul(Ks,L)
    END SUBROUTINE
    
    
    
    SUBROUTINE springK(Ks,K1,K2,K3,K4,K5,K6)
    
    DOUBLE PRECISION :: Ks(12,12),K1,K2,K3,K4,K5,K6
    
    Ks(1,:) = (/ K1,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0,-K1,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0/)
    Ks(2,:) = (/  0.d0, K2,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0,-K2,  0.d0,  0.d0,  0.d0,  0.d0/)
    Ks(3,:) = (/  0.d0,  0.d0, K3,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0,-K3,  0.d0,  0.d0,  0.d0/)
    Ks(4,:) = (/  0.d0,  0.d0,  0.d0, K4,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0,-K4,  0.d0,  0.d0/)
    Ks(5,:) = (/  0.d0,  0.d0,  0.d0,  0.d0, K5,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0,-K5,  0.d0/)
    Ks(6,:) = (/  0.d0,  0.d0,  0.d0,  0.d0,  0.d0, K6,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0,-K6/)
    Ks(7,:) = (/-K1,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0, K1,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0/)
    Ks(8,:) = (/  0.d0,-K2,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0, K2,  0.d0,  0.d0,  0.d0,  0.d0/)
    Ks(9,:) = (/  0.d0,  0.d0,-K3,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0, K3,  0.d0,  0.d0,  0.d0/)
    Ks(10,:) = (/ 0.d0,  0.d0,  0.d0,-K4,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0, K4,  0.d0,  0.d0/)
    Ks(11,:) = (/ 0.d0,  0.d0,  0.d0,  0.d0,-K5,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0, K5,  0.d0/)
    Ks(12,:) = (/ 0.d0,  0.d0,  0.d0,  0.d0,  0.d0,-K6,  0.d0,  0.d0,  0.d0,  0.d0,  0.d0, K6/)

    END SUBROUTINE
    
    
    SUBROUTINE beamK(Ks,l,E,G,A,Iy,Iz,J)
    
    DOUBLE PRECISION :: Ks(12,12),l,E,G,A,Iy,Iz,J
    
    Ks(1,:) = (/ E*A/l,0.d0,0.d0,0.d0,0.d0,0.d0,-E*A/l,0.d0,0.d0,0.d0,0.d0,0.d0 /)
    Ks(2,:) = (/ 0.d0,12*E*Iz/(l**3),0.d0,0.d0,0.d0,6*E*Iz/(l**2),0.d0,-12*E*Iz/(l**3),0.d0,0.d0,0.d0,6*E*Iz/(l**2) /)
    Ks(3,:) = (/ 0.d0,0.d0,12*E*Iy/(l**3),0.d0,-6*E*Iy/(l**2),0.d0,0.d0,0.d0,-12*E*Iy/(l**3),0.d0,-6*E*Iy/(l**2),0.d0 /)
    Ks(4,:) = (/ 0.d0,0.d0,0.d0,G*J/l,0.d0,0.d0,0.d0,0.d0,0.d0,-G*J/l,0.d0,0.d0 /)
    Ks(5,:) = (/ 0.d0,0.d0,-6*E*Iy/(l**2),0.d0,4*E*Iy/(l),0.d0,0.d0,0.d0,6*E*Iy/(l**2),0.d0,2*E*Iy/(l),0.d0 /)
    Ks(6,:) = (/ 0.d0,6*E*Iz/(l**2),0.d0,0.d0,0.d0,4*E*Iz/(l),0.d0,-6*E*Iz/(l**2),0.d0,0.d0,0.d0,2*E*Iz/(l) /)
    Ks(7,:) = (/ -E*A/l,0.d0,0.d0,0.d0,0.d0,0.d0,E*A/l,0.d0,0.d0,0.d0,0.d0,0.d0 /)
    Ks(8,:) = (/ 0.d0,-12*E*Iz/(l**3),0.d0,0.d0,0.d0,-6*E*Iz/(l**2),0.d0,12*E*Iz/(l**3),0.d0,0.d0,0.d0,-6*E*Iz/(l**2) /)
    Ks(9,:) = (/ 0.d0,0.d0,-12*E*Iy/(l**3),0.d0,6*E*Iy/(l**2),0.d0,0.d0,0.d0,12*E*Iy/(l**3),0.d0,6*E*Iy/(l**2),0.d0 /)
    Ks(10,:) = (/ 0.d0,0.d0,0.d0,-G*J/l,0.d0,0.d0,0.d0,0.d0,0.d0,G*J/l,0.d0,0.d0 /)
    Ks(11,:) = (/ 0.d0,0.d0,-6*E*Iy/(l**2),0.d0,2*E*Iy/(l),0.d0,0.d0,0.d0,6*E*Iy/(l**2),0.d0,4*E*Iy/(l),0.d0 /)
    Ks(12,:) = (/ 0.d0,6*E*Iz/(l**2),0.d0,0.d0,0.d0,2*E*Iz/(l),0.d0,-6*E*Iz/(l**2),0.d0,0.d0,0.d0,4*E*Iz/(l) /)
    
    END SUBROUTINE
    
    
    SUBROUTINE transL(L,node1,node2,beta)
    DOUBLE PRECISION :: L(12,12),node1(3),node2(3),beta,x1,y1,z1,x2,y2,z2,lenn,x_axis(3,1)
    x1 = node1(1)
    y1 = node1(2)
    z1 = node1(3)
    x2 = node2(1)
    y2 = node2(2)
    z2 = node2(3)
    lenn = sqrt((x1-x2)**2+(y1-y2)**2+(z1-z2)**2)
    x_axis(1,1) = x2-x1
    x_axis(2,1) = y2-y1
    x_axis(3,1) = z2-z1
    x_axis = x_axis/lenn
    CALL etran(L, beta, x_axis)
    END SUBROUTINE
    
    SUBROUTINE etran(gammaa,beta_angle,xaxis)
    ! Transformation Matrix for 3D frame member.
	!   beta_angle = Crossectional-Area of The Beam. 
    !   xaxis      = Moment of Area of Beam about Izz-Axis.
    DOUBLE PRECISION :: R_zero(3,3),e_y(3,1),xaxis(3,1),alpha_x(3,1),alpha_y(3,1),alpha_z(3,1)
    DOUBLE PRECISION :: R_axis(3,3),R_beta(3,3),R(3,3),gammaa(12,12),beta_angle
    
    R_zero = 0.d0
    e_y = 0.d0
    e_y(2,1) = 1    
    alpha_x = xaxis/sqrt(sum(xaxis**2))
    
    IF (alpha_x(1,1)==0 .and. (alpha_x(2,1)==1 .or. alpha_x(2,1)==-1) .and. alpha_x(3,1)==0) THEN
        e_y = 0.d0
        e_y(1,1) = -1        
    END IF
    
    CALL cross_3d(alpha_x, e_y, alpha_z)
    alpha_z = alpha_z/sqrt(sum(alpha_z**2))
    CALL cross_3d(alpha_z, alpha_x, alpha_y)
    alpha_y = alpha_y/sqrt(sum(alpha_y**2))
    
    R_axis(1,:) = alpha_x(:,1)
    R_axis(2,:) = alpha_y(:,1)
    R_axis(3,:) = alpha_z(:,1)
    
    R_beta(1,:) = (/1.d0,0.d0,0.d0/)
    R_beta(2,:) = (/0.d0,cos(beta_angle),sin(beta_angle)/)
    R_beta(3,:) = (/0.d0,-sin(beta_angle),cos(beta_angle)/)
    R = matmul(R_beta,R_axis)
    gammaa = 0.d0
    gammaa(1:3,1:3) = R
    gammaa(4:6,4:6) = R
    gammaa(7:9,7:9) = R
    gammaa(10:12,10:12) = R
 
    END SUBROUTINE
    
    
    SUBROUTINE cross_3d(v1, v2, v)
    DOUBLE PRECISION :: v1(3,1), v2(3,1), v(3,1), x1, y1, z1, x2, y2, z2
    x1 = v1(1,1)
    y1 = v1(2,1)
    z1 = v1(3,1)
    x2 = v2(1,1)
    y2 = v2(2,1)
    z2 = v2(3,1)
    v(1,1) = y1 * z2 - z1 * y2
    v(2,1) = z1 * x2 - x1 * z2
    v(3,1) = x1 * y2 - y1 * x2
    END SUBROUTINE
    
    
END MODULE
    
