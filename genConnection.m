% VLFS connection file generate

lx = 300;	% x向长度
ly = 60;	% y向长度
lz = 2;		% z向高度
draft = 0.5;	% 吃水深度

dx = 30;
dy = 20;

nx = lx/dx;
ny = ly/dy;

mkdir('connection');

num_mat = 2;
[nodes,elems,cnodes] = genPlaneGrid_1(nx,ny,dx,dy);
num_node = length(nodes);   num_elem = length(elems);  num_cnode = length(cnodes);


% use the parameters defined in E:\boundary element method\NEMOH\verification\Japan\model3_1\apdl
EI = 4.77e11/ny;
v = 0.3;  % 泊松比
thick = 0.2;
E = EI/(dy*thick^3/12);  % 弹性模量
G = E/(2*(1+v));	% 剪切模量

m1_E = E;
m1_G = G;
m1_A = thick*dy;
m1_Iy = thick*dy^3/12;  
m1_Iz = EI/E;  
m1_J = dy*thick*lz^2/2;  % don't know why I defined like this in the file F:\work\VLFS\work_old\2\fu\multiInitial.m ...

m2_E = E;
m2_G = G;
m2_A = thick*dx;
m2_Iy = thick*dx^3/12;  
m2_Iz = dx*thick^3/12;  
m2_J = dx*thick*lz^2/2;  % don't know why I defined like this in the file F:\work\VLFS\work_old\2\fu\multiInitial.m ...

% generate the file connection.dat
fout = fopen('./connection/connection.dat','w');
fprintf(fout,'%d  %d  %d\n',num_mat,num_node,num_elem);
fprintf(fout,'1  %f  %f  %f  %f  %f  %f\n',m1_E,m1_G,m1_A,m1_Iz,m1_Iy,m1_J);
fprintf(fout,'1  %f  %f  %f  %f  %f  %f\n',m2_E,m2_G,m2_A,m2_Iz,m2_Iy,m2_J);
for i=1:num_node
    fprintf(fout,'%f  %f  %f\n',nodes(i,1),nodes(i,2),nodes(i,3));
end
for i=1:num_elem
    fprintf(fout,'%d  %d  %d  0\n',elems(i,1),elems(i,2),elems(i,3));   % beta angle = 0
end
fclose(fout);

% generate the file centroid.dat
fout = fopen('./connection/centroid.dat','w');
fprintf(fout,'%d  %d\n',num_node,num_cnode);
for i=1:num_cnode
    fprintf(fout,'%d\n',cnodes(i));
end
fclose(fout);

