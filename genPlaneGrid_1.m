function [nodes,elems,cnodes] = genPlaneGrid(nx,ny,dx,dy)
% generate plane grid.
% outputs: nodes, [n_nodes,3];  elems, [n_elems,3];  cnodes, [n_bodies,1]
% for elems, every line is like [node1,node2,direction], direction=1 means in x dir, direction=2 means in y dir.
%{ 
    e.g., xnum=3,ynum=3 : (where x represents floating body and o represents boundary connections)

     x   x   x
     x   x   x
     x   x   x
%}


nodes = [];
elems = [];
cnodes = [];
for i=1:ny
    for j=1:nx
        nodes = [nodes;dx*(j-1),dy*(i-1),0];
    end
end
for i=1:ny
    for j=1:nx-1
        elems = [elems;j+nx*(i-1),j+nx*(i-1)+1,1];
    end
end
for i=1:ny-1
    for j=1:nx
        elems = [elems;j+nx*(i-1),j+nx*i,2];
    end
end
cnodes = 1:length(nodes);
