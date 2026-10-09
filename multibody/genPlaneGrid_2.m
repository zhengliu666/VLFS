function [nodes,elems,cnodes] = genPlaneGrid(xnum,ynum,dx,dy)
% generate plane grid.
% outputs: nodes, [n_nodes,3];  elems, [n_elems,3];  cnodes, [n_bodies,1]
% for elems, every line is like [node1,node2,direction], direction=1 means in x dir, direction=2 means in y dir.
%{ 
    e.g., xnum=2,ynum=2 : (where x represents floating body and o represents boundary connections)

        o       o
    o   x   o   x   o
        o       o   
    o   x   o   x   o
        o       o   
    o   x   o   x   o
        o       o
%}


nodes = [];
elems = [];
cnodes = [];
for j=1:ynum
    for i=1:xnum
        x0 = (i-1)*dx+dx/2;  y0 = (j-1)*dy+dy/2;  z0 = 0;
        [pos0,nodes] = findAddNode(x0,y0,z0,nodes);
        x = x0-dx/2;  y = y0;  z = z0;
        [posl,nodes] = findAddNode(x,y,z,nodes);
        x = x0+dx/2;  y = y0;  z = z0;
        [posr,nodes] = findAddNode(x,y,z,nodes);
        x = x0;  y = y0-dy/2;  z = z0;
        [posb,nodes] = findAddNode(x,y,z,nodes);
        x = x0;  y = y0+dy/2;  z = z0;
        [post,nodes] = findAddNode(x,y,z,nodes);
        elems = [elems; posl,pos0,1; pos0,posr,1; posb,pos0,2; pos0,post,2];
        cnodes = [cnodes;pos0];
    end
end



        
function nodeId = findNode(x,y,z,nodes)
% find node num
if(length(nodes)==0)
    nodeId = [];
else
    nodeId = find(nodes(:,1)==x & nodes(:,2)==y & nodes(:,3)==z);
end


function [nodeId,nodes] = findAddNode(x,y,z,nodes)
% find node num and add to nodes if not exist
if(length(nodes)==0)
    nodeId = [];
else
    nodeId = find(nodes(:,1)==x & nodes(:,2)==y & nodes(:,3)==z);
end
if(length(nodeId)==0)
    nodes = [nodes;x,y,z];
    nodeSize = size(nodes);
    nodeId = nodeSize(1);
end







        