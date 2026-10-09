
fid=fopen(['./bem_run/results/fem_motions.dat'],'r');
ligne=fscanf(fid,'%d',3);
nT = ligne(1);
nInc = ligne(2);
ndof = ligne(3);
ligne=fgetl(fid);
for iT=1:nT
	for iInc=1:nInc
		ligne=fscanf(fid,'%f',ndof*2);
		for j=1:ndof
			motions(iT,iInc,j)=ligne(2*j-1)+1i*ligne(2*j);
		end
	end
	ligne=fgetl(fid);
end
status=fclose(fid);

lx = 300;	% x向长�???
ly = 60;	% y向长�???
lz = 2;		% z向高�???
draft = 0.5;	% 吃水深度
dx = 30;
dy = 20;
nx = lx/dx;
ny = ly/dy;

motion_size = size(motions);
nT = motion_size(1);
nbeta = motion_size(2);
nDof = motion_size(3);

ibeta = 4;
for iT=1:nT
    X = squeeze(motions(iT,ibeta,:));    % motions, [nT,nbeta,nDof]
    rao = abs(X);
    raoz = reshape(rao(3:6:length(rao)-3),[nx,ny])'; 
    %maxRaoz = raoz(1,:);    % 原：取第�??�?? y=0（边上）
    maxRaoz = raoz(2,:);    % 改：取中间排 y=20（最接近浮体中线 y=30�??
    xs = [dx/2:dx:dx*nx-dx/2]/300;
    figure;
    xs = ones(size(xs))-xs;     % it's actually 180 degree
    a = xs;  b = maxRaoz;
    %plot(a,b,'*');    % 取消离散点标记（星号�??
    hold on;
    values = spcrv([[a(1) a a(end)];[b(1) b b(end)]],3);
    plot(values(1,:),values(2,:), 'b');    % blue line
    pbaspect([3 2 1]);                     % box width:height = 3:2  =>  height:length = 2:3
    %data = load(['E:/boundary element method/NEMOH/verification/Japan/coordinateVerify1/',num2str(iT*0.1),'.dat']);
	%plot(data(:,1),data(:,2),'ro');
    ylim([0 1.5]);    % 固定纵坐标范围，方便对比
end
