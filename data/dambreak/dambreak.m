
clear;
close all;

% Number of intervals
neley = 20; %60;
nelex = 200; %200;

%%hx = 0.5;
%%hy = 0.5;
% Order
px=3;
py=3;
% Regularity
rx=2;
ry=2;



Xlim=100;%100
Ylim=10;%30

hx = Xlim/nelex;
hy = Ylim/neley;

num_global_nodes = ((nelex - 1) * (px - rx) + (px + 1))*((neley - 1) * (py - ry) + (py + 1));


% Remark works this way, without splines interpolation, only because it's constant
Z =ones(num_global_nodes,1);
dZdx=zeros(num_global_nodes,1);
dZdy=zeros(num_global_nodes,1);

%%h = 0*Z;
Ymin = 0; Ymax = Ylim; Xmin = 0; Xmax1 = 47; Xmax2=50;
%%select = (Y>=Ymin & Y<=Ymax & X >=Xmin & X <= Xmax);
%%%%
%%h(select)= 5 - Z(select);
%%h(h < 0) = 0;
%%%%
%%surf (X, Y, Z)
%%hold all
%%surf (X, Y, Z+h)
%%axis equal

ppc_x1 = 2;            % particelle per cella in x
ppc_y = 2;            % particelle per cella in y   
DX1 = hx / ppc_x1;      % = 0.5/2 = 0.25
DY = hy / ppc_y;      % = 0.5/2 = 0.25

% posizioni ai centri delle sotto-celle: da Xmin+DX/2 a Xmax-DX/2
xp_vec1 = (Xmin + DX1/2) : DX1 : (Xmax1 - DX1/2);
yp_vec = (Ymin + DY/2) : DY : (Ymax - DY/2);


ppc_x2 = 36;            % particelle per cella in x
DX2 = hx / ppc_x2;      % = 0.5/2 = 0.25
xp_vec2 = (Xmax1 + DX2/2) : DX2 : (Xmax2 - DX2/2);

% ppc_y2 = 3;            % particelle per cella in y
% DY2 = hy / ppc_y2;      % = 0.5/2 = 0.25
% yp_vec2 = (Ymin + DY2/2) : DY2 : (Ymax - DY2/2);

% Raffinamento solo in x per il caso di dambreak
[xp1, yp1] = meshgrid (xp_vec1, yp_vec);
[xp2, yp2] = meshgrid (xp_vec2, yp_vec);


%hp = interp2 (X, Y, h, xp, yp, 'spline');
hp1 = 5.*ones(size(xp1));
hp1 = hp1(:);
xp1 = xp1(:);
yp1 = yp1(:);

hp2=5.* ones(size(xp2));
hp2=hp2(:);
xp2=xp2(:);
yp2=yp2(:);

hp=[hp1;hp2];
xp=[xp1;xp2];
yp=[yp1;yp2];
% hzero = find (hp <= 1);
% hp(hzero) = [];
% xp(hzero) = [];
% yp(hzero) = [];

immagine_out = uint16(Z);
imwrite (immagine_out, "sfondo.tif")

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%



% Zz        = double (Z);
% [gx, gy]  = gradient (Zz);
% 
% Z    = Zz(:);
% dZdx = gx(:);
% dZdy = gy(:);
% 

% figure()
% mesh(X, Y, Zz)
axis equal

hold on
scatter3(xp(:),yp(:),hp(:))


%% Constants
g     = 9.81;
xi    = 200;
vis   = 50;
ty    = 2000;
T     = 4;

%% Material point quantities initialization
nmp1   = numel(xp1); 
nmp2   = numel(xp2);
nmp=nmp1+nmp2;

rhosy = 1000.0;
DXp = [DX1 * ones(nmp1, 1); DX2 * ones(nmp2, 1)];   % same order as xp = [xp1; xp2]
Mp  = rhosy * hp .* DXp * DY;
Vp    = Mp./rhosy;
Ap    = DXp * DY;
BINGHAM = 0.0;
FRICTION = 0.0;
CFL = 0.09;
BC_FLAG = 1.0;

momp  = zeros (nmp,2);
vp    = zeros (nmp,2);

Fb(:,1) = zeros (nmp,1);
Fb(:,2) = zeros (nmp,1);

%%
DATA = struct (...
	   "x", xp, ...
	   "y", yp, ...
	   "Mp", Mp, ...
	   "Ap", Ap, ...
	   "vpx", vp(:,1), ...
	   "vpy", vp(:,2), ...
	   "nx", nelex, ...% only num cols
	   "ny", neley, ...% only num rows
        "px", px,...
       "py", py, ...
       "rx", rx,...
       "ry", ry, ...
	   "hx", hx, ...
	   "hy", hy, ...
	   "hp", hp, ...
	   "mom_px", momp(:,1), ...
	   "mom_py", momp(:,2), ...
	   "g", g, ...
	   "T", T, ...
	   "xi", xi, ...
	   "vis", vis, ...
	   "ty", ty, ...
	   "rho", rhosy, ...
	   "Vp", Vp, ...
	   "Z", Z, ...
	   "dZdx", dZdx,...
	   "dZdy", dZdy,...
     "BINGHAM_ON", BINGHAM,...
     "FRICTION_ON", FRICTION,...
     "CFL", CFL,...
     "BC_FLAG",BC_FLAG...
	 );
json = jsonencode(DATA);

FID = fopen("DATA.json","w");
fprintf(FID,json);
fclose(FID);









