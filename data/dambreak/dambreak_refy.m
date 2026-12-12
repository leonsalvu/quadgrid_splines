
clear;
close all;

% Number of intervals
neley = 10; %60;
nelex = 100; %200;

% Order
px=2;
py=2;
% Regularity
rx=1;
ry=1;

Xlim=100;%100
Ylim=10;%30

hx = Xlim/nelex;
hy = Ylim/neley;

num_global_nodes = ((nelex - 1) * (px - rx) + (px + 1))*((neley - 1) * (py - ry) + (py + 1));


% Remark works this way, without splines interpolation, only because it's constant
Z =ones(num_global_nodes,1);
dZdx=zeros(num_global_nodes,1);
dZdy=zeros(num_global_nodes,1);

%% Particle regions
% Region i in x spans [X_bnd(i), X_bnd(i+1)] and has ppc_x(i) particles per cell in x.
% Region j in y spans [Y_bnd(j), Y_bnd(j+1)] and has ppc_y(j) particles per cell in y.
% The particle blocks are the tensor product of the x and y regions.
X_bnd = [0, 40, 48, 52];        % Xmin, Xmax1, Xmax2
ppc_x = [3, 15, 25];            % one value per x region

Y_bnd = [0, 1, 9, 10];      % Ymin, Ymax1, Ymax2, Ymax3 (= Ylim)
ppc_y = [10, 2, 10];          % one value per y region

% Centres of the sub-cells of size D in [a, b]: from a+D/2 to b-D/2.
% The count is computed explicitly so floating-point rounding in the colon
% operator cannot drop the last particle.
centres = @(a, b, D) a + D * ((1:round((b - a) / D)) - 0.5);

xp  = [];
yp  = [];
DXp = [];
DYp = [];
for i = 1:numel(ppc_x)
  DX = hx / ppc_x(i);
  nx = (X_bnd(i+1) - X_bnd(i)) / DX;
  if abs(nx - round(nx)) > 1e-9
    error("x region %d: width is not a multiple of hx/ppc_x", i);
  end
  xv = centres(X_bnd(i), X_bnd(i+1), DX);

  for j = 1:numel(ppc_y)
    DY = hy / ppc_y(j);
    ny = (Y_bnd(j+1) - Y_bnd(j)) / DY;
    if abs(ny - round(ny)) > 1e-9
      error("y region %d: width is not a multiple of hy/ppc_y", j);
    end
    yv = centres(Y_bnd(j), Y_bnd(j+1), DY);

    [xx, yy] = meshgrid(xv, yv);
    xp  = [xp;  xx(:)];
    yp  = [yp;  yy(:)];
    DXp = [DXp; DX * ones(numel(xx), 1)];
    DYp = [DYp; DY * ones(numel(xx), 1)];
  end
end

% Order particles column by column: increasing x, and increasing y within
% each column (the y regions are otherwise stored as separate blocks).
% Within an x region all y blocks share the same xv, so ties in x are exact.
[~, idx] = sortrows([xp, yp]);
xp  = xp(idx);
yp  = yp(idx);
DXp = DXp(idx);
DYp = DYp(idx);

%hp = interp2 (X, Y, h, xp, yp, 'spline');
hp = 5 .* ones(size(xp));

immagine_out = uint16(Z);
imwrite (immagine_out, "sfondo.tif")

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

axis equal

hold on
scatter3(xp(:),yp(:),hp(:))


%% Constants
g     = 9.81;
xi    = 200;
vis   = 50;
ty    = 2000;
T     = 5;

%% Material point quantities initialization
nmp   = numel(xp);

rhosy = 1000.0;
Ap    = DXp .* DYp;          % same order as xp, yp
Mp    = rhosy * hp .* Ap;
Vp    = Mp./rhosy;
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
