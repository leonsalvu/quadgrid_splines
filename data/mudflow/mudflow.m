% Mudflow Bsplines
% Remark: change the number of repetitions and number of values when
% changing degree

clear;
close all;
clc;

%% Griglia

px=3;% Grado x
py=3;% Grado y
rx=2;% Regolarità x
ry=2;% Regolarità y


neley = 3*20;% Numero di intervalli y
nelex = 3*150;

y = linspace (0, 20, neley+1);
x = linspace (0, 150, nelex+1);
hx = 150/nelex;   % = 1.0
hy = 20/neley;    % = 1.0

num_dof_x=((nelex - 1) * (px - rx) + (px + 1));
num_dof_y=((neley - 1) * (py - ry) + (py + 1));
num_global_nodes = ((nelex - 1) * (px - rx) + (px + 1))*((neley - 1) * (py - ry) + (py + 1));

% Per grado p servono p-1 condiz di interpolazione da aggiungere
x_val=[x(1) (x(1)+x(2))/2 x(2:end-1) (x(end-1)+x(end))/2 x(end)];
y_val=[y(1) (y(1)+y(2))/2 y(2:end-1) (y(end-1)+y(end))/2 y(end)];


x_nodes=[x(1) x(1) x(1) x x(end) x(end) x(end)];
y_nodes=[y(1) y(1) y(1) y y(end) y(end) y(end)];


[X, Y] = meshgrid (x_val, y_val);

%% Fondo Z(x,y)
Z = 60 - (1/3)*X + 30*exp(-((X-50).^2)/20 - ((Y-10).^2)/20);

Z_spline=spapi({y_nodes,x_nodes},{y_val,x_val},Z);
Z_coeff=squeeze(Z_spline.coefs);

%% Gradiente fisico del fondo (spaziatura hx, hy)
% [gx, gy] = gradient (Z, hx, hy);

%% Regione iniziale occupata
Xmin = 0; Xmax = 20;
Ymin = 0; Ymax = 20;

%% Particelle: 4 ppc = 2x2 per cella, centrate nelle sotto-celle
ppc_x = 2;
ppc_y = 2;
DX = hx / ppc_x;   % = 0.5
DY = hy / ppc_y;   % = 0.5

xp_vec = (Xmin + DX/2) : DX : (Xmax - DX/2);
yp_vec = (Ymin + DY/2) : DY : (Ymax - DY/2);
[xp, yp] = meshgrid (xp_vec, yp_vec);

%% Altezza iniziale h(x,0) = 60 - Z(x,y)  con h >= 0
hp = 60 - (60 - (1/3)*xp + 30*exp(-((xp-50).^2)/20 - ((yp-10).^2)/20));

% clamp: l'altezza non puo' essere negativa
hp = max(hp, 0);

hp = hp(:);
xp = xp(:);
yp = yp(:);

% rimuovi particelle con h <= 0
hzero = find(hp <= 0);
hp(hzero) = [];
xp(hzero) = [];
yp(hzero) = [];

%% Visualizzazione
figure()
surf(X, Y, Z)
title('Fondo Z(x,y)')
xlabel('x'); ylabel('y'); zlabel('Z')
axis equal
colorbar
hold on
scatter3(xp(:), yp(:), hp(:) + interp2(X, Y, Z, xp(:), yp(:), 'linear'), 5, 'r', 'filled')

%% Costanti fisiche
g        = 9.81;
xi       = 200;
vis      = 50;
ty       = 2000;
T        = 6.0;
rhosy    = 1200.0;    % densita' mudflow
BINGHAM  = 0.0;
FRICTION = 0.0;
CFL      = 0.001;
BC_FLAG  = 1.0;

%% Inizializzazione particelle
nmp  = numel(xp);
Msys = sum(hp * DX * DY * rhosy);
Mp   = Msys/nmp * ones(nmp, 1);
Vp   = Mp ./ rhosy;
Ap   = Vp ./ hp;
vp   = zeros(nmp, 2);
momp = zeros(nmp, 2);

Fb = zeros(nmp, 2);

%% Vettori nodali per Z e gradiente
Zv    = Z_coeff(:);
res=(size(Zv) == num_global_nodes)
% dZdxv = gx(:);
% dZdyv = gy(:);

%% Riepilogo a schermo
fprintf('hx = %g, hy = %g\n', hx, hy);
fprintf('DX = %g, DY = %g  ->  %g x %g ppc (interi)\n', DX, DY, hx/DX, hy/DY);
fprintf('nmp = %d particelle\n', nmp);
fprintf('Ap iniziale = %g\n', mean(Ap));
fprintf('Msys = %g kg\n', Msys);

%% Struttura dati e JSON
DATA = struct (...
    "x",          xp,       ...
    "y",          yp,       ...
    "px",         px,       ...
    "py",         py,       ...
    "rx",         rx,       ...
    "ry",         ry,       ...
    "Mp",         Mp,       ...
    "Ap",         Ap,       ...
    "vpx",        vp(:,1),  ...
    "vpy",        vp(:,2),  ...
    "nx",        nelex,    ...
    "ny",        neley,    ...
    "hx",         hx,       ...
    "hy",         hy,       ...
    "hp",         hp,       ...
    "mom_px",     momp(:,1),...
    "mom_py",     momp(:,2),...
    "g",          g,        ...
    "T",          T,        ...
    "xi",         xi,       ...
    "vis",        vis,      ...
    "ty",         ty,       ...
    "rho",        rhosy,    ...
    "Vp",         Vp,       ...
    "Z",          Zv,       ...%     "dZdx",       dZdxv,    ...
    "BINGHAM_ON", BINGHAM,  ...%     "dZdy",       dZdyv,    ...
    "FRICTION_ON",FRICTION, ...
    "CFL",        CFL,      ...
    "BC_FLAG",    BC_FLAG   ...
);

json = jsonencode(DATA);

FID = fopen("DATA.json", "w");
fprintf(FID, json);
fclose(FID);