% Slide Bsplines
% Remark: change the number of repetitions and number of values when
% changing degree


clear all;
close all;
clc;



px=3;% Grado x
py=3;% Grado y
rx=2;% Regolarità x
ry=2;% Regolarità y


nelex = 250;   
neley = 50;    

Lx = 50.0;
Ly = 10.0;

hx = Lx / nelex;   
hy = Ly / neley;  

num_dof_x=((nelex - 1) * (px - rx) + (px + 1));
num_dof_y=((neley - 1) * (py - ry) + (py + 1));
num_global_nodes = ((nelex - 1) * (px - rx) + (px + 1))*((neley - 1) * (py - ry) + (py + 1));

x = linspace(0, Lx, nelex+1);
y = linspace(0, Ly, neley+1);

% Per grado p servono p-1 condiz di interpolazione da aggiungere affinché
% la spline posssa essere unicamente definita
x_val=[x(1) (x(1)+x(2))/2 x(2:end-1) (x(end-1)+x(end))/2 x(end)];
y_val=[y(1) (y(1)+y(2))/2 y(2:end-1) (y(end-1)+y(end))/2 y(end)];


x_nodes=[x(1) x(1) x(1) x x(end) x(end) x(end)];
y_nodes=[y(1) y(1) y(1) y y(end) y(end) y(end)];


[X, Y] = meshgrid (x_val, y_val);


theta   = 10.0 * pi / 180.0;   
x_break = 20.0;                 
Z_break = 0.0;                  


Z = zeros(size(X));
mask_slope = (X <= x_break);
Z(mask_slope)  = (x_break - X(mask_slope)) * tan(theta);
Z(~mask_slope) = 0.0;




Z_spline=spapi({y_nodes,x_nodes},{y_val,x_val},Z);
Z_coeff=squeeze(Z_spline.coefs);




% [gx, gy] = gradient(Z, hx, hy);

Xmin_p = 0.5;  Xmax_p = 2.0;
Ymin_p = 0.0;  Ymax_p = 10.0;


ppc_x = 3;
ppc_y = 3;
DX = hx / ppc_x;   
DY = hy / ppc_y;   

xp_vec = (Xmin_p + DX/2) : DX : (Xmax_p - DX/2);
yp_vec = (Ymin_p + DY/2) : DY : (Ymax_p - DY/2);
[xp, yp] = meshgrid(xp_vec, yp_vec);


h0 = 0.1;   



hp = h0 * ones(size(xp));
hp = hp(:);
xp = xp(:);
yp = yp(:);


hzero = find(hp <= 0);
hp(hzero) = [];
xp(hzero) = [];
yp(hzero) = [];


g        = 9.81;
rhosy    = 2500.0;    % kg/m^3
xi       = 200;
vis      = 300;
ty       = 0.0;
T        = 7.0;       
BINGHAM  = 0.0;       % no Bingham
FRICTION = 0.0;       % no attrito
CFL      = 0.001;
BC_FLAG  = 1.0;


nmp  = numel(xp);
Msys = sum(hp * DX * DY * rhosy);
Mp   = Msys/nmp * ones(nmp, 1);
Vp   = Mp ./ rhosy;
Ap   = Vp ./ hp;
vp   = zeros(nmp, 2);
momp = zeros(nmp, 2);

Fb = zeros(nmp, 2);


Zv    = Z_coeff(:);
% dZdxv = gx(:);
% dZdyv = gy(:);


fprintf('=== SLIDING TEST CASE ===\n');
fprintf('Dominio:    [0,%g] x [0,%g] m\n', Lx, Ly);
fprintf('Griglia:    %d x %d elementi, hx=hy=%g m\n', nelex, neley, hx);
fprintf('Pendio:     theta = %g deg, sin(theta) = %g\n', theta*180/pi, sin(theta));
fprintf('Raccordo:   x_break = %g m, Z_break = %g m\n', x_break, Z_break);
fprintf('Particelle: DX=DY=%g m, %g x %g ppc (interi)\n', DX, hx/DX, hy/DY);
fprintf('nmp         = %d\n', nmp);
fprintf('h0          = %g m (spessore verticale uniforme)\n', h0);
fprintf('Ap iniziale = %g m^2\n', Ap(1));
fprintf('Msys        = %g kg\n', Msys);
fprintf('\n--- Soluzione analitica attesa ---\n');
a_slope   = g * sin(theta);
fprintf('Accelerazione sul pendio:  a = g*sin(theta) = %g m/s^2\n', a_slope);
t_break   = sqrt(2*(x_break - Xmax_p) / a_slope);
v_break   = a_slope * t_break;
fprintf('Il fronte raggiunge x_break in t = %g s con v = %g m/s\n', t_break, v_break);
fprintf('Sul piano il fronte prosegue a v = %g m/s (costante)\n', v_break);


figure()
surf(X, Y, Z, 'FaceAlpha', 0.5)
hold on
scatter3(xp(:), yp(:), interp2(X, Y, Z, xp(:), yp(:), 'linear') + hp(:), ...
         10, hp(:), 'filled')
colorbar
title('Fondo Z(x,y) e distribuzione particelle iniziale')
xlabel('x [m]'); ylabel('y [m]'); zlabel('Z [m]')
axis equal
view(45, 30)


DATA = struct (...
    "x",          xp,       ...
    "y",          yp,       ...
    "Mp",         Mp,       ...
    "Ap",         Ap,       ...
    "vpx",        vp(:,1),  ...
    "vpy",        vp(:,2),  ...
    "nx",        nelex,    ...
    "ny",        neley,    ...
    "hx",         hx,       ...
    "hy",         hy,       ...
    "px",         px,       ...
    "py",         py,       ...
    "rx",         rx,       ...
    "ry",         ry,       ...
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

fprintf('\nDATA.json scritto.\n');