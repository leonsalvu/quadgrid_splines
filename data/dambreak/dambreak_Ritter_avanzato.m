
% dambreak2.m: same case as dambreak.m, but the particles start from Ritter's exact
% dam-break solution at time t0 > 0 instead of the dam at rest.
% The columns are first defined at rest (dam at rest, spacing DX1 for x < Xref and DX2 for
% Xref < x < x0), so each column carries the water volume V_j = h0*DX_j (per unit width).
% At t0 each column is placed at the centroid of its exact slice (the portion of water with
% the same cumulative volume counted from the tip), with the slice mean velocity and the
% slice mean depth. With ppc_x1 = ppc_x2 the spacing is uniform.
% Simulated time t corresponds to the physical time t + t0 (T below is shifted).

clear;
close all;

% Number of intervals
neley = 60;
nelex = 200;

% Order
px=2;
py=2;
% Regularity
rx=1;
ry=1;

Xmax=100;
Ymax=30;

hx = Xmax/nelex;
hy = Ymax/neley;

num_global_nodes = ((nelex - 1) * (px - rx) + (px + 1))*((neley - 1) * (py - ry) + (py + 1));

% Remark works this way, without splines interpolation, only because it's constant
Z =ones(num_global_nodes,1);
dZdx=zeros(num_global_nodes,1);
dZdy=zeros(num_global_nodes,1);

%% Constants
g     = 9.81;
xi    = 200;
vis   = 50;
ty    = 2000;
rhosy = 1000.0;

%% Ritter initial state parameters
t0   = 0.2;            % [s] start time of the simulation in physical time
h0   = 5;              % initial water depth behind the dam
Xmin = 0;              % back wall
x0   = 50;             % dam position (end of the water at rest)
Ymin = 0;
T    = 5 ;             % simulated duration, not endtime

%% Particles at rest, used to define the columns (two zones in x, same spacing in y)
Xref   = 48;           % start of the refined zone near the dam (must be a multiple of hx)
ppc_x1 = 3;            % particles per cell in x for Xmin < x < Xref
ppc_x2 = 20;           % particles per cell in x for Xref < x < x0
ppc_y  = 2;            % particles per cell in y
DX1 = hx / ppc_x1;
DX2 = hx / ppc_x2;
DY  = hy / ppc_y;

xp_vec1 = (Xmin + DX1/2) : DX1 : (Xref - DX1/2);
xp_vec2 = (Xref + DX2/2) : DX2 : (x0 - DX2/2);
yp_vec  = (Ymin + DY/2) : DY : (Ymax - DY/2);
assert (abs (Xref/hx - round (Xref/hx)) < 1e-12);
assert (numel (xp_vec1) == round ((Xref - Xmin) / DX1));
assert (numel (xp_vec2) == round ((x0 - Xref) / DX2));
assert (numel (yp_vec) == round ((Ymax - Ymin) / DY));

ncol1 = numel (xp_vec1);
ncol2 = numel (xp_vec2);
ncol  = ncol1 + ncol2;      % particle columns, ordered from the back (x = Xmin) to the dam
nrow  = numel (yp_vec);     % particles per column
nmp   = ncol * nrow;
DXcol = [DX1 * ones(ncol1, 1); DX2 * ones(ncol2, 1)];   % spacing of each column at rest

%% Exact slices of Ritter's solution at t0
% Counting the volume W (per unit width) from the tip, column j from the front carries
% W in [W_(j-1), W_j] (W_j = sum of V over the first j columns). Inside the rarefaction fan (W <= Wfan) the position of a given W is
% x = x0 + t0*(2*c0 - s) with s = (27 g W / t0)^(1/3), depth h = s^2/(9g),
% velocity u = 2*c0 - 2*s/3. Behind the fan the water is at rest with depth h0.
c0   = sqrt (g * h0);
Vcol = h0 * DXcol;              % water volume per unit width carried by each column
Vtip = flipud (Vcol);           % the same, counted from the tip (slice 1 = front column)
W    = [0; cumsum(Vtip)];       % cumulative volume from the tip, at the slice edges
Wfan = t0 * c0^3 / g;           % volume inside the fan
xr   = x0 - c0 * t0;            % rear edge of the fan

inFan = W <= Wfan;
s  = (27 * g * min (W, Wfan) / t0).^(1/3);               % capped at the fan edge (s = 3 c0)
xe = x0 + t0 * (2*c0 - s);                               % x of the slice edges in the fan
xe(~inFan) = xr - (W(~inFan) - Wfan) / h0;               % edges in the water at rest
P  = t0/(9*g) * (2*c0*s.^3/3 - s.^4/6);                  % momentum from the tip (u = 0 at rest)
Q  = t0/(9*g) * ((x0 + 2*c0*t0)*s.^3/3 - t0*s.^4/4);     % first moment of x from the tip
Q(~inFan) = Q(~inFan) + h0 * (xr^2 - xe(~inFan).^2) / 2;

% per slice, counted from the tip; the columns are ordered from the back: flip
xc   = flipud (diff (Q) ./ Vtip);                        % slice centroids
uc   = flipud (diff (P) ./ Vtip);                        % slice mean velocities
hcol = flipud (Vtip ./ (xe(1:end-1) - xe(2:end)));       % slice mean depths

% checks: total volume, ordering, centroids inside their slices
len = flipud (xe(1:end-1) - xe(2:end));
assert (abs (sum (hcol .* len) - h0 * (x0 - Xmin)) < 1e-8 * h0 * (x0 - Xmin));
assert (all (diff (xc) > 0));
assert (all (xc >= flipud (xe(2:end))) && all (xc <= flipud (xe(1:end-1))));

%% Particle arrays: same layout as meshgrid([xp_vec1, xp_vec2], yp_vec)(:),
%% i.e. all rows of column 1, then all rows of column 2, ...
xp = kron (xc,   ones (nrow, 1));
yp = repmat (yp_vec(:), ncol, 1);
hp = kron (hcol, ones (nrow, 1));
vp = [zeros(nmp,1), zeros(nmp,1)];                  %[kron(uc, ones (nrow, 1)), zeros(nmp, 1)];

%% Material point quantities initialization
Mp   = rhosy * kron (Vcol, ones (nrow, 1)) * DY;   % same masses as the dam at rest (h0*DX_j*DY*rho)
Vp   = Mp ./ rhosy;
Ap   = Vp ./ hp;                               % = slice length * DY
momp = [Mp .* vp(:,1), Mp .* vp(:,2)];

BINGHAM = 0.0;
FRICTION = 0.0;
CFL = 0.09;
BC_FLAG = 1.0;

Fb(:,1) = zeros (nmp,1);
Fb(:,2) = zeros (nmp,1);

fprintf ("t0 = %g s: front column x = %.3f m, u = %.3f m/s, h = %.3f m; %d columns (%d + %d), %d particles\n", ...
         t0, xc(end), uc(end), hcol(end), ncol, ncol1, ncol2, nmp);

immagine_out = uint16(Z);
imwrite (immagine_out, "sfondo.tif")

figure ()
plot (xc, hcol, '.')
hold on
xx = linspace (xr, x0 + 2*c0*t0, 400);
plot (xx, (2*c0 - (xx - x0)/t0).^2 / (9*g), 'k-')
xlabel ('x'); ylabel ('h'); title (sprintf ('initial state at t0 = %g s', t0))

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
