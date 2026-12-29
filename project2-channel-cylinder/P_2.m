% Converted from MATLAB Live Script (P_2.mlx) to plain .m for readability on GitHub.
% Computational Fluid Dynamics – Project 2
% steady state flow in a 2-D channel containing a cylinder  
% Mohammad Ghorbanpour
clc; clear; close all;      
L = 0.100;
H = 0.100;
U0 = 1.0;
R = 0.02;       
Nx1 = 91;
Ny1 = 31;
Nx2 = Ny1;
Ny2 = 71; 
theta = linspace(pi, pi/2, Ny1);
x_cyl = L + R*cos(theta); 
y_cyl = R*sin(theta);
t1 = linspace(0, 1, Nx1);
x_zone1 = (L-R) * 0.5 * (1 - cos(pi * t1)); 
t2 = linspace(0, 1, Ny2);
y_zone2 = R + (H-R) * 0.5 * (1 - cos(pi * t2));
x_dist = [x_zone1(1:end-1), x_cyl]; 
Nx = length(x_dist);
y_dist = [y_cyl, y_zone2(2:end)]; 
Ny = length(y_dist);
[X, Y] = ndgrid(x_dist, y_dist); 
cylinder = false(Nx, Ny);
Wall = false(Nx, Ny);  
start_i = Nx - Nx2 + 1;
for k = 1:Ny1
i = start_i + k - 1;
j = k;
Wall(i,j) = true;
end
for i = 1:Nx
for j = 1:Ny
if ~Wall(i,j) && ((X(i,j) - L)^2 + Y(i,j)^2 < R^2)
cylinder(i,j) = true;
end
end
end  
psi = U0*Y;
zeta = zeros(Nx,Ny);
p = zeros(Nx,Ny);
u = zeros(Nx,Ny);  
v = zeros(Nx,Ny);
plot(X, Y, Color="black");
hold on; 
plot(X', Y', Color="black"); 
thetaplot = linspace(pi/2, pi, 100);
plot(L + R*cos(thetaplot), R*sin(thetaplot), 'b-');
plot(X(Wall), Y(Wall), 'ro', 'MarkerFaceColor', 'r');
plot(X(cylinder), Y(cylinder), 'y.');
title('Full Domain Mesh ');
xlabel('x (m)'); 
ylabel('y (m)');
dx = diff(x_dist); 
dy = diff(y_dist); 
ax = zeros(Nx, Ny);
bx = zeros(Nx, Ny);
cx = zeros(Nx, Ny); 
ay = zeros(Nx, Ny);
by = zeros(Nx, Ny);
cy = zeros(Nx, Ny); 
for i = 2:Nx-1
for j = 2:Ny-1 
% Dxx(f) = axf(i-1,j) + bxf(i,j) + cxf(i+1,j)
ax(i,j) =  2 / (dx(i-1) * (dx(i-1) + dx(i)));
bx(i,j) = -2 / (dx(i-1) * dx(i));
cx(i,j) =  2 / (dx(i) * (dx(i-1) + dx(i)));
% Dyy(f) = ayf(i,j-1) + byf(i,j) + cyf(i,j+1) 
ay(i,j) =  2 / (dy(j-1) * (dy(j-1) + dy(j)));
by(i,j) = -2 / (dy(j-1) * dy(j));
cy(i,j) =  2 / (dy(j) * (dy(j-1) + dy(j)));
end
end
Cxm = zeros(Nx,1); Cx0 = zeros(Nx,1); Cxp = zeros(Nx,1);
for i = 2:Nx-1
denom_x = dx(i)*dx(i-1)*(dx(i) + dx(i-1));
Cxm(i) = -dx(i)^2 / denom_x;
Cx0(i) =  (dx(i)^2 - dx(i-1)^2) / denom_x;
Cxp(i) =  dx(i-1)^2 / denom_x;
end
Cym = zeros(Ny,1); Cy0 = zeros(Ny,1); Cyp = zeros(Ny,1);
for j = 2:Ny-1
denom_y = dy(j)*dy(j-1)*(dy(j) + dy(j-1));
Cym(j) = -dy(j)^2 / denom_y;
Cy0(j) =  (dy(j)^2 - dy(j-1)^2) / denom_y;
Cyp(j) =  dy(j-1)^2 / denom_y;
end
% Boundary Conditions
% psi
psi(1, :) = U0 * Y(1, :);  
psi(:, end) = U0 * H;        
psi(:, 1) = 0.0;       
CD = ~(Wall(Nx,:) | cylinder(Nx,:));
A_CD = (2*dx(Nx-1) + dx(Nx-2)) / (dx(Nx-1) * (dx(Nx-1) + dx(Nx-2)));
B_CD = (dx(Nx-1) + dx(Nx-2))   / (dx(Nx-1) * dx(Nx-2));
C_CD =  dx(Nx-1)  / (dx(Nx-2) * (dx(Nx-1) + dx(Nx-2)));
for j = 2:Ny-1
if ~CD(j)
continue;
end
psi(Nx,j) = (B_CD*psi(Nx-1,j)-C_CD*psi(Nx-2,j))/A_CD;
end
psi(Wall) = 0.0;             
psi(cylinder) = 0.0; 
% zeta
zeta(1,:) = 0; 
for i = 2:Nx-1
if Wall(i,end) || cylinder(i,end)
continue; 
end
zeta(i,end) = -2*(psi(i,end-1) - psi(i,end)) / dy(end)^2;
end
for i = 2:Nx-1
if Wall(i,1) || cylinder(i,1)
continue;
end
zeta(i,1) = -2*(psi(i,2)-psi(i,1))/dy(1)^2;
end 
for i = 3:Nx
for j = 1:Ny-2
if ~Wall(i,j)
continue;
end
Axcyl =  2/(dx(i-1)*(dx(i-1) + dx(i-2)));
Bxcyl = -2/(dx(i-1)*dx(i-2));
Cxcyl =  2/(dx(i-2)*(dx(i-1) + dx(i-2)));
Aycyl =  2/(dy(j)*(dy(j) + dy(j+1)));
Bycyl = -2/(dy(j)*dy(j+1));
Cycyl =  2/(dy(j+1)*(dy(j) + dy(j+1)));
Dxx_psicyl = Axcyl*psi(i,j) + Bxcyl*psi(i-1,j) + Cxcyl*psi(i-2,j);
Dyy_psicyl = Aycyl*psi(i,j) + Bycyl*psi(i,j+1) + Cycyl*psi(i,j+2);
zeta(i,j) = -(Dxx_psicyl + Dyy_psicyl);
end
end
zeta(end, CD) = (B_CD* zeta(end-1,CD) - ...
                 C_CD* zeta(end-2,CD))/A_CD;
zeta(Nx,Ny) = zeta(Nx,Ny-1);
zeta(cylinder) = 0;
% pressure
p(end, CD) = 0.0;
A_AB = (2*dx(1) + dx(2))/(dx(1)*(dx(1)+dx(2)));
B_AB = -(dx(1) + dx(2))/(dx(1)*dx(2));
C_AB = dx(1)/(dx(2)*(dx(1)+dx(2)));
A_AE = (2*dy(1) + dy(2)) / (dy(1)*(dy(1) + dy(2)));
B_AE = -(dy(1) + dy(2)) / (dy(1)*dy(2));
C_AE = dy(1) / (dy(2)*(dy(1) + dy(2)));
A_BC =(2*dy(end) + dy(end-1))/(dy(end)*(dy(end) + dy(end-1)));
B_BC = -(dy(end) + dy(end-1))/(dy(end)*dy(end-1));
C_BC = dy(end)/(dy(end-1)*(dy(end)+dy(end-1)));
for j = 1:Ny
p(1,j) = -(B_AB*p(2,j) + C_AB*p(3,j))/A_AB;
end
for i = 2:Nx-1
if Wall(i,1) || cylinder(i,1)
continue;
end
p(i,1) = -(B_AE*p(i,2) + C_AE*p(i,3))/A_AE;
end 
for i = 2:Nx-1       
p(i,Ny) = -(B_BC*p(i,Ny-1)+C_BC*p(i,Ny-2))/A_BC;
end
for i = 3:Nx
for j = 1:Ny-2
if ~Wall(i,j)
continue;
end
a1 =  (2*dx(i-1) + dx(i-2))/(dx(i-1)*(dx(i-1) + dx(i-2)));
b1 = -(dx(i-1) + dx(i-2))/(dx(i-1)*dx(i-2));
c1 =   dx(i-1)/ (dx(i-2)*(dx(i-1) + dx(i-2)));
d1 = -(2*dy(j) + dy(j+1)) / (dy(j)*(dy(j) + dy(j+1)));
e1 =  (dy(j) + dy(j+1))   / (dy(j)*dy(j+1));
f1 = - dy(j)/ (dy(j+1)*(dy(j) + dy(j+1)));
Ax =  2 / (dx(i-1)*(dx(i-1) + dx(i-2)));
Bx = -2 / (dx(i-1)*dx(i-2));
Cx =  2 / (dx(i-2)*(dx(i-1) + dx(i-2)));
Ay =  2 / (dy(j)*(dy(j) + dy(j+1)));
By = -2 / (dy(j)*dy(j+1));
Cy =  2 / (dy(j+1)*(dy(j) + dy(j+1)));
S0 = d1*psi(i,j) + e1*psi(i  ,j+1) + f1*psi(i,j+2);
S1 = d1*psi(i-1,j) + e1*psi(i-1,j+1) + f1*psi(i-1,j+2);
S2 = d1*psi(i-2,j) + e1*psi(i-2,j+1) + f1*psi(i-2,j+2);
Dxy = a1*S0 + b1*S1 + c1*S2;
Dxx = Ax*psi(i,j) + Bx*psi(i-1,j) + Cx*psi(i-2,j);
Dyy = Ay*psi(i,j) + By*psi(i,j+1) + Cy*psi(i,j+2);
RHS = Dxy^2 - Dxx*Dyy;
p(i,j) = (RHS - Bx*p(i-1,j) - Cx*p(i-2,j) ...
         - By*p(i,j+1) - Cy*p(i,j+2) ) / (Ax + Ay);
end
end
p(Nx,1)    = p(Nx,2);            
p(Nx,Ny)   = p(Nx,Ny-1);
p(cylinder) = 0; 
% Gauss Seidel
Re = 100;
tol = 1e-6;
iteration = 0;
tGS = tic;
t_psi = 0;
t_zeta = 0;
err = 1;
while err > tol
iteration = iteration + 1;
psi_old  = psi;
zeta_old = zeta;
p_old = p;
t1 = tic;
for i = 2:Nx - 1
for j = 2 : Ny - 1 
if Wall(i,j) || cylinder(i,j)
continue; 
end    
denom = -(bx(i,j) + by(i,j));
rhs = ax(i,j)*psi(i-1,j) + cx(i,j)*psi(i+1,j) + ...
      ay(i,j)*psi(i,j-1) + cy(i,j)*psi(i,j+1) + zeta(i,j);
psi(i,j) = rhs/denom;
end
end
t_psi = t_psi + toc(t1);
psi(1,:)= U0*Y(1,:);
psi(:,1)= 0.0;
psi(:,end)= U0*H; 
psi(Wall) = 0.0;
psi(cylinder) = 0.0; 
psi(end, CD) = (B_CD.*psi(end-1,CD) - ...
                C_CD.*psi(end-2,CD)) ./ A_CD;
if iteration > 10
zeta(1,:) = 0; 
for i = 2:Nx-1
if Wall(i,end) || cylinder(i,end)
continue; 
end
zeta(i,end) = -2*(psi(i,end-1) - psi(i,end)) / dy(end)^2;
end
for i = 2:Nx-1
if Wall(i,1) || cylinder(i,1)
continue;
end
zeta(i,1) = -2*(psi(i,2)-psi(i,1))/dy(1)^2;
end 
for i = 2:Nx
for j = 1:Ny-1
if Wall(i,j) 
zeta(i,j) = -(2*(psi(i,j+1) - psi(i,j)) / dy(j)^2 + 2*(psi(i-1,j) - psi(i,j)) / dx(i-1)^2);
end  
end
end
zeta(end, CD) = (B_CD* zeta(end-1,CD) - ...
                 C_CD* zeta(end-2,CD))/A_CD;
zeta(Nx,Ny) = zeta(Nx,Ny-1);
zeta(cylinder) = 0;
t2 = tic; 
for i = 2:Nx-1
for j = 2:Ny-1
if Wall(i,j) || cylinder(i,j)
continue
end
Dxpsi = (dx(i-1)^2*psi(i+1,j) + ...
        (dx(i)^2 - dx(i-1)^2)*psi(i,j) - ...
         dx(i)^2*psi(i-1,j)) / ...
        (dx(i)*dx(i-1)*(dx(i) + dx(i-1)));
Dypsi = (dy(j-1)^2*psi(i,j+1) + ...
        (dy(j)^2 - dy(j-1)^2)*psi(i,j) - ...
         dy(j)^2*psi(i,j-1)) / ...
        (dy(j)*dy(j-1)*(dy(j) + dy(j-1)));
diffusion = (ax(i,j)*zeta(i-1,j) + ...
             cx(i,j)*zeta(i+1,j) + ...
             ay(i,j)*zeta(i,j-1) + ...
             cy(i,j)*zeta(i,j+1))/Re;
convection = Dypsi*(Cxm(i)*zeta(i-1,j) +  Cxp(i)*zeta(i+1,j)) ...
           - Dxpsi*(Cym(j)*zeta(i,j-1) +  Cyp(j)*zeta(i,j+1));
denominator = Dypsi*Cx0(i) - Dxpsi*Cy0(j) ...
              - (bx(i,j)+by(i,j))/Re;
zeta(i,j) = (diffusion-convection)/denominator;
end
end
zeta(Nx,CD) = (B_CD*zeta(Nx-1,CD) - ...
               C_CD*zeta(Nx-2,CD))/A_CD;
zeta(Nx,Ny) = zeta(Nx,Ny-1);
zeta(1,:) = 0;
zeta(cylinder) = 0;
t_zeta = t_zeta + toc(t2); 
end
err_psi = max(abs(psi(:) - psi_old(:)))
err_zeta = max(abs(zeta(:) - zeta_old(:)))
err = max(err_psi, err_zeta);
if any(~isfinite(psi(:))) || any(~isfinite(zeta(:)))
    error('Solution diverged (NaN/Inf) at iteration %d.', iteration);
end
if mod(iteration,1000) == 0
fprintf('iteration=%d  error psi=%.3e\n error zeta=%.3e\n', iteration, err_psi,err_zeta);
end
end
fprintf('Zeta and Psi system resolved successfully in %d iterations!\n', iteration);
tol_p = 1e-6;      
err_p = 1;
iter_p = 0;
Source = zeros(Nx,Ny); 
for i = 2:Nx-1
for j = 2:Ny-1
if SolidMask(i,j) || SolidMask(i+1,j) || SolidMask(i-1,j) || SolidMask(i,j+1) || SolidMask(i,j-1) || ...
   SolidMask(i+1,j+1) || SolidMask(i+1,j-1) || SolidMask(i-1,j+1) || SolidMask(i-1,j-1)
continue;
end
dxminus = X(i,j) - X(i-1,j);  dxplus = X(i+1,j) - X(i,j);
dyminus = Y(i,j) - Y(i,j-1);  dyplus = Y(i,j+1) - Y(i,j);
Dxx_psi = ax(i,j)*psi(i-1,j) + bx(i,j)*psi(i,j) + cx(i,j)*psi(i+1,j);
Dyy_psi = ay(i,j)*psi(i,j-1) + by(i,j)*psi(i,j) + cy(i,j)*psi(i,j+1);
Xtotal = dxplus*dxminus*(dxplus+dxminus);
Ytotal = dyplus*dyminus*(dyplus+dyminus);
C1_1  =  (dxminus^2)*(dyminus^2);
C1_0  =  (dxminus^2)*(dyplus^2 - dyminus^2);
C1_m1 = -(dxminus^2)*(dyplus^2);
C0_1  =  (dxplus^2 - dxminus^2)*(dyminus^2);
C0_0  =  (dxplus^2 - dxminus^2)*(dyplus^2 - dyminus^2);
C0_m1 = -(dxplus^2 - dxminus^2)*(dyplus^2);
Cm1_1 = -(dxplus^2)*(dyminus^2);
Cm1_0 = -(dxplus^2)*(dyplus^2 - dyminus^2);
Cm1_m1=  (dxplus^2)*(dyplus^2);
DyDx_psi = (C1_1  * psi(i+1,j+1) + C1_0  * psi(i+1,j) + C1_m1 * psi(i+1,j-1) + ...
            C0_1  * psi(i,  j+1) + C0_0  * psi(i,  j) + C0_m1 * psi(i,  j-1) + ...
            Cm1_1 * psi(i-1,j+1) + Cm1_0 * psi(i-1,j) + Cm1_m1* psi(i-1,j-1) ) / (Xtotal*Ytotal);
Source(i,j) = (Dxx_psi*Dyy_psi) - (DyDx_psi)^2;    
end
end
for k = 1:numel(iW)
iw = iW(k); jw = jW(k);
if iw <= 2 || jw >= Ny-2, continue; end
if SolidMask(iw,  jw)   || SolidMask(iw,  jw+1) || SolidMask(iw,  jw+2) || ...
   SolidMask(iw-1,jw)   || SolidMask(iw-1,jw+1) || SolidMask(iw-1,jw+2) || ...
   SolidMask(iw-2,jw)   || SolidMask(iw-2,jw+1) || SolidMask(iw-2,jw+2)
continue;
end
h1 = X(iw, jw)   - X(iw-1, jw);
h2 = X(iw-1, jw) - X(iw-2, jw);
X_den = h1*h2*(h1+h2);
k1 = Y(iw, jw+1) - Y(iw, jw);
k2 = Y(iw, jw+2) - Y(iw, jw+1);
Y_den = k1*k2*(k1+k2);
psi_xx =  (2/(h1*(h1+h2))) * psi(iw, jw) ...
        + (-2/(h1*h2))      * psi(iw-1, jw) ...
        + (2/(h2*(h1+h2)))  * psi(iw-2, jw);
psi_yy =  (2/(k1*(k1+k2))) * psi(iw, jw) ...
        + (-2/(k1*k2))      * psi(iw, jw+1) ...
        + (2/(k2*(k1+k2)))  * psi(iw, jw+2);
cx0  =  h2*(2*h1 + h2);
cxm1 = -(h1 + h2)^2;
cxm2 =  h1^2;
cy0  = -k2*(2*k1 + k2);
cyp1 =  (k1 + k2)^2;
cyp2 = -k1^2;
TotalDen = X_den * Y_den;
psi_xy = ((cx0*cy0)   * psi(iw,   jw)   + (cx0*cyp1)  * psi(iw,   jw+1) + (cx0*cyp2)  * psi(iw,   jw+2) + ...
          (cxm1*cy0)  * psi(iw-1, jw)   + (cxm1*cyp1) * psi(iw-1, jw+1) + (cxm1*cyp2) * psi(iw-1, jw+2) + ...
          (cxm2*cy0)  * psi(iw-2, jw)   + (cxm2*cyp1) * psi(iw-2, jw+1) + (cxm2*cyp2) * psi(iw-2, jw+2)) / TotalDen;
Source(iw,jw) = psi_xx*psi_yy - psi_xy^2;   
end
t3 = tic;
while err_p > tol_p
iter_p = iter_p + 1;
p_old = p;    
for i = 2:Nx-1
for j = 2:Ny-1
if SolidMask(i,j) || SolidMask(i+1,j) || SolidMask(i-1,j) || SolidMask(i,j+1) || SolidMask(i,j-1)
continue;
end
denom_p = -(bx(i,j) + by(i,j));
rhs_p = ax(i,j)*p(i-1,j) + cx(i,j)*p(i+1,j) + ...
        ay(i,j)*p(i,j-1) + cy(i,j)*p(i,j+1) - Source(i,j);
p(i,j) = rhs_p / denom_p;
end
end
p(1, :) = (B_inlet * p(2, :) - C_inlet * p(3, :)) / A_inlet;
p(:, 1) = (B_bottom * p(:, 2) - C_bottom * p(:, 3)) / A_bottom;
p(:, end) = (B_top * p(:, end-1) - C_top * p(:, end-2)) / A_top;
p(end, CD) = 0.0; 
for k = 1:numel(iW)
iw = iW(k); jw = jW(k); 
if iw <= 3 || jw >= Ny-3, continue; end 
if SolidMask(iw-1,jw) || SolidMask(iw-2,jw) || SolidMask(iw-3,jw) || ...
SolidMask(iw, jw+1) || SolidMask(iw, jw+2) || SolidMask(iw, jw+3)
continue;
end  
dxminus1 = X(iw, jw)   - X(iw-1, jw);
dxminus2 = X(iw-1, jw) - X(iw-2, jw);
dxminus3 = X(iw-2, jw) - X(iw-3, jw); 
dx1 = dxminus1;
dx2 = dxminus1 + dxminus2;
dx3 = dxminus1 + dxminus2 + dxminus3; 
Bx = -2 * (dx2 + dx3) / (dx1 * (dx3 - dx1) * (dx2 - dx1));
Cx =  2 * (dx1 + dx3) / (dx2 * (dx3 - dx2) * (dx2 - dx1));
Dx = -2 * (dx1 + dx2) / (dx3 * (dx3 - dx2) * (dx3 - dx1));
Ax = -(Bx + Cx + Dx);
dyplus1 = Y(iw, jw+1) - Y(iw, jw);
dyplus2 = Y(iw, jw+2) - Y(iw, jw+1);
dyplus3 = Y(iw, jw+3) - Y(iw, jw+2);
dy1 = dyplus1;
dy2 = dyplus1 + dyplus2;
dy3 = dyplus1 + dyplus2 + dyplus3; 
By = -2 * (dy2 + dy3) / (dy1 * (dy3 - dy1) * (dy2 - dy1));
Cy =  2 * (dy1 + dy3) / (dy2 * (dy3 - dy2) * (dy2 - dy1));
Dy = -2 * (dy1 + dy2) / (dy3 * (dy3 - dy2) * (dy3 - dy1));
Ay = -(By + Cy + Dy);
term_X = -(Bx * p(iw-1, jw) + Cx * p(iw-2, jw) + Dx * p(iw-3, jw));
term_Y = -(By * p(iw, jw+1) + Cy * p(iw, jw+2) + Dy * p(iw, jw+3)); 
p_GS_wall = (term_X + term_Y + Source(iw, jw)) / (Ax + Ay);
p(iw, jw) = p_GS_wall;
end
p(SolidMask & ~Wall) = 0.0; 
err_p = max(abs(p(:) - p_old(:)));    
if mod(iter_p, 1000) == 0
fprintf('Pressure Sub-Iter=%d  Residual=%.3e\n', iter_p, err_p);
end
end
t_p = toc(t3);
fprintf('Pressure system resolved successfully in %d iterations!\n', iter_p);
tAll = toc(tGS);
fprintf('\nTotal time = %.4f s\n', tAll);
fprintf('psi time   = %.4f s\n', t_psi);
fprintf('zeta time  = %.4f s\n', t_zeta);    
fprintf('p time  = %.4f s\n', t_p);    
for i = 1:Nx
for j = 1:Ny
if SolidMask(i,j) 
continue
end 
if j>=2 && j<=Ny-1 && ~SolidMask(i,j-1) && ~SolidMask(i,j+1)
dym = Y(i,j) - Y(i,j-1); dyp = Y(i,j+1) - Y(i,j);
ay1 = -dyp / (dym*(dym+dyp)); by1 = (dyp-dym) / (dym*dyp); cy1 = dym / (dyp*(dym+dyp));
dpsidy = ay1*psi(i,j-1) + by1*psi(i,j) + cy1*psi(i,j+1);
elseif j<=Ny-2 && ~SolidMask(i,j+1) && ~SolidMask(i,j+2)
h1 = Y(i,j+1) - Y(i,j); h2 = Y(i,j+2) - Y(i,j+1);
A = -(2*h1 + h2) / (h1*(h1+h2)); B = (h1 + h2) / (h1*h2); C = -h1 / (h2*(h1+h2));
dpsidy = A*psi(i,j) + B*psi(i,j+1) + C*psi(i,j+2);
elseif j>=3 && ~SolidMask(i,j-1) && ~SolidMask(i,j-2)
h1 = Y(i,j) - Y(i,j-1); h2 = Y(i,j-1) - Y(i,j-2);
A = (2*h1 + h2) / (h1*(h1+h2)); B = -(h1 + h2) / (h1*h2); C = h1 / (h2*(h1+h2));
dpsidy = A*psi(i,j) + B*psi(i,j-1) + C*psi(i,j-2);
else
dpsidy = 0;
end
if i>=2 && i<=Nx-1 && ~SolidMask(i-1,j) && ~SolidMask(i+1,j)
dxm = X(i,j) - X(i-1,j); dxp = X(i+1,j) - X(i,j);
ax1 = -dxp / (dxm*(dxm+dxp)); bx1 = (dxp-dxm) / (dxm*dxp); cx1 = dxm / (dxp*(dxm+dxp));
dpsidx = ax1*psi(i-1,j) + bx1*psi(i,j) + cx1*psi(i+1,j);
elseif i<=Nx-2 && ~SolidMask(i+1,j) && ~SolidMask(i+2,j)
h1 = X(i+1,j) - X(i,j); h2 = X(i+2,j) - X(i+1,j);
A = -(2*h1 + h2) / (h1*(h1+h2)); B = (h1 + h2) / (h1*h2); C = -h1 / (h2*(h1+h2));
dpsidx = A*psi(i,j) + B*psi(i+1,j) + C*psi(i+2,j);
elseif i>=3 && ~SolidMask(i-1,j) && ~SolidMask(i-2,j)
h1 = X(i,j) - X(i-1,j); h2 = X(i-1,j) - X(i-2,j);
A = (2*h1 + h2) / (h1*(h1+h2)); B = -(h1 + h2) / (h1*h2); C = h1 / (h2*(h1+h2));
dpsidx = A*psi(i,j) + B*psi(i-1,j) + C*psi(i-2,j);
else
dpsidx = 0;
end
u(i,j) =  dpsidy;
v(i,j) = -dpsidx;
end
end
fluidIn = ~SolidMask(1,:);
u(1, fluidIn) = U0;
v(1, fluidIn) = 0.0;
fluidTop = ~SolidMask(:,Ny);
v(fluidTop, Ny) = 0.0;
fluidOut = ~SolidMask(Nx,:);
v(Nx, fluidOut) = 0.0; 
fluidBot = ~SolidMask(:,1);
u(fluidBot, 1) = 0.0;
v(fluidBot, 1) = 0.0;
u(SolidMask) = 0.0;
v(SolidMask) = 0.0;
% SOR  
SolidMask = cylinder | Wall;
omega = 1.2;  
iteration = 0;
err = 1;
tol = 1e-6;
tSOR = tic;
Re = 10;
t_psi = 0;
t_zeta = 0;
while err > tol
iteration = iteration + 1;
psi_old = psi;
zeta_old = zeta;
p_old = p; 
t1 = tic; 
for i = 2:Nx-1
for j = 2:Ny-1
if SolidMask(i,j)
continue; 
end  
denom = -(bx(i,j) + by(i,j));
rhs = ax(i,j)*psi(i-1,j) + cx(i,j)*psi(i+1,j) + ...
      ay(i,j)*psi(i,j-1) + cy(i,j)*psi(i,j+1) + zeta(i,j); 
psi_GS = rhs / denom; 
psi(i,j) = (1 - omega)*psi(i,j) + omega*psi_GS;
end
end
t_psi = t_psi + toc(t1);
psi(1,:) = U0*Y(1, :);
psi(:,1) = 0.0;
psi(:,end) = U0*H;
psi(end,CD) = (B_CD.*psi(end-1,CD) - C_CD.*psi(end-2,CD)) ./ A_CD;      
psi(SolidMask) = 0.0;
t2 = tic; 
for i = 2:Nx-1
    if SolidMask(i,1), continue; end
    dyplus_bottom = Y(i, 2) - Y(i, 1);
    zeta(i, 1) = -2.0 * (psi(i, 2) - psi(i, 1)) / (dyplus_bottom^2);
end
for i = 2:Nx-1
    if SolidMask(i,end), continue; end
    dyminus_top = Y(i, end) - Y(i, end-1);
    zeta(i,end) = -2.0*(psi(i,end-1) - psi(i,end)) / (dyminus_top^2);
end
zeta(end,CD) = (B_CD.*zeta(end-1,CD) - C_CD.*zeta(end-2,CD)) ./ A_CD;
zeta(1,:) = 0.0;   
[iW,jW] = find(Wall);
for k = 1:numel(iW)
    i_w = iW(k); j_w = jW(k);
    if i_w < 2 || j_w >= Ny, continue; end
    ip = i_w - 1;
    jp = j_w + 1;
    if SolidMask(ip,jp), continue; end
    dn = sqrt((X(ip,jp) - L)^2 + (Y(ip,jp))^2) - R;
    zeta_GS_wall = -2.0 * (psi(ip,jp) - psi(i_w,j_w)) / (dn^2);
    zeta(i_w,j_w) = (1 - omega)*zeta(i_w,j_w) + omega*zeta_GS_wall;
end
zeta(SolidMask & ~Wall) = 0.0; 
zeta(end, 1) = zeta(end, 2);
zeta(end, end) = zeta(end, end-1);
zeta(1,:) = 0.0; 
for i = 2:Nx-1
for j = 2:Ny-1
if SolidMask(i,j)
continue;
end
dxminus = X(i,j) - X(i-1,j);
dxplus = X(i+1,j) - X(i,j);
dyminus = Y(i,j) - Y(i,j-1);
dyplus = Y(i,j+1) - Y(i,j);
Dxpsi = (dxminus^2*psi(i+1,j) + (dxplus^2 - dxminus^2)*psi(i,j) - dxplus^2*psi(i-1,j) ) ...
         / (dxplus*dxminus*(dxplus+dxminus));
Dypsi = (dyminus^2*psi(i,j+1) + (dyplus^2 - dyminus^2)*psi(i,j) - dyplus^2*psi(i,j-1) ) ...
         / (dyplus*dyminus*(dyplus+dyminus));
Cxm = -dxplus^2 / (dxplus*dxminus*(dxplus+dxminus));
Cx0 = (dxplus^2 - dxminus^2) / (dxplus*dxminus*(dxplus+dxminus));
Cxp = dxminus^2 / (dxplus*dxminus*(dxplus+dxminus));
Cym = -dyplus^2 / (dyplus*dyminus*(dyplus+dyminus));
Cy0 = (dyplus^2 - dyminus^2) / (dyplus*dyminus*(dyplus+dyminus));
Cyp = dyminus^2 / (dyplus*dyminus*(dyplus+dyminus));
diff_x_neighbors = ax(i,j)*zeta(i-1,j) + cx(i,j)*zeta(i+1,j);
diff_y_neighbors = ay(i,j)*zeta(i,j-1) + cy(i,j)*zeta(i,j+1);
conv_x_neighbors = Dypsi * (Cxm*zeta(i-1,j) + Cxp*zeta(i+1,j));
conv_y_neighbors = (-Dxpsi) * (Cym*zeta(i,j-1) + Cyp*zeta(i,j+1));
rhs_zeta = (1/Re)*(diff_x_neighbors + diff_y_neighbors) - (conv_x_neighbors + conv_y_neighbors);
denom_zeta = Dypsi*Cx0 + (-Dxpsi)*Cy0 - (1/Re)*(bx(i,j) + by(i,j));
zeta_GS = rhs_zeta / denom_zeta; 
zeta(i,j) = (1 - omega)*zeta(i,j) + omega*zeta_GS;
end
end 
t_zeta = t_zeta + toc(t2); 
err = max( max(abs(psi(:)-psi_old(:))), max(abs(zeta(:)-zeta_old(:))) )
if any(~isfinite(psi(:))) || any(~isfinite(zeta(:)))
    error('SOR Diverged.');
end

if mod(iteration, 1000) == 0
    fprintf('SOR Iteration = %d | Combined Residual Error = %.3e\n', iteration, err);
end
end
fprintf('Zeta and Psi system resolved successfully in %d iterations!\n', iteration);
fprintf('psi time   = %.4f s\n', t_psi);
fprintf('zeta time  = %.4f s\n', t_zeta);  
tol_p = 1e-6;      
err_p = 1;
iter_p = 0;
Source = zeros(Nx,Ny); 
for i = 2:Nx-1
for j = 2:Ny-1
if SolidMask(i,j) || SolidMask(i+1,j) || SolidMask(i-1,j) || SolidMask(i,j+1) || SolidMask(i,j-1) || ...
   SolidMask(i+1,j+1) || SolidMask(i+1,j-1) || SolidMask(i-1,j+1) || SolidMask(i-1,j-1)
continue;
end
dxminus = X(i,j) - X(i-1,j);  dxplus = X(i+1,j) - X(i,j);
dyminus = Y(i,j) - Y(i,j-1);  dyplus = Y(i,j+1) - Y(i,j);
Dxx_psi = ax(i,j)*psi(i-1,j) + bx(i,j)*psi(i,j) + cx(i,j)*psi(i+1,j);
Dyy_psi = ay(i,j)*psi(i,j-1) + by(i,j)*psi(i,j) + cy(i,j)*psi(i,j+1);
Xtotal = dxplus*dxminus*(dxplus+dxminus);
Ytotal = dyplus*dyminus*(dyplus+dyminus);
C1_1  =  (dxminus^2)*(dyminus^2);
C1_0  =  (dxminus^2)*(dyplus^2 - dyminus^2);
C1_m1 = -(dxminus^2)*(dyplus^2);
C0_1  =  (dxplus^2 - dxminus^2)*(dyminus^2);
C0_0  =  (dxplus^2 - dxminus^2)*(dyplus^2 - dyminus^2);
C0_m1 = -(dxplus^2 - dxminus^2)*(dyplus^2);
Cm1_1 = -(dxplus^2)*(dyminus^2);
Cm1_0 = -(dxplus^2)*(dyplus^2 - dyminus^2);
Cm1_m1=  (dxplus^2)*(dyplus^2);
DyDx_psi = (C1_1  * psi(i+1,j+1) + C1_0  * psi(i+1,j) + C1_m1 * psi(i+1,j-1) + ...
            C0_1  * psi(i,  j+1) + C0_0  * psi(i,  j) + C0_m1 * psi(i,  j-1) + ...
            Cm1_1 * psi(i-1,j+1) + Cm1_0 * psi(i-1,j) + Cm1_m1* psi(i-1,j-1) ) / (Xtotal*Ytotal);
Source(i,j) = (Dxx_psi*Dyy_psi) - (DyDx_psi)^2;    
end
end
for k = 1:numel(iW)
iw = iW(k); jw = jW(k);
if iw <= 2 || jw >= Ny-2, continue; end
if SolidMask(iw,  jw)   || SolidMask(iw,  jw+1) || SolidMask(iw,  jw+2) || ...
   SolidMask(iw-1,jw)   || SolidMask(iw-1,jw+1) || SolidMask(iw-1,jw+2) || ...
   SolidMask(iw-2,jw)   || SolidMask(iw-2,jw+1) || SolidMask(iw-2,jw+2)
continue;
end
h1 = X(iw, jw)   - X(iw-1, jw);
h2 = X(iw-1, jw) - X(iw-2, jw);
X_den = h1*h2*(h1+h2);
k1 = Y(iw, jw+1) - Y(iw, jw);
k2 = Y(iw, jw+2) - Y(iw, jw+1);
Y_den = k1*k2*(k1+k2);
psi_xx =  (2/(h1*(h1+h2))) * psi(iw, jw) ...
        + (-2/(h1*h2))      * psi(iw-1, jw) ...
        + (2/(h2*(h1+h2)))  * psi(iw-2, jw);
psi_yy =  (2/(k1*(k1+k2))) * psi(iw, jw) ...
        + (-2/(k1*k2))      * psi(iw, jw+1) ...
        + (2/(k2*(k1+k2)))  * psi(iw, jw+2);
cx0  =  h2*(2*h1 + h2);
cxm1 = -(h1 + h2)^2;
cxm2 =  h1^2;
cy0  = -k2*(2*k1 + k2);
cyp1 =  (k1 + k2)^2;
cyp2 = -k1^2;
TotalDen = X_den * Y_den;
psi_xy = ((cx0*cy0)   * psi(iw,   jw)   + (cx0*cyp1)  * psi(iw,   jw+1) + (cx0*cyp2)  * psi(iw,   jw+2) + ...
          (cxm1*cy0)  * psi(iw-1, jw)   + (cxm1*cyp1) * psi(iw-1, jw+1) + (cxm1*cyp2) * psi(iw-1, jw+2) + ...
          (cxm2*cy0)  * psi(iw-2, jw)   + (cxm2*cyp1) * psi(iw-2, jw+1) + (cxm2*cyp2) * psi(iw-2, jw+2)) / TotalDen;
Source(iw,jw) = psi_xx*psi_yy - psi_xy^2;   
end
t3 = tic;
omegaP = 1.6;
while err_p > tol_p
iter_p = iter_p + 1;
p_old = p;    
for i = 2:Nx-1
for j = 2:Ny-1
if SolidMask(i,j) || SolidMask(i+1,j) || SolidMask(i-1,j) || SolidMask(i,j+1) || SolidMask(i,j-1)
continue;
end
denom_p = -(bx(i,j) + by(i,j));
rhs_p = ax(i,j)*p(i-1,j) + cx(i,j)*p(i+1,j) + ...
        ay(i,j)*p(i,j-1) + cy(i,j)*p(i,j+1) - Source(i,j);
p_GS = rhs_p / denom_p; 
p(i,j) = (1 - omegaP)*p(i,j) + omegaP*p_GS;
end
end 
p(1, :) = (B_inlet * p(2, :) - C_inlet * p(3, :)) / A_inlet;
p(:, 1) = (B_bottom * p(:, 2) - C_bottom * p(:, 3)) / A_bottom;
p(:, end) = (B_top * p(:, end-1) - C_top * p(:, end-2)) / A_top;
p(end, CD) = 0.0;
for k = 1:numel(iW)
iw = iW(k); jw = jW(k); 
if iw <= 3 || jw >= Ny-3, continue; end 
if SolidMask(iw-1,jw) || SolidMask(iw-2,jw) || SolidMask(iw-3,jw) || ...
SolidMask(iw, jw+1) || SolidMask(iw, jw+2) || SolidMask(iw, jw+3)
continue;
end  
dxminus1 = X(iw, jw)   - X(iw-1, jw);
dxminus2 = X(iw-1, jw) - X(iw-2, jw);
dxminus3 = X(iw-2, jw) - X(iw-3, jw); 
dx1 = dxminus1;
dx2 = dxminus1 + dxminus2;
dx3 = dxminus1 + dxminus2 + dxminus3; 
Bx = -2 * (dx2 + dx3) / (dx1 * (dx3 - dx1) * (dx2 - dx1));
Cx =  2 * (dx1 + dx3) / (dx2 * (dx3 - dx2) * (dx2 - dx1));
Dx = -2 * (dx1 + dx2) / (dx3 * (dx3 - dx2) * (dx3 - dx1));
Ax = -(Bx + Cx + Dx);
dyplus1 = Y(iw, jw+1) - Y(iw, jw);
dyplus2 = Y(iw, jw+2) - Y(iw, jw+1);
dyplus3 = Y(iw, jw+3) - Y(iw, jw+2);
dy1 = dyplus1;
dy2 = dyplus1 + dyplus2;
dy3 = dyplus1 + dyplus2 + dyplus3; 
By = -2 * (dy2 + dy3) / (dy1 * (dy3 - dy1) * (dy2 - dy1));
Cy =  2 * (dy1 + dy3) / (dy2 * (dy3 - dy2) * (dy2 - dy1));
Dy = -2 * (dy1 + dy2) / (dy3 * (dy3 - dy2) * (dy3 - dy1));
Ay = -(By + Cy + Dy);
term_X = -(Bx * p(iw-1, jw) + Cx * p(iw-2, jw) + Dx * p(iw-3, jw));
term_Y = -(By * p(iw, jw+1) + Cy * p(iw, jw+2) + Dy * p(iw, jw+3)); 
p_GS_wall = (term_X + term_Y + Source(iw, jw)) / (Ax + Ay);
p(iw, jw) = (1-omegaP)*p(iw, jw) + omegaP*p_GS_wall;
end
p(SolidMask & ~Wall) = 0.0;
err_p = max(abs(p(:) - p_old(:)));    
if mod(iter_p, 1000) == 0
fprintf('Pressure Sub-Iter=%d  Residual=%.3e\n', iter_p, err_p);
end
end
t_p = toc(t3);
fprintf('Pressure system resolved successfully in %d iterations!\n', iter_p);
tAll = toc(tSOR);
fprintf('\nTotal time = %.4f s\n', tAll); 
fprintf('p time  = %.4f s\n', t_p);   
for i = 1:Nx
for j = 1:Ny
if SolidMask(i,j) 
continue
end 
if j>=2 && j<=Ny-1 && ~SolidMask(i,j-1) && ~SolidMask(i,j+1)
dym = Y(i,j) - Y(i,j-1); dyp = Y(i,j+1) - Y(i,j);
ay1 = -dyp / (dym*(dym+dyp)); by1 = (dyp-dym) / (dym*dyp); cy1 = dym / (dyp*(dym+dyp));
dpsidy = ay1*psi(i,j-1) + by1*psi(i,j) + cy1*psi(i,j+1);
elseif j<=Ny-2 && ~SolidMask(i,j+1) && ~SolidMask(i,j+2)
h1 = Y(i,j+1) - Y(i,j); h2 = Y(i,j+2) - Y(i,j+1);
A = -(2*h1 + h2) / (h1*(h1+h2)); B = (h1 + h2) / (h1*h2); C = -h1 / (h2*(h1+h2));
dpsidy = A*psi(i,j) + B*psi(i,j+1) + C*psi(i,j+2);
elseif j>=3 && ~SolidMask(i,j-1) && ~SolidMask(i,j-2)
h1 = Y(i,j) - Y(i,j-1); h2 = Y(i,j-1) - Y(i,j-2);
A = (2*h1 + h2) / (h1*(h1+h2)); B = -(h1 + h2) / (h1*h2); C = h1 / (h2*(h1+h2));
dpsidy = A*psi(i,j) + B*psi(i,j-1) + C*psi(i,j-2);
else
dpsidy = 0;
end
if i>=2 && i<=Nx-1 && ~SolidMask(i-1,j) && ~SolidMask(i+1,j)
dxm = X(i,j) - X(i-1,j); dxp = X(i+1,j) - X(i,j);
ax1 = -dxp / (dxm*(dxm+dxp)); bx1 = (dxp-dxm) / (dxm*dxp); cx1 = dxm / (dxp*(dxm+dxp));
dpsidx = ax1*psi(i-1,j) + bx1*psi(i,j) + cx1*psi(i+1,j);
elseif i<=Nx-2 && ~SolidMask(i+1,j) && ~SolidMask(i+2,j)
h1 = X(i+1,j) - X(i,j); h2 = X(i+2,j) - X(i+1,j);
A = -(2*h1 + h2) / (h1*(h1+h2)); B = (h1 + h2) / (h1*h2); C = -h1 / (h2*(h1+h2));
dpsidx = A*psi(i,j) + B*psi(i+1,j) + C*psi(i+2,j);
elseif i>=3 && ~SolidMask(i-1,j) && ~SolidMask(i-2,j)
h1 = X(i,j) - X(i-1,j); h2 = X(i-1,j) - X(i-2,j);
A = (2*h1 + h2) / (h1*(h1+h2)); B = -(h1 + h2) / (h1*h2); C = h1 / (h2*(h1+h2));
dpsidx = A*psi(i,j) + B*psi(i-1,j) + C*psi(i-2,j);
else
dpsidx = 0;
end
u(i,j) =  dpsidy;
v(i,j) = -dpsidx;
end
end
fluidIn = ~SolidMask(1,:);
u(1, fluidIn) = U0;
v(1, fluidIn) = 0.0;
fluidTop = ~SolidMask(:,Ny);
v(fluidTop, Ny) = 0.0;
fluidOut = ~SolidMask(Nx,:);
v(Nx, fluidOut) = 0.0; 
fluidBot = ~SolidMask(:,1);
u(fluidBot, 1) = 0.0;
v(fluidBot, 1) = 0.0;
u(SolidMask) = 0.0;
v(SolidMask) = 0.0;
% SLOR

% Plots
[~, i5] = min(abs(X(:,1) - 0.05));
[~, i9] = min(abs(X(:,1) - 0.09));
[~, i10] = min(abs(X(:,1) - 0.10));
y_profile = Y(1,:);
figure;
plot(psi(i5,:), y_profile, 'r-', psi(i9,:), y_profile, 'b--', psi(i10,:), y_profile, 'k-.', 'LineWidth', 2);
grid on; 
xlabel('\psi'); 
ylabel('y'); 
title('Streamfunction');
legend('x = 5', 'x = 9', 'x = 10');

figure;
plot(zeta(i5,:), y_profile, 'r-', zeta(i9,:), y_profile, 'b--', zeta(i10,:), y_profile, 'k-.', 'LineWidth', 2);
grid on;
xlabel('\zeta');
ylabel('y'); 
title('Vorticity');
legend('x = 5', 'x = 9', 'x = 10');

figure;
plot(u(i5,:), y_profile, 'r-', u(i9,:), y_profile, 'b--', u(i10,:), y_profile, 'k-.', 'LineWidth', 2);
grid on; 
xlabel('u');
ylabel('y');
title('U-Velocity');
legend('x = 5', 'x = 9', 'x = 10');

figure;
plot(v(i5,:), y_profile, 'r-', v(i9,:), y_profile, 'b--', v(i10,:), y_profile, 'k-.', 'LineWidth', 3);
grid on;
xlabel('v');
ylabel('y');
title('V-Velocity');
legend('x = 5', 'x = 9', 'x = 10');

figure;
plot(p(i5,:), y_profile, 'r-', p(i9,:), y_profile, 'b--', p(i10,:), y_profile, 'k-.', 'LineWidth', 2);
grid on;
xlabel('Pressure');
ylabel('y');
title('Pressure');
legend('x = 5', 'x = 9', 'x = 10');
theta_mesh = linspace(0, 2*pi, 100);
cx_plot = L + R * cos(theta_mesh);
cy_plot = R * sin(theta_mesh);

figure;
contourf(X', Y', psi', 60, 'LineStyle', 'none');
colorbar; 
colormap(jet);
hold on;
fill(cx_plot, cy_plot, 'k');
hold off;  
xlabel('x');
ylabel('y');
title('Streamfunction (\psi) Contours');
axis equal;
axis([0 L 0 H]);
legend('off'); 
figure; 
contourf(X', Y', zeta', 100, 'LineStyle', 'none');
colorbar;
colormap(turbo);
hold on;
fill(cx_plot, cy_plot, 'k'); 
clim(prctile(zeta(:), [1 99]))
hold off;
xlabel('x');
ylabel('y');
title('Vorticity (\zeta) Contours');
axis equal;
axis([0 L 0 H]);
legend('off');
 
figure;
contourf(X', Y', u', 60, 'LineStyle', 'none');
colorbar; 
colormap(jet);
hold on; 
fill(cx_plot, cy_plot, 'k');
hold off;
xlabel('x');
ylabel('y');
title('Horizontal Velocity (u) Contours');
axis equal;
axis([0 L 0 H]); 
legend('off');

figure;
contourf(X', Y', v', 600, 'LineStyle', 'none');
colorbar; 
colormap(jet);
hold on;
fill(cx_plot, cy_plot, 'k'); 
hold off;
xlabel('x'); 
ylabel('y'); 
title('Vertical Velocity (v) Contours');
axis equal; 
axis([0 L 0 H]);
legend('off');
figure;
contourf(X', Y', p', 60, 'LineStyle', 'none');
colorbar; 
colormap(jet);
hold on; 
fill(cx_plot, cy_plot, 'k');
hold off;
xlabel('x');
ylabel('y'); 
title('Pressure (P) Field Contours');
axis equal;
axis([0 L 0 H]);
legend('off');
