% Converted from MATLAB Live Script (GS.mlx) to plain .m for readability on GitHub.
% Computational Fluid Dynamics – Project 2
% steady state flow in a 2-D channel containing a cylinder  
% Mohammad Ghorbanpour
clc; clear; close all;
L = 0.100;
H = 0.100;
U0 = 1.0;
R = 0.020;
Nx1 = 11;
Ny1 = 8;
Nx2 = Ny1;
Ny2 = 10;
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
Cylinder_i = Nx - Nx2 + 1;
for k = 1:Ny1
    i = Cylinder_i + k - 1;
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
psi = U0 * Y;
zeta = zeros(Nx,Ny);
u_p = zeros(Nx,Ny);
v_p = zeros(Nx,Ny);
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
        ax(i,j) = 2/(dx(i-1)*(dx(i-1)+dx(i)));
        bx(i,j) = -2/(dx(i-1)*dx(i));
        cx(i,j) = 2/(dx(i)*(dx(i-1) + dx(i)));
        % Dyy(f) = ayf(i,j-1) + byf(i,j) + cyf(i,j+1)
        ay(i,j) = 2/(dy(j-1)*(dy(j-1)+dy(j)));
        by(i,j) =-2/(dy(j-1)*dy(j));
        cy(i,j) = 2/(dy(j)*(dy(j-1)+dy(j)));
    end
end
Cxm = zeros(Nx,1);
Cx0 = zeros(Nx,1);
Cxp = zeros(Nx,1);
for i = 2:Nx-1
    denom_x = dx(i)*dx(i-1)*(dx(i) + dx(i-1));
    Cxm(i) = -dx(i)^2 / denom_x;
    Cx0(i) =  (dx(i)^2 - dx(i-1)^2) / denom_x;
    Cxp(i) =  dx(i-1)^2 / denom_x;
end
Cym = zeros(Ny,1);
Cy0 = zeros(Ny,1);
Cyp = zeros(Ny,1);
for j = 2:Ny-1
    denom_y = dy(j)*dy(j-1)*(dy(j) + dy(j-1));
    Cym(j) = -dy(j)^2 / denom_y;
    Cy0(j) =  (dy(j)^2 - dy(j-1)^2) / denom_y;
    Cyp(j) =  dy(j-1)^2 / denom_y;
end
% Boundary Conditions
% psi
psi(1,:) = U0*Y(1,:);
psi(:,end) = U0*H;
psi(:, 1) = 0.0;
for j = Ny1+1:Ny-1
    psi(Nx,j) = (((dx(Nx-1) + dx(Nx-2))^2) * psi(Nx-1,j) - ...
        (dx(Nx-1)^2) * psi(Nx-2,j)) / ...
        (dx(Nx-2) * (2*dx(Nx-1) + dx(Nx-2)));
end
psi(Wall) = 0.0;
psi(cylinder) = 0.0;
% zeta
for j = 2:Ny-1
    psi_xx = 2 * ((dx(1) + dx(2))^3 * (psi(2,j) - psi(1,j)) ...
        - dx(1)^3 * (psi(3,j) - psi(1,j))) ...
        / (dx(1)^2 * dx(2) * (dx(1) + dx(2))^2);

    psi_yy = 2 * psi(1,j-1) / (dy(j-1) * (dy(j-1) + dy(j))) ...
        - 2 * psi(1,j)   / (dy(j-1) * dy(j)) ...
        + 2 * psi(1,j+1) / (dy(j) * (dy(j-1) + dy(j)));

    zeta(1,j) = -(psi_xx + psi_yy);
end
for i = 1:Nx
    psi_w = psi(i,Ny);
    psi_yy = 2 * ( ((dy(Ny-1)+dy(Ny-2))^3) * (psi(i,Ny-1) - psi_w) ...
        - (dy(Ny-1)^3)          * (psi(i,Ny-2) - psi_w) ) ...
        / ( dy(Ny-1)^2 * dy(Ny-2) * (dy(Ny-1)+dy(Ny-2))^2 );
    zeta(i,Ny) = -psi_yy;
end
for i = 1:Nx1
    if Wall(i,1) || cylinder(i,1)
        continue;
    end
    zeta(i,1) = -2 * ((dy(1)+dy(2))^3 * psi(i,2) ...
        - dy(1)^3 * psi(i,3) ) ...
        / (dy(1)^2 * dy(2) * (dy(1)+dy(2))^2);
end

for j = Ny1 + 1 : Ny-1
    psi_xx = 2 * ((dx(Nx-1) + dx(Nx-2))^3 * psi(Nx-1,j) ...
        - dx(Nx-1)^3 * psi(Nx-2,j) ) ...
        / ( dx(Nx-1)^2 * dx(Nx-2) * (dx(Nx-1) + dx(Nx-2))^2 );
    psi_yy = 2 * psi(end,j-1) / (dy(j-1) * (dy(j-1) + dy(j))) ...
        - 2 * psi(end,j)   / (dy(j-1) * dy(j)) ...
        + 2 * psi(end,j+1) / (dy(j) * (dy(j-1) + dy(j)));
    zeta(end,j) = -(psi_xx + psi_yy);
end
zeta(cylinder) = 0;
% velocities
for i = 2:Nx-1
    for j = 2:Ny-1
        if ~(Wall(i,j) || cylinder(i,j))
            psi_x = (dx(i-1)^2*psi(i+1,j) + (dx(i)^2 - dx(i-1)^2)*psi(i,j) - dx(i)^2*psi(i-1,j)) / (dx(i)*dx(i-1)*(dx(i)+dx(i-1)));
            psi_y = (dy(j-1)^2*psi(i,j+1) + (dy(j)^2 - dy(j-1)^2)*psi(i,j) - dy(j)^2*psi(i,j-1)) / (dy(j)*dy(j-1)*(dy(j)+dy(j-1)));
            u_p(i,j) = psi_y;
            v_p(i,j) = -psi_x;
        end
    end
end

for j = 1:Ny 
        u_p(1,j) = U0;
        v_p(1,j) = 0.0; 
end

for i = 1:Nx
    if ~(Wall(i,1) || cylinder(i,1))
        u_p(i,1) = 0.0;
        v_p(i,1) = 0.0;
    end
end
for i = 1:Nx 
        v_p(i,Ny) = 0.0; 
        u_p(i,Ny) = 0.0;
end

for j = 1:Ny
    v_p(Nx,j) = 0.0;
end
for j = 2:Ny-1
    u_p(Nx,j) = (dy(j-1)^2*psi(Nx,j+1) + (dy(j)^2-dy(j-1)^2)*psi(Nx,j) - dy(j)^2*psi(Nx,j-1)) / ...
        (dy(j)*dy(j-1)*(dy(j)+dy(j-1)));
end
u_p(Wall)     = 0.0;
v_p(Wall)     = 0.0;
u_p(cylinder) = 0.0;
v_p(cylinder) = 0.0;
for i = 2:Nx-1
    for j = 2:Ny-1
        if Wall(i,j)
            dv_dx = (v_p(i,j)   - v_p(i-1,j)) /  dx(i-1);
            du_dy = (u_p(i,j+1) - u_p(i,j))   / dy(j);
            zeta(i,j) = dv_dx - du_dy;
        end
    end
end
% pressure
p = ones(Nx,Ny);
p(cylinder) = 0;
for j = Ny1:Ny
    p(Nx,j) = 0.0;
end
for j = 2:Ny-1
    psiy_1 = Cym(j)*psi(1,j-1) ...
        + Cy0(j)*psi(1,j) ...
        + Cyp(j)*psi(1,j+1);
    psiy_2 = Cym(j)*psi(2,j-1) ...
        + Cy0(j)*psi(2,j) ...
        + Cyp(j)*psi(2,j+1);
    psiy_3 = Cym(j)*psi(3,j-1) ...
        + Cy0(j)*psi(3,j) ...
        + Cyp(j)*psi(3,j+1);
    psixy_inlet = -(2.0*dx(1) + dx(2))/(dx(1)*(dx(1) + dx(2)))*psiy_1 ...
        + ((dx(1) + dx(2))/(dx(1)*dx(2)))*psiy_2 ...
        - dx(1)/(dx(2)*(dx(1) + dx(2)))*psiy_3;
    rhs_inlet = -(psixy_inlet)^2;
    p(1,j) = ( rhs_inlet + 2.0/(dx(1)*dx(2))* p(2,j) - 2.0/(dx(2)*(dx(1) + dx(2)))* p(3,j) ...
        - ay(j)*p(1,j-1)  - cy(j)*p(1,j+1) ) / (2.0/(dx(1)*(dx(1) + dx(2))) + by(j));
end
for i = Nx1:Nx
    for j = 1:Ny1
        if Wall(i,j)
            dpsi_dx_1 = ((2*dx(i-1)+dx(i-2))/(dx(i-1)*(dx(i-1)+dx(i-2)))) * psi(i,j) ...
                - ((dx(i-1) + dx(i-2))/(dx(i-1)*dx(i-2))) * psi(i-1,j) ...
                + (dx(i-1)/(dx(i-2)*(dx(i-1) + dx(i-2)))) * psi(i-2,j);
            dpsi_dx_2 = ((2*dx(i-1) + dx(i-2)) / (dx(i-1)*(dx(i-1) + dx(i-2))) ) * psi(i,j+1) ...
                - ((dx(i-1) + dx(i-2)) / (dx(i-1)*dx(i-2))) * psi(i-1,j+1) ...
                + (dx(i-1) / (dx(i-2)*(dx(i-1) + dx(i-2)))) * psi(i-2,j+1);
            dpsi_dx_3 = ((2*dx(i-1) + dx(i-2)) / (dx(i-1)*(dx(i-1) + dx(i-2)))) * psi(i,j+2) ...
                - ((dx(i-1)+dx(i-2))/(dx(i-1)*dx(i-2))) * psi(i-1,j+2) ...
                + (dx(i-1)/(dx(i-2)*(dx(i-1) + dx(i-2)))) * psi(i-2,j+2);
            psi_xy_cyl = -((2*dy(j) + dy(j+1)) / (dy(j)*(dy(j) + dy(j+1)))) * dpsi_dx_1 ...
                + ((dy(j) + dy(j+1)) / (dy(j)*dy(j+1))) * dpsi_dx_2 ...
                - (dy(j)/(dy(j+1)*(dy(j) + dy(j+1)))) * dpsi_dx_3;
            psi_xx_cyl = ( 2 / (dx(i-1)*(dx(i-1) + dx(i-2)))) * psi(i,j) ...
                - (2/(dx(i-1)*dx(i-2))) * psi(i-1,j) ...
                + (2/(dx(i-2)*(dx(i-1) + dx(i-2)))) * psi(i-2,j);
            psi_yy_cyl = (2/(dy(j)*(dy(j) + dy(j+1)))) * psi(i,j) ...
                - (2/(dy(j)*dy(j+1))) * psi(i,j+1) ...
                + (2/(dy(j+1)*(dy(j) + dy(j+1)))) * psi(i,j+2);
            rhs_cyl = psi_xx_cyl * psi_yy_cyl - psi_xy_cyl^2;
            p(i,j) = ( rhs_cyl + (2/(dx(i-1)*dx(i-2)) ) * p(i-1,j) ...
                - (2/(dx(i-2)*(dx(i-1)+dx(i-2)))) * p(i-2,j) ...
                + (2/(dy(j)*dy(j+1))) * p(i,j+1) ...
                - (2/(dy(j+1)*(dy(j)+dy(j+1))) ) * p(i,j+2) ) / ...
                (2/(dx(i-1)*(dx(i-1)+dx(i-2)))+2/(dy(j)*(dy(j) + dy(j+1))));
        end
    end
end
for i = 2 : Nx-1
    p(i,Ny) = ((2/(dx(i)*(dx(i) + dx(i-1)))) * p(i+1,Ny) ...
        + (2/(dx(i-1)*(dx(i) + dx(i-1)))) * p(i-1,Ny) ...
        + (2/(dy(Ny-1)^2)) * p(i,Ny-1)) / ...
        (2/(dx(i)*dx(i-1)) + 2/(dy(Ny-1)^2) );
end
for i = 2:Nx1-1
    p(i,1) = ((2/(dx(i)*(dx(i) + dx(i-1)))) * p(i+1,1) ...
        + (2/(dx(i-1)*(dx(i) + dx(i-1)))) * p(i-1,1) ...
        + (2/(dy(1)^2)) * p(i,2))/ ...
        (2/(dx(i)*dx(i-1))+2/(dy(1)^2));
end
p(1,1) = (p(2,1) + p(1,2))/2;
p(1,Ny) = (p(2,Ny) + p(1,Ny-1))/2;
% Gauss Seidel
Re = 100;
tol = 1e-6;
nu = 1/ Re;
iteration = 0;
tGS = tic;
t_psi = 0;
t_zeta = 0;
err = 1;
while err > tol
    iteration = iteration + 1;
    psi_old  = psi;
    zeta_old = zeta;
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
for j = Ny1+1:Ny-1
    psi(Nx,j) = (((dx(Nx-1) + dx(Nx-2))^2) * psi(Nx-1,j) - ...
        (dx(Nx-1)^2) * psi(Nx-2,j)) / ...
        (dx(Nx-2) * (2*dx(Nx-1) + dx(Nx-2)));
end
    for i = 2:Nx-1
        for j = 2:Ny-1
            if ~(Wall(i,j) || cylinder(i,j))
                psi_x = (dx(i-1)^2*psi(i+1,j) + (dx(i)^2 - dx(i-1)^2)*psi(i,j) - dx(i)^2*psi(i-1,j)) / (dx(i)*dx(i-1)*(dx(i)+dx(i-1)));
                psi_y = (dy(j-1)^2*psi(i,j+1) + (dy(j)^2 - dy(j-1)^2)*psi(i,j) - dy(j)^2*psi(i,j-1)) / (dy(j)*dy(j-1)*(dy(j)+dy(j-1)));
                u_p(i,j) = psi_y;
                v_p(i,j) = -psi_x;
            end
        end
    end

    for j = 1:Ny 
            u_p(1,j) = U0;
            v_p(1,j) = 0.0; 
    end

    for i = 1:Nx
        if ~(Wall(i,1) || cylinder(i,1))
            u_p(i,1) = 0.0;
            v_p(i,1) = 0.0;
        end
    end

    for i = 1:Nx 
            v_p(i,Ny) = 0.0;
            u_p(i,Ny)= 0.0; 
    end

    for j = 1:Ny
            v_p(Nx,j) = 0.0;
    end

    u_p(Wall)     = 0.0;
    v_p(Wall)     = 0.0;
    u_p(cylinder) = 0.0;
    v_p(cylinder) = 0.0;
    for j = 2:Ny-1
        psi_xx = 2 * ((dx(1) + dx(2))^3 * (psi(2,j) - psi(1,j)) ...
            - dx(1)^3 * (psi(3,j) - psi(1,j))) ...
            / (dx(1)^2 * dx(2) * (dx(1) + dx(2))^2);

        psi_yy = 2 * psi(1,j-1) / (dy(j-1) * (dy(j-1) + dy(j))) ...
            - 2 * psi(1,j)   / (dy(j-1) * dy(j)) ...
            + 2 * psi(1,j+1) / (dy(j) * (dy(j-1) + dy(j)));

        zeta(1,j) = -(psi_xx + psi_yy);
    end
    for i = 1:Nx
        psi_w = psi(i,Ny);
        psi_yy = 2 * ( ((dy(Ny-1)+dy(Ny-2))^3) * (psi(i,Ny-1) - psi_w) ...
            - (dy(Ny-1)^3)          * (psi(i,Ny-2) - psi_w) ) ...
            / ( dy(Ny-1)^2 * dy(Ny-2) * (dy(Ny-1)+dy(Ny-2))^2 );
        zeta(i,Ny) = -psi_yy;
    end
    for i = 2:Nx-1
        for j = 2:Ny-1
            if Wall(i,j)
                dv_dx = (v_p(i,j)   - v_p(i-1,j)) /  dx(i-1);
                du_dy = (u_p(i,j+1) - u_p(i,j))   / dy(j);
                zeta(i,j) = dv_dx - du_dy;
            end
        end
    end

    for j = Ny1 + 1 : Ny-1
        psi_xx = 2 * ((dx(Nx-1) + dx(Nx-2))^3 * psi(Nx-1,j) ...
            - dx(Nx-1)^3 * psi(Nx-2,j) ) ...
            / ( dx(Nx-1)^2 * dx(Nx-2) * (dx(Nx-1) + dx(Nx-2))^2 );
        psi_yy = 2 * psi(end,j-1) / (dy(j-1) * (dy(j-1) + dy(j))) ...
            - 2 * psi(end,j)   / (dy(j-1) * dy(j)) ...
            + 2 * psi(end,j+1) / (dy(j) * (dy(j-1) + dy(j)));
        zeta(end,j) = -(psi_xx + psi_yy);
    end
    zeta(cylinder) = 0;
    t2 = tic;
    omega_zeta = 0.2;
    for i = 2:Nx-1
        for j = 2:Ny-1
            if Wall(i,j) || cylinder(i,j)
                continue
            end
            psi_x = (dx(i-1)^2*psi(i+1,j) + ...
                (dx(i)^2 - dx(i-1)^2)*psi(i,j) - ...
                dx(i)^2*psi(i-1,j)) / ...
                (dx(i)*dx(i-1)*(dx(i) + dx(i-1)));
            psi_y = (dy(j-1)^2*psi(i,j+1) + ...
                (dy(j)^2 - dy(j-1)^2)*psi(i,j) - ...
                dy(j)^2*psi(i,j-1)) / ...
                (dy(j)*dy(j-1)*(dy(j) + dy(j-1)));
            u =  psi_y;
            v = -psi_x;
            AP = u*Cx0(i) + v*Cy0(j) - nu*(bx(i,j) + by(i,j));
            RHS = (nu*ax(i,j) - u*Cxm(i))*zeta(i-1,j) ...
                + (nu*cx(i,j) - u*Cxp(i))*zeta(i+1,j) ...
                + (nu*ay(i,j) - v*Cym(j))*zeta(i,j-1) ...
                + (nu*cy(i,j) - v*Cyp(j))*zeta(i,j+1);

            zeta_GS   = RHS / AP;
            zeta(i,j) = (1 - omega_zeta)*zeta(i,j) + omega_zeta*zeta_GS;
        end
    end
    t_zeta = t_zeta + toc(t2);
    err_psi = max(abs(psi(:) - psi_old(:)));
    err_zeta = max(abs(zeta(:) - zeta_old(:)));
    err = max(err_psi, err_zeta);
    if any(~isfinite(psi(:))) || any(~isfinite(zeta(:)))
        error('Solution diverged (NaN/Inf) at iteration %d.', iteration);
    end
    if mod(iteration,5000) == 0
        fprintf('iteration=%d  error psi=%.3e\n error zeta=%.3e\n', iteration, err_psi,err_zeta);
    end
end
fprintf('converged in iteration=%d  time psi=%.3e\n time zeta=%.3e\n', iteration, t_psi,t_zeta);
for i = 2:Nx-1
    for j = 2:Ny-1
        if Wall(i,j) || cylinder(i,j)
            u_p(i,j) = 0;
            v_p(i,j) = 0;
            continue
        end
        psi_x = (dx(i-1)^2*psi(i+1,j) + ...
            (dx(i)^2 - dx(i-1)^2)*psi(i,j) - ...
            dx(i)^2*psi(i-1,j)) / ...
            (dx(i)*dx(i-1)*(dx(i) + dx(i-1)));
        psi_y = (dy(j-1)^2*psi(i,j+1) + ...
            (dy(j)^2 - dy(j-1)^2)*psi(i,j) - ...
            dy(j)^2*psi(i,j-1)) / ...
            (dy(j)*dy(j-1)*(dy(j) + dy(j-1)));
        u_p(i,j) =  psi_y;
        v_p(i,j) = -psi_x;

    end
end
u_p(1,:) = U0;
v_p(1,:) = 0.0;
u_p(:,1) = 0.0;
v_p(:,1) = 0.0;
u_p(Wall) = 0.0;
v_p(Wall) = 0.0;
u_p(cylinder) = 0.0;
v_p(cylinder) = 0.0;
for j = 2:Ny-1
    u_p(Nx,j) = (dy(j-1)^2*psi(Nx,j+1) + (dy(j)^2-dy(j-1)^2)*psi(Nx,j) - dy(j)^2*psi(Nx,j-1)) / ...
        (dy(j)*dy(j-1)*(dy(j)+dy(j-1)));
end
v_p(Nx,:) = 0;
% Pressure solving 
tol_p = 2e-5;
t_p = 0;
RHS = zeros(Nx,Ny);
for i = 2:Nx-1
    for j = 2:Ny-1
        if cylinder(i-1,j-1) || cylinder(i,j-1) || cylinder(i+1,j-1) ...
                || cylinder(i-1,j)   || cylinder(i,j)   || cylinder(i+1,j)   ...
                || cylinder(i-1,j+1) || cylinder(i,j+1) || cylinder(i+1,j+1)
            continue;
        end
        if Wall(i-1,j-1) || Wall(i,j-1) || Wall(i+1,j-1) ...
                || Wall(i-1,j)   || Wall(i,j)   || Wall(i+1,j)   ...
                || Wall(i-1,j+1) || Wall(i,j+1) || Wall(i+1,j+1)
            continue;
        end
        psi_xx = ax(i)*psi(i-1,j) + bx(i)*psi(i,j) + cx(i)*psi(i+1,j);
        psi_yy = ay(j)*psi(i,j-1) + by(j)*psi(i,j) + cy(j)*psi(i,j+1);
        psix_jm = Cxm(i)*psi(i-1,j-1) + Cx0(i)*psi(i,j-1) + Cxp(i)*psi(i+1,j-1);
        psix_j0 = Cxm(i)*psi(i-1,j  ) + Cx0(i)*psi(i,j  ) + Cxp(i)*psi(i+1,j  );
        psix_jp = Cxm(i)*psi(i-1,j+1) + Cx0(i)*psi(i,j+1) + Cxp(i)*psi(i+1,j+1);
        psi_xy = Cym(j)*psix_jm + Cy0(j)*psix_j0 + Cyp(j)*psix_jp;
        RHS(i,j) = psi_xx*psi_yy - psi_xy^2;
    end
end
err_p  = 1.0;
iter_p = 0;
t3     = tic;
while err_p > tol_p  
    p(cylinder) = 0;
    for j = Ny1:Ny
        p(Nx,j) = 0.0;
    end
    for j = 2:Ny-1
        psiy_1 = Cym(j)*psi(1,j-1) ...
            + Cy0(j)*psi(1,j) ...
            + Cyp(j)*psi(1,j+1);
        psiy_2 = Cym(j)*psi(2,j-1) ...
            + Cy0(j)*psi(2,j) ...
            + Cyp(j)*psi(2,j+1);
        psiy_3 = Cym(j)*psi(3,j-1) ...
            + Cy0(j)*psi(3,j) ...
            + Cyp(j)*psi(3,j+1);
        psixy_inlet = -(2.0*dx(1) + dx(2))/(dx(1)*(dx(1) + dx(2)))*psiy_1 ...
            + ((dx(1) + dx(2))/(dx(1)*dx(2)))*psiy_2 ...
            - dx(1)/(dx(2)*(dx(1) + dx(2)))*psiy_3;
        rhs_inlet = -(psixy_inlet)^2;
        p(1,j) = ( rhs_inlet + 2.0/(dx(1)*dx(2))* p(2,j) - 2.0/(dx(2)*(dx(1) + dx(2)))* p(3,j) ...
            - ay(j)*p(1,j-1)  - cy(j)*p(1,j+1) ) / (2.0/(dx(1)*(dx(1) + dx(2))) + by(j));
    end
    for i = Nx1:Nx
        for j = 1:Ny1
            if Wall(i,j)
                dpsi_dx_1 = ((2*dx(i-1)+dx(i-2))/(dx(i-1)*(dx(i-1)+dx(i-2)))) * psi(i,j) ...
                    - ((dx(i-1) + dx(i-2))/(dx(i-1)*dx(i-2))) * psi(i-1,j) ...
                    + (dx(i-1)/(dx(i-2)*(dx(i-1) + dx(i-2)))) * psi(i-2,j);
                dpsi_dx_2 = ((2*dx(i-1) + dx(i-2)) / (dx(i-1)*(dx(i-1) + dx(i-2))) ) * psi(i,j+1) ...
                    - ((dx(i-1) + dx(i-2)) / (dx(i-1)*dx(i-2))) * psi(i-1,j+1) ...
                    + (dx(i-1) / (dx(i-2)*(dx(i-1) + dx(i-2)))) * psi(i-2,j+1);
                dpsi_dx_3 = ((2*dx(i-1) + dx(i-2)) / (dx(i-1)*(dx(i-1) + dx(i-2)))) * psi(i,j+2) ...
                    - ((dx(i-1)+dx(i-2))/(dx(i-1)*dx(i-2))) * psi(i-1,j+2) ...
                    + (dx(i-1)/(dx(i-2)*(dx(i-1) + dx(i-2)))) * psi(i-2,j+2);
                psi_xy_cyl = -((2*dy(j) + dy(j+1)) / (dy(j)*(dy(j) + dy(j+1)))) * dpsi_dx_1 ...
                    + ((dy(j) + dy(j+1)) / (dy(j)*dy(j+1))) * dpsi_dx_2 ...
                    - (dy(j)/(dy(j+1)*(dy(j) + dy(j+1)))) * dpsi_dx_3;
                psi_xx_cyl = ( 2 / (dx(i-1)*(dx(i-1) + dx(i-2)))) * psi(i,j) ...
                    - (2/(dx(i-1)*dx(i-2))) * psi(i-1,j) ...
                    + (2/(dx(i-2)*(dx(i-1) + dx(i-2)))) * psi(i-2,j);
                psi_yy_cyl = (2/(dy(j)*(dy(j) + dy(j+1)))) * psi(i,j) ...
                    - (2/(dy(j)*dy(j+1))) * psi(i,j+1) ...
                    + (2/(dy(j+1)*(dy(j) + dy(j+1)))) * psi(i,j+2);
                rhs_cyl = psi_xx_cyl * psi_yy_cyl - psi_xy_cyl^2;
                p(i,j) = ( rhs_cyl + (2/(dx(i-1)*dx(i-2)) ) * p(i-1,j) ...
                    - (2/(dx(i-2)*(dx(i-1)+dx(i-2)))) * p(i-2,j) ...
                    + (2/(dy(j)*dy(j+1))) * p(i,j+1) ...
                    - (2/(dy(j+1)*(dy(j)+dy(j+1))) ) * p(i,j+2) ) / ...
                    (2/(dx(i-1)*(dx(i-1)+dx(i-2)))+2/(dy(j)*(dy(j) + dy(j+1))));
            end
        end
    end
    for i = 2:Nx-1
        p(i,Ny) = ((2/(dx(i)*(dx(i) + dx(i-1)))) * p(i+1,Ny) ...
            + (2/(dx(i-1)*(dx(i) + dx(i-1)))) * p(i-1,Ny) ...
            + (2/(dy(Ny-1)^2)) * p(i,Ny-1)) / ...
            (2/(dx(i)*dx(i-1)) + 2/(dy(Ny-1)^2) );
    end
    for i = 2:Nx1-1
        p(i,1) = ((2/(dx(i)*(dx(i) + dx(i-1)))) * p(i+1,1) ...
            + (2/(dx(i-1)*(dx(i) + dx(i-1)))) * p(i-1,1) ...
            + (2/(dy(1)^2)) * p(i,2))/ ...
            (2/(dx(i)*dx(i-1))+2/(dy(1)^2));
    end
    p(1,1) = (p(2,1) + p(1,2))/2;
    p(1,Ny) = (p(2,Ny) + p(1,Ny-1))/2;
    iter_p = iter_p + 1;
    p_old  = p;
    for i = 2:Nx-1
        for j = 2:Ny-1
            if cylinder(i-1,j-1) || cylinder(i,j-1) || cylinder(i+1,j-1) ...
                    || cylinder(i-1,j)   || cylinder(i,j)   || cylinder(i+1,j)   ...
                    || cylinder(i-1,j+1) || cylinder(i,j+1) || cylinder(i+1,j+1)
                continue;
            end
            if Wall(i-1,j-1) || Wall(i,j-1) || Wall(i+1,j-1) ...
                    || Wall(i-1,j)   || Wall(i,j)   || Wall(i+1,j)   ...
                    || Wall(i-1,j+1) || Wall(i,j+1) || Wall(i+1,j+1)
                continue;
            end
            denom_p = -(bx(i,j) + by(i,j));
            rhs_p = ax(i,j)*p(i-1,j) + cx(i,j)*p(i+1,j) ...
                + ay(i,j)*p(i,j-1) + cy(i,j)*p(i,j+1) ...
                - RHS(i,j);
            p(i,j) = rhs_p/denom_p;
        end
    end
    err_p = max(abs(p(:) - p_old(:)));
    if ~isfinite(err_p)
        error('diverged at iteration %d.', iter_p);
    end
    if mod(iter_p,500000) == 0
        fprintf(' iter_p %6d   err_p = %.4e\n', iter_p, err_p);
    end
end
t_p = t_p + toc(t3);
fprintf('converged in %d iterations, %.3f s, err = %.3e\n', ...
    iter_p, t_p, err_p);
% Plotting
d5 = abs(X(:,1) - 0.05);
i5 = find(d5 == min(d5), 1);

d9 = abs(X(:,1) - 0.09);
i9 = find(d9 == min(d9), 1);

d10 = abs(X(:,1) - 0.10);
i10 = find(d10 == min(d10), 1);

y_profile = Y(1,:);

figure;
plot(psi(i5,:),  y_profile, 'r-',  'LineWidth', 2);
hold on;
plot(psi(i9,:),  y_profile, 'b--', 'LineWidth', 2);
plot(psi(i10,:), y_profile, 'k-.', 'LineWidth', 2);
hold off;
grid on;
xlabel('\psi');
ylabel('y');
title('Streamfunction Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');

figure;
plot(zeta(i5,:),  y_profile, 'r-',  'LineWidth', 2);
hold on;
plot(zeta(i9,:),  y_profile, 'b--', 'LineWidth', 2);
plot(zeta(i10,:), y_profile, 'k-.', 'LineWidth', 2);
hold off;
grid on;
xlabel('\zeta');
ylabel('y');
title('Vorticity Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');

figure;
plot(u_p(i5,:),  y_profile, 'r-',  'LineWidth', 2);
hold on;
plot(u_p(i9,:),  y_profile, 'b--', 'LineWidth', 2);
plot(u_p(i10,:), y_profile, 'k-.', 'LineWidth', 2);
hold off;
grid on;
xlabel('u');
ylabel('y');
title('U-Velocity Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');

figure;
plot(v_p(i5,:),  y_profile, 'r-',  'LineWidth', 2);
hold on;
plot(v_p(i9,:),  y_profile, 'b--', 'LineWidth', 2);
plot(v_p(i10,:), y_profile, 'k-.', 'LineWidth', 2);
hold off;
grid on;
xlabel('v');
ylabel('y');
title('V-Velocity Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');
 
figure;
plot(p(i5,:),  y_profile, 'r-',  'LineWidth', 2);
hold on;
plot(p(i9,:),  y_profile, 'b--', 'LineWidth', 2);
plot(p(i10,:), y_profile, 'k-.', 'LineWidth', 2);
hold off;
grid on;
xlabel('p');
ylabel('y');
title('P-Pressure Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');
theta_mesh = linspace(0, 2*pi, 100);
cx_plot = L + R * cos(theta_mesh);
cy_plot = R * sin(theta_mesh);

figure;
contourf(X', Y', psi', 60, 'LineStyle', 'none');
colorbar;
colormap(turbo);
hold on;
fill(cx_plot, cy_plot, 'k');
hold off;
xlabel('x');
ylabel('y');
title('Streamfunction Contours');
axis equal;
axis([0 L 0 H]);

figure;
contourf(X', Y', zeta', 100, 'LineStyle', 'none');
colorbar;
colormap(turbo); 
hold on;
fill(cx_plot, cy_plot, 'k');
hold off;
xlabel('x');
ylabel('y');
title('Vorticity Contours');
axis([0 L 0 H]);

figure;
contourf(X', Y', u_p', 60, 'LineStyle', 'none');
colorbar;
colormap(turbo);
hold on;
fill(cx_plot, cy_plot, 'k');
hold off;
xlabel('x');
ylabel('y');
title('Horizontal Velocity (u) Contours');
axis equal;
axis([0 L 0 H]);

figure;
contourf(X', Y', v_p', 60, 'LineStyle', 'none');
colorbar;
colormap(turbo);
hold on;
fill(cx_plot, cy_plot, 'k');
hold off;
xlabel('x');
ylabel('y');
title('Vertical Velocity (v) Contours');
axis equal;
axis([0 L 0 H]);
figure;
contourf(X', Y', p', 60, 'LineStyle', 'none');
colorbar;
colormap(turbo);
hold on;
fill(cx_plot, cy_plot, 'k');
hold off;
xlabel('x');
ylabel('y');
title('Pressure (p) Contours');
axis equal;
axis([0 L 0 H]);
