% Converted from MATLAB Live Script (proj2new.mlx) to plain .m for readability on GitHub.
% Computational Fluid Dynamics – Project 2
% steady state flow in a 2-D channel containing a cylinder  
% Mohammad Ghorbanpour
clc; clear; close all;
L = 0.100;
H = 0.100;
U0 = 1.0;
R = 0.020;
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
psi(1,:) = U0*Y(1,:);
psi(:,end) = U0*H;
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
    psi_yy = 2 * ((dy(Ny-1) + dy(Ny-2))^3 * psi(i,Ny-1) ...
        - dy(Ny-1)^3 * psi(i,Ny-2) ) ...
        / ( dy(Ny-1)^2 * dy(Ny-2) * (dy(Ny-1) + dy(Ny-2))^2 );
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
for i = Nx1:Nx
    for j = 1:Ny1
        if ~Wall(i,j)
            continue
        end
        psi_xx = 2 * ((dx(i-1) + dx(i-2))^3 * psi(i-1,j) ...
            - dx(i-1)^3 * psi(i-2,j) ) ...
            / ( dx(i-1)^2 * dx(i-2) * (dx(i-1) + dx(i-2))^2 );

        psi_yy = 2 * ((dy(j) + dy(j+1))^3 * psi(i,j+1) ...
            - dy(j)^3 * psi(i,j+2) ) ...
            / ( dy(j)^2 * dy(j+1) * (dy(j) + dy(j+1))^2 );
        zeta(i,j) = -(psi_xx + psi_yy);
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
        if ~(Wall(1,j) || cylinder(1,j))
            u_p(1,j) = U0;
            v_p(1,j) = 0.0;
        end
    end

    for i = 1:Nx
        if ~(Wall(i,1) || cylinder(i,1))
            u_p(i,1) = 0.0;
            v_p(i,1) = 0.0;
        end
    end

    for i = 1:Nx
        if ~(Wall(i,Ny) || cylinder(i,Ny))
            v_p(i,Ny) = 0.0;
        end
    end

    for j = 1:Ny
        if CD(j)
            v_p(Nx,j) = 0.0;
        end
    end

    u_p(Wall)     = 0.0;
    v_p(Wall)     = 0.0;
    u_p(cylinder) = 0.0;
    v_p(cylinder) = 0.0;
% Gauss Seidel
Re = 4;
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
    psi(end, CD) = (B_CD.*psi(end-1,CD) - ...
        C_CD.*psi(end-2,CD)) ./ A_CD;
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
        if ~(Wall(1,j) || cylinder(1,j))
            u_p(1,j) = U0;
            v_p(1,j) = 0.0;
        end
    end

    for i = 1:Nx
        if ~(Wall(i,1) || cylinder(i,1))
            u_p(i,1) = 0.0;
            v_p(i,1) = 0.0;
        end
    end

    for i = 1:Nx
        if ~(Wall(i,Ny) || cylinder(i,Ny))
            v_p(i,Ny) = 0.0;
        end
    end

    for j = 1:Ny
        if CD(j)
            v_p(Nx,j) = 0.0;
        end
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
        psi_yy = 2 * ((dy(Ny-1) + dy(Ny-2))^3 * psi(i,Ny-1) ...
            - dy(Ny-1)^3 * psi(i,Ny-2) ) ...
            / ( dy(Ny-1)^2 * dy(Ny-2) * (dy(Ny-1) + dy(Ny-2))^2 );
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
    for i = Nx1:Nx
        for j = 1:Ny1
            if ~Wall(i,j)
                continue
            end
            psi_xx = 2 * ((dx(i-1) + dx(i-2))^3 * psi(i-1,j) ...
                - dx(i-1)^3 * psi(i-2,j) ) ...
                / ( dx(i-1)^2 * dx(i-2) * (dx(i-1) + dx(i-2))^2 );

            psi_yy = 2 * ((dy(j) + dy(j+1))^3 * psi(i,j+1) ...
                - dy(j)^3 * psi(i,j+2) ) ...
                / ( dy(j)^2 * dy(j+1) * (dy(j) + dy(j+1))^2 );
            zeta(i,j) = -(psi_xx + psi_yy);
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
            u_p(i,j) = psi_y;
            v_p(i,j) = -psi_x;
            Den = u_p(i,j)*Cx0(i) + v_p(i,j)*Cy0(j) - nu*(bx(i,j) + by(i,j));
            Num = -(u_p(i,j)*Cxm(i) - nu*ax(i,j))*zeta(i-1,j) ...
                -(u_p(i,j)*Cxp(i) - nu*cx(i,j))*zeta(i+1,j) ...
                -(v_p(i,j)*Cym(j) - nu*ay(i,j))*zeta(i,j-1) ...
                -(v_p(i,j)*Cyp(j) - nu*cy(i,j))*zeta(i,j+1);
            zeta(i,j) = Num / Den; 
        end
    end
    t_zeta = t_zeta + toc(t2);
    err_psi = max(abs(psi(:) - psi_old(:)));
    err_zeta = max(abs(zeta(:) - zeta_old(:)));
    err = max(err_psi, err_zeta);
    if any(~isfinite(psi(:))) || any(~isfinite(zeta(:)))
        error('Solution diverged (NaN/Inf) at iteration %d.', iteration);
    end
    if mod(iteration,1000) == 0
        fprintf('iteration=%d  error psi=%.3e\n error zeta=%.3e\n', iteration, err_psi,err_zeta);
    end
end
% Plotting
[~, i5]  = min(abs(X(:,1) - 0.05));
[~, i9]  = min(abs(X(:,1) - 0.09));
[~, i10] = min(abs(X(:,1) - 0.10));

y_profile = Y(1,:);

figure;
plot(psi(i5,:),  y_profile, 'r-', ...
     psi(i9,:),  y_profile, 'b--', ...
     psi(i10,:), y_profile, 'k-.', 'LineWidth', 2);
grid on;
xlabel('\psi'); ylabel('y');
title('Streamfunction Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');

figure;
plot(zeta(i5,:),  y_profile, 'r-', ...
     zeta(i9,:),  y_profile, 'b--', ...
     zeta(i10,:), y_profile, 'k-.', 'LineWidth', 2);
grid on;
xlabel('\zeta'); ylabel('y');
title('Vorticity Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');

figure;
plot(u_p(i5,:),  y_profile, 'r-', ...
     u_p(i9,:),  y_profile, 'b--', ...
     u_p(i10,:), y_profile, 'k-.', 'LineWidth', 2);
grid on;
xlabel('u'); ylabel('y');
title('U-Velocity Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');

figure;
plot(v_p(i5,:),  y_profile, 'r-', ...
     v_p(i9,:),  y_profile, 'b--', ...
     v_p(i10,:), y_profile, 'k-.', 'LineWidth', 2);
grid on;
xlabel('v'); ylabel('y');
title('V-Velocity Profiles');
legend('x = 0.05', 'x = 0.09', 'x = 0.10');

theta_mesh = linspace(0, 2*pi, 100);
cx_plot = L + R * cos(theta_mesh);
cy_plot = R * sin(theta_mesh);

figure;
contourf(X', Y', psi', 60, 'LineStyle', 'none');
colorbar; colormap(jet);
hold on; fill(cx_plot, cy_plot, 'k'); hold off;
xlabel('x'); ylabel('y');
title('Streamfunction Contours');
axis equal; axis([0 L 0 H]);

figure;
contourf(X', Y', zeta', 100, 'LineStyle', 'none');
colorbar; colormap(turbo);
hold on; fill(cx_plot, cy_plot, 'k'); hold off;
clim(prctile(zeta(:), [1 99]));
xlabel('x'); ylabel('y');
title('Vorticity Contours');
axis equal; axis([0 L 0 H]);

figure;
contourf(X', Y', u_p', 60, 'LineStyle', 'none');
colorbar; colormap(jet);
hold on; fill(cx_plot, cy_plot, 'k'); hold off;
xlabel('x'); ylabel('y');
title('Horizontal Velocity (u) Contours');
axis equal; axis([0 L 0 H]);

figure;
contourf(X', Y', v_p', 60, 'LineStyle', 'none');
colorbar; colormap(jet);
hold on; fill(cx_plot, cy_plot, 'k'); hold off;
xlabel('x'); ylabel('y');
title('Vertical Velocity (v) Contours');
axis equal; axis([0 L 0 H]);

