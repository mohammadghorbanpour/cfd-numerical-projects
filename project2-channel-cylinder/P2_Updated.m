% Converted from MATLAB Live Script (P2_Updated.mlx) to plain .m for readability on GitHub.
clc;
clear;
close all;
L = 10.0;
H = 10.0;
R = 2.0;
AE = 8.0;
Nx = 101;
Ny = 101;
U0 = 1.0;
etax = linspace(-1, 1, Nx);
x = L * 0.5 * (1.0 + tanh(2 * etax) / tanh(2));
etay = linspace(-1, 1, Ny);
y = H * 0.5 * (1.0 + tanh(2 * etay) / tanh(2));
dx = diff(x);
dy = diff(y);
plot(x(1:end-1), dx, 'LineWidth', 1.5, 'Marker', 'o');
title('X Spacing');
ylabel('delta x');
xlabel('x');
plot(y(1:end-1), dy, 'LineWidth', 1.5, 'Marker', 'square');
title('Y Spacing');
ylabel('delta y');
xlabel('y');
[X, Y] = meshgrid(x, y);
Cylinder = (X - L).^2 + Y.^2 <= R^2;
psi = zeros(Ny, Nx);
zeta = zeros(Ny, Nx);
p = zeros(Ny, Nx);
u = zeros(Ny, Nx);
v = zeros(Ny, Nx);
% Boundary Condition
psi(:,1)   = U0 .* y(:);
psi(end,:) = U0 .* H;
psi(1,:)   = 0.0;
psi(Cylinder) = 0.0;
ax = zeros(Ny, Nx);
bx = zeros(Ny, Nx);
cx = zeros(Ny, Nx);
ay = zeros(Ny, Nx);
by = zeros(Ny, Nx);
cy = zeros(Ny, Nx);

for i = 2:Ny-1
    for j = 2:Nx-1
        dxminus = x(j) - x(j-1);
        dxplus = x(j+1) - x(j);
        dyminus = y(i) - y(i-1);
        dyplus = y(i+1) - y(i);
    end
end

tol = 1e-10;
omega = 1.0;
iteration = 1;
err = inf;
while err > tol
iteration = iteration + 1;
psi_old = psi;
zeta_old = zeta;
    for i = 2:Ny-1
        for j = 2:Nx-1
            if Cylinder(i,j)
                psi(i,j) = 0.0;
                zeta(i,j) = 0.0;
                continue
            end

             
            rhs = ax(i,j)*psi(i,j-1) + cx(i,j)*psi(i,j+1) + ...
                  ay(i,j)*psi(i-1,j) + cy(i,j)*psi(i+1,j);

            psi_gs = rhs /  -(bx(i,j) + by(i,j));
 
            psi(i,j) = (1-omega)*psi(i,j) + omega*psi_gs;
        end
    end

    err = max(abs(psi(:) - psi_old(:)));
end

contourf(X, Y, psi, 30, 'LineColor', 'none');
colorbar;
title('Streamfunction psi');
xlabel('x');
ylabel('y');
 
