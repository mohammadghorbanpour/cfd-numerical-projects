% Converted from MATLAB Live Script (guide.mlx) to plain .m for readability on GitHub.
% Computational Fluid Dynamics – Project 1
% Boundary-Layer Analysis over a Semi-Infinite Flat Plate
% Mohammad Ghorbanpour
clear;
clc;
close all;
eta_max = 10; 
eta = 0:0.5:eta_max;
hj = eta(2)-eta(1);
J = length(eta);
epsilon = 10^(-8);
max_iteration = 1000; 
% initial guesses
u = eta / eta_max;
f = 0.5 * (eta.^2) / eta_max;
v = ones(1, J) / eta_max;

A      = zeros(3,3,J);
B      = zeros(3,3,J);
C      = zeros(3,3,J);
b_star = zeros(3,3,J);
R      = zeros(3,J);
d_star = zeros(3,J);
delta  = zeros(3,J);

h   = zeros(1,J);
t_f = zeros(1,J);
t_v = zeros(1,J);
s_f = zeros(1,J);
s_v = zeros(1,J);

converged = false; 

for iteration = 1:max_iteration
    
    %  Wall Node (j=1) 
    h(1) = eta(2) - eta(1); 
    s_f(1) = h(1)/4 * v(1); 
    s_v(1) = h(1)/4 * f(1);
    B(:, :, 1) = [1,  0,  0;
                  0,  0,  1;
                  0, -h(1)/2, -1];  
              
    C(:, :, 1) = [0,  0,  0;
                  0,  0,  0;
                  0, -h(1)/2,  1]; 
              
    R(:, 1) = [-f(1);
               -u(1);
               -(u(2) - u(1) - (h(1)/2)*(v(2) + v(1)))];
               
    b_star(:, :, 1) = B(:, :, 1);
    d_star(:, 1) = R(:, 1);
    
    % Internal Nodes 
    for j = 2:J-1
        h(j) = eta(j) - eta(j-1);
        t_f(j) = h(j-1)/4 * v(j);
        t_v(j) = h(j-1)/4 * f(j);
        s_f(j) = h(j)/4 * v(j);    
        s_v(j) = h(j)/4 * f(j);   
        
        A(:, :, j) = [s_f(j-1), s_v(j-1)-1, 0;
                     -1,        0,         -h(j-1)/2;
                      0,        0,          0];
               
        B(:, :, j) = [t_f(j),   t_v(j)+1,   0;
                      1,        0,         -h(j-1)/2;
                      0,       -h(j)/2,    -1];
               
        C(:, :, j) = [0,        0,          0;
                      0,        0,          0;
                      0,       -h(j)/2,     1];
               
        R(:, j) = [-v(j) + v(j-1) - (h(j-1)/4)*(v(j)*f(j) + v(j-1)*f(j-1));
                   (+f(j-1) - f(j) + (h(j-1)/2)*(u(j-1) + u(j)));
                   (+u(j) - u(j+1) + (h(j)/2)*(v(j+1) + v(j)))]; 
                   
        factor = A(:, :, j) / b_star(:, :, j-1);
        b_star(:, :, j) = B(:, :, j) - factor * C(:, :, j-1);
        d_star(:, j) = R(:, j) - factor * d_star(:, j-1);
    end
    
    %  Freestream Node (j = J) 
    h(J) = eta(J) - eta(J-1);
    t_f(J) = h(J-1)/4 * v(J);
    t_v(J) = h(J-1)/4 * f(J);
    s_f(J) = h(J)/4 * v(J);
    s_v(J) = h(J)/4 * f(J); 

    A(:, :, J) = [s_f(J-1), s_v(J-1)-1,  0;
                 -1,        0,          -h(J-1)/2;
                  0,        0,           0];
           
    B(:, :, J) = [t_f(J),   t_v(J)+1,    0;
                  1,        0,          -h(J-1)/2;
                  0,        0,           1];
                 
    R(:, J) = [v(J-1) - v(J) - (h(J-1)/4)*(v(J)*f(J) + v(J-1)*f(J-1));
               (+f(J-1) - f(J) + (h(J-1)/2)*(u(J-1) + u(J)));
               0];
               
    factor = A(:,:,J) / b_star(:,:,J-1);
    b_star(:,:,J) = B(:,:,J) - factor * C(:,:,J-1);

    d_star(:,J) = R(:,J) - factor * d_star(:,J-1);
    delta(:, J) = b_star(:,:,J) \ d_star(:,J);
    
    for i = J-1:-1:1
        delta(:, i) = b_star(:, :, i) \ (d_star(:, i) - C(:, :, i) * delta(:, i+1));
    end
   
    f = f + delta(1,:);
    v = v + delta(2,:);
    u = u + delta(3,:);
    
    if max(abs(delta(:))) < epsilon
        converged = true;
        fprintf('Converged in %d iterations.\n', iteration);
        break;
    end
end

if ~converged
    error('Convergence not reached within %d iterations.', max_iteration);
end
figure('Color', [1 1 1]);
plot(u, eta, 'o-', 'LineWidth', 1.5, 'MarkerSize', 4, 'DisplayName', '\Delta\eta = 0.5 (Uniform)'); hold on;
grid on;
xlabel('Dimensionless Velocity, u = f''(\eta)', 'FontSize', 11);
ylabel('Similarity Variable, \eta', 'FontSize', 11);
title('Blasius Boundary-Layer Velocity Profiles via Keller-Box Method', 'FontSize', 12);
legend('Location', 'Southeast', 'FontSize', 10);
ylim([0 eta_max]);
xlim([0 1.05]);
