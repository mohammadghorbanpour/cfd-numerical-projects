% Converted from MATLAB Live Script (P1.mlx) to plain .m for readability on GitHub.
% Computational Fluid Dynamics – Project 1
% Boundary-Layer Analysis over a Semi-Infinite Flat Plate
% Mohammad Ghorbanpour
clear;
clc;
close all;


eta_max = 10; 


% Case 1: Uniform Mesh (DELTA eta = 0.5) 
eta1 = 0:0.5:eta_max;


% Case 2: Uniform Mesh (DELTA eta = 0.05)
eta2 = 0:0.05:eta_max;



% Case 3: non Uniform Mesh 
N = length(eta2); 
r = 1.02;
h1 = eta_max * (r - 1) / (r^(N-1) - 1);
eta3 = zeros(1, N);
eta3(1) = 0;
for j = 2:N
eta3(j) = eta3(j-1) + h1 * r^(j-2);
end


function [f, u, v] = Block_Thomas(eta)
    J = length(eta);
    epsilon = 10^(-12);
    max_iteration = 1000; 
    
   % Initial guesses
   u = ones(1,J)*100;
   v = exp(-eta);
   f = ones(1,J);
   u(1) = 0;
   u(J) = 1;
   f(1) = 0;
    A      = zeros(3,3,J);
    B      = zeros(3,3,J);
    C      = zeros(3,3,J);
    b_star = zeros(3,3,J);
    R      = zeros(3,J);
    d_star = zeros(3,J);
    DELTA  = zeros(3,J); 


    h   = zeros(1,J);
    t_f = zeros(1,J);
    t_v = zeros(1,J);
    s_f = zeros(1,J);
    s_v = zeros(1,J);


    converged = false; 


    for iteration = 1:max_iteration
        
        % Wall Node (j=1) 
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
            h(j) = eta(j+1) - eta(j);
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
        
        % Freestream Node (j = J) 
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
        DELTA(:, J) = b_star(:,:,J) \ d_star(:,J);
        
        for i = J-1:-1:1
            DELTA(:, i) = b_star(:, :, i) \ (d_star(:, i) - C(:, :, i) * DELTA(:, i+1));
        end
       
        f = f + DELTA(1,:);
        v = v + DELTA(2,:);
        u = u + DELTA(3,:);
        
        if max(abs(DELTA(:))) < epsilon
            converged = true;
            fprintf('  -> Converged in %d iterations.\n', iteration);
            break;
        end
    end


    if ~converged
        error('Convergence not reached within %d iterations.', max_iteration);
    end
end
 


[f1, u1, v1] = Block_Thomas(eta1);

figure('Color', [1 1 1]);
plot(eta1, u1, 'o-', 'LineWidth', 1.5, 'MarkerSize', 5, 'Color', [0.8 0.1 0.1]);
grid on;
ylabel('Dimensionless Velocity, u = f''(\eta)', 'FontSize', 11);
xlabel('Similarity Variable, \eta', 'FontSize', 11);
title('Case 1: Uniform Mesh (\Delta\eta = 0.5)', 'FontSize', 12);
xlim([0 eta_max]);
ylim([0 1.05]);

[f2, u2, v2] = Block_Thomas(eta2);

figure('Color', [1 1 1]);
plot(eta2, u2, 's-', 'LineWidth', 1.2, 'MarkerSize', 3, 'Color', [0.0 0.4 0.8]);
grid on;
ylabel('Dimensionless Velocity, u = f''(\eta)', 'FontSize', 11);
xlabel('Similarity Variable, \eta', 'FontSize', 11);
title('Case 2: Uniform Mesh (\Delta\eta = 0.05)', 'FontSize', 12);
xlim([0 eta_max]);
ylim([0 1.05]);

[f3, u3, v3] = Block_Thomas(eta3);

figure('Color', [1 1 1]);
plot(eta3, u3, 'd--', 'LineWidth', 2.0, 'MarkerSize', 4, 'Color', [0.1 0.6 0.1]);
grid on;
ylabel('Dimensionless Velocity, u = f''(\eta)', 'FontSize', 11);
xlabel('Similarity Variable, \eta', 'FontSize', 11);
title('Case 3: Non-uniform Stretched Mesh', 'FontSize', 12);
xlim([0 eta_max]);
ylim([0 1.05]);

figure('Color', [1 1 1]);

plot(eta3, u3, '--', 'LineWidth', 5, 'MarkerSize', 15,'Color', [0 0  1], 'DisplayName', 'Case 3: Non-uniform'); 
hold on;
plot(eta2, u2, 's-', 'LineWidth', 1.2, 'MarkerSize', 4, 'DisplayName', 'Case 2: Uniform (\Delta\eta = 0.05)');
plot(eta1, u1, 'o', 'LineWidth', 1.5, 'MarkerSize', 6, 'DisplayName', 'Case 1: Uniform (\Delta\eta = 0.5)');

grid on;
ylabel('Dimensionless Velocity, u = f''(\eta)', 'FontSize', 11);
xlabel('Similarity Variable, \eta', 'FontSize', 11);
title('Blasius Boundary-Layer Velocity Profiles', 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 10);
xlim([0 eta_max]);
ylim([0 1.05]);

grid on;
ylabel('Dimensionless Velocity, u = f''(\eta)', 'FontSize', 11);
xlabel('Similarity Variable, \eta', 'FontSize', 11);
title('Blasius Boundary-Layer Velocity Profiles', 'FontSize', 12);
legend('Location', 'northwest', 'FontSize', 10);
xlim([0 eta_max]);
ylim([0 1.05]);
% coefficents for calculating wall shear stress
tau1 = v1(1);
fprintf('%.6f\n',tau1)
tau2 = v2(1);
fprintf('%.6f\n', tau2)
tau3 = v3(1);
fprintf('%.6f\n', tau3)
% coefficents for calculating skin friction coefficient
C_f1 = 2*v1(1);
fprintf('%.6f\n', C_f1)
C_f2 = 2*v2(1);
fprintf('%.6f\n', C_f2)
C_f3 = 2*v3(1);
fprintf('%.6f\n', C_f3)
idx = 1:1:length(eta1);
T1_reduced = table(eta1(idx)',f1(idx)',u1(idx)',v1(idx)',...
'VariableNames',{'eta','f','fp','fpp'})

idx = 1:1:length(eta2);
T2_reduced = table(eta2(idx)',f2(idx)',u2(idx)',v2(idx)',...
'VariableNames',{'eta','f','fp','fpp'})
idx = 1:1:length(eta3);
T3_reduced = table(eta3(idx)',f3(idx)',u3(idx)',v3(idx)',...
'VariableNames',{'eta','f','fp','fpp'})
hold off
plot(eta3,f3)
