% Converted from MATLAB Live Script (initialguesses.mlx) to plain .m for readability on GitHub.
clear; clc; close all;

% Exact Data (Cengel Table 10-3)
eta_ex = [0, 0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.4, 1.6, 1.8, 2.0, 2.4, 2.8, 3.0, 3.5, 4.0, 4.5, 5.0, 6.0, 7.0, 8.0, 10.0];
v_ex   = [0.33206, 0.33198, 0.33147, 0.33008, 0.32739, 0.32301, 0.31659, 0.30787, 0.29666, 0.28293, 0.26675, 0.22809, 0.18401, 0.16136, 0.10777, 0.06423, 0.03398, 0.01591, 0.00240, 0.00022, 0.00001, 0.00000];
u_ex   = [0.00000, 0.06641, 0.13276, 0.19894, 0.26471, 0.32978, 0.39378, 0.45626, 0.51676, 0.57476, 0.62977, 0.72898, 0.81151, 0.84604, 0.91304, 0.95552, 0.97951, 0.99154, 0.99897, 0.99992, 1.00000, 1.00000];
f_ex   = [0.00000, 0.00664, 0.02656, 0.05973, 0.10611, 0.16557, 0.23795, 0.32298, 0.42032, 0.52952, 0.65002, 0.92229, 1.23098, 1.39681, 1.83770, 2.30574, 2.79013, 3.28327, 4.27962, 5.27923, 6.27921, 8.27921];
 
eta_max = 10;

% Mesh 1 
eta1 = 0:0.5:eta_max;

% Mesh 2 
eta2 = 0:0.05:eta_max;

% Mesh 3 
N = length(eta2); 
r = 1.02;
h1 = eta_max * (r - 1) / (r^(N-1) - 1);
eta3 = zeros(1, N);
for j = 2:N
    eta3(j) = eta3(j-1) + h1 * r^(j-2);
end
eta3(end) = eta_max; 

meshes = {eta1, eta2, eta3};
mesh_names = {'Mesh 1: Uniform (dh=0.5)', 'Mesh 2: Uniform (dh=0.05)', 'Mesh 3: Stretched (r=1.02)'};
guess_names = {'1. Linear', '2. Trig', '3. Exponential', '4. Pohlhausen'};
 
sol_u = cell(1, 3);
sol_eta = cell(1, 3);
 
for m = 1:3
    eta = meshes{m};
    
    fprintf('\n========================================================================================================\n');
    fprintf('%s (Nodes = %d)\n', mesh_names{m}, length(eta));
    fprintf('--------------------------------------------------------------------------------------------------------\n');
    fprintf('%-15s | %-5s | %-10s | %-12s | %-12s | %-12s | %-12s\n', ...
        'Initial Guess', 'Iter', 'f"(0)', 'Err f"(0)', 'Max Err f', 'Max Err u', 'Max Err v');
    fprintf('--------------------------------------------------------------------------------------------------------\n');
    
    for g = 1:4
        [f_ig, u_ig, v_ig] = get_initial_guess(eta, g);
        [f_sol, u_sol, v_sol, iter] = Block_Thomas_IG(eta, f_ig, u_ig, v_ig);
         
        f_int = interp1(eta, f_sol, eta_ex, 'spline');
        u_int = interp1(eta, u_sol, eta_ex, 'spline');
        v_int = interp1(eta, v_sol, eta_ex, 'spline');
        
        err_fpp0 = abs(v_sol(1) - 0.33206);
        err_f = max(abs(f_int - f_ex));
        err_u = max(abs(u_int - u_ex));
        err_v = max(abs(v_int - v_ex));
        
        fprintf('%-15s | %-5d | %-10.5f | %-12.2e | %-12.2e | %-12.2e | %-12.2e\n', ...
            guess_names{g}, iter, v_sol(1), err_fpp0, err_f, err_u, err_v);
         
        if g == 3 
            sol_u{m} = u_sol;
            sol_eta{m} = eta;
        end
    end
    fprintf('========================================================================================================\n');
end

% Plot 1: Initial Guesses (Shown on Mesh 2)
figure('Color', 'w', 'Position', [100 100 700 500]);
[f1, u1, v1] = get_initial_guess(eta2, 1);
[f2, u2, v2] = get_initial_guess(eta2, 2);
[f3, u3, v3] = get_initial_guess(eta2, 3);
[f4, u4, v4] = get_initial_guess(eta2, 4);

plot(eta_ex, u_ex, 'ks', 'MarkerSize', 7, 'MarkerFaceColor', 'y', 'DisplayName', 'Table 10-3 (Exact)'); hold on;
plot(eta2, u1, '-',  'LineWidth', 2, 'DisplayName', 'Linear');
plot(eta2, u2, '--', 'LineWidth', 2, 'DisplayName', 'Trigonometric');
plot(eta2, u3, '-.', 'LineWidth', 2, 'DisplayName', 'Exponential');
plot(eta2, u4, ':',  'LineWidth', 2, 'DisplayName', 'Pohlhausen');
grid on; ylabel('Dimensionless Velocity, u = f''(\eta)', 'FontSize', 12); xlabel('Similarity Variable, \eta', 'FontSize', 12);
title('Comparison of Initial Guesses', 'FontSize', 14);
legend('Location', 'southeast'); xlim([0 10]); ylim([0 1.05]);

% Plot 2: Final Converged Profiles vs Exact Data
figure('Color', 'w', 'Position', [150 150 700 500]);
plot(eta_ex, u_ex, 'ks', 'MarkerSize', 8, 'MarkerFaceColor', 'y', 'DisplayName', 'Table 10-3 (Exact)'); hold on;
plot(sol_eta{1}, sol_u{1}, 'o', 'MarkerSize', 5, 'LineWidth', 1.2, 'DisplayName', mesh_names{1});
plot(sol_eta{2}, sol_u{2}, 'r-', 'LineWidth', 1.5, 'DisplayName', mesh_names{2});
plot(sol_eta{3}, sol_u{3}, 'k--', 'LineWidth', 1.5, 'DisplayName', mesh_names{3});
grid on; ylabel('Dimensionless Velocity, u = f''(\eta)', 'FontSize', 12); xlabel('Similarity Variable, \eta', 'FontSize', 12);
title('Converged Velocity Profiles Across Meshes', 'FontSize', 14);
legend('Location', 'southeast'); xlim([0 10]); ylim([0 1.05]);

 
function [f, u, v] = get_initial_guess(eta, type)
    J = length(eta);
    eta_max = eta(end);
    switch type
        case 1 % Linear
            u = eta / eta_max;
            v = ones(1, J) / eta_max;
            f = 0.5 * (eta.^2) / eta_max;
        case 2 % Trig
            C = pi / (2 * eta_max);
            u = sin(C * eta);
            v = C * cos(C * eta);
            f = (1 - cos(C * eta)) / C;
        case 3 % Exponential
            u = 1 - exp(-eta);
            v = exp(-eta);
            f = eta + exp(-eta) - 1;
        case 4 % Pohlhausen
            dT = 5.0;
            xi = min(eta / dT, 1.0); 
            u = 2*xi - 2*xi.^3 + xi.^4;
            v = (2 - 6*xi.^2 + 4*xi.^3) / dT;
            f = dT * (xi.^2 - 0.5*xi.^4 + 0.2*xi.^5);
            for i = 1:J
                if eta(i) > dT
                    v(i) = 0;
                    f(i) = f(i-1) + (eta(i)-eta(i-1)); 
                end
            end
    end
    u(1)=0; f(1)=0; u(J)=1;
end
 
function [f, u, v, iter] = Block_Thomas_IG(eta, f, u, v)
    J = length(eta);
    epsilon = 1e-10; 
    max_iter = 1000; 

    A = zeros(3,3,J); B = zeros(3,3,J); C = zeros(3,3,J);
    b_star = zeros(3,3,J); R = zeros(3,J); d_star = zeros(3,J);
    DELTA = zeros(3,J); h = zeros(1,J);
    t_f = zeros(1,J); t_v = zeros(1,J); s_f = zeros(1,J); s_v = zeros(1,J);

    for iter = 1:max_iter
        % j = 1 
        h(1) = eta(2) - eta(1); 
        s_f(1) = h(1)/4 * v(1); 
        s_v(1) = h(1)/4 * f(1);
        B(:,:,1) = [1, 0, 0; 0, 0, 1; 0, -h(1)/2, -1];  
        C(:,:,1) = [0, 0, 0; 0, 0, 0; 0, -h(1)/2, 1]; 
        R(:,1)   = [-f(1); -u(1); -(u(2) - u(1) - (h(1)/2)*(v(2) + v(1)))];
                   
        b_star(:,:,1) = B(:,:,1);
        d_star(:,1)   = R(:,1);
        
        % j = 2 to J-1 
        for j = 2:J-1
            h(j) = eta(j+1) - eta(j);
            t_f(j) = h(j-1)/4 * v(j); t_v(j) = h(j-1)/4 * f(j);
            s_f(j) = h(j)/4 * v(j);   s_v(j) = h(j)/4 * f(j);   
            
            A(:,:,j) = [s_f(j-1), s_v(j-1)-1, 0; -1, 0, -h(j-1)/2; 0, 0, 0];
            B(:,:,j) = [t_f(j), t_v(j)+1, 0; 1, 0, -h(j-1)/2; 0, -h(j)/2, -1];
            C(:,:,j) = [0, 0, 0; 0, 0, 0; 0, -h(j)/2, 1];
                   
            R(:,j) = [-v(j) + v(j-1) - (h(j-1)/4)*(v(j)*f(j) + v(j-1)*f(j-1));
                      (f(j-1) - f(j) + (h(j-1)/2)*(u(j-1) + u(j)));
                      (u(j) - u(j+1) + (h(j)/2)*(v(j+1) + v(j)))]; 
                       
            factor = A(:,:,j) / b_star(:,:,j-1);
            b_star(:,:,j) = B(:,:,j) - factor * C(:,:,j-1);
            d_star(:,j)   = R(:,j) - factor * d_star(:,j-1);
        end
        
        % j = J 
        h(J) = eta(J) - eta(J-1);
        t_f(J) = h(J-1)/4 * v(J); t_v(J) = h(J-1)/4 * f(J);
        s_f(J) = h(J)/4 * v(J);   s_v(J) = h(J)/4 * f(J); 

        A(:,:,J) = [s_f(J-1), s_v(J-1)-1, 0; -1, 0, -h(J-1)/2; 0, 0, 0];
        B(:,:,J) = [t_f(J), t_v(J)+1, 0; 1, 0, -h(J-1)/2; 0, 0, 1];
                     
        R(:,J) = [v(J-1) - v(J) - (h(J-1)/4)*(v(J)*f(J) + v(J-1)*f(J-1));
                  (f(J-1) - f(J) + (h(J-1)/2)*(u(J-1) + u(J))); 0];
                   
        factor = A(:,:,J) / b_star(:,:,J-1);
        b_star(:,:,J) = B(:,:,J) - factor * C(:,:,J-1);
        d_star(:,J)   = R(:,J) - factor * d_star(:,J-1);
         
        DELTA(:,J) = b_star(:,:,J) \ d_star(:,J);
        for i = J-1:-1:1
            DELTA(:,i) = b_star(:,:,i) \ (d_star(:,i) - C(:,:,i) * DELTA(:,i+1));
        end
       
        f = f + DELTA(1,:); v = v + DELTA(2,:); u = u + DELTA(3,:);
        
        if max(abs(DELTA(:))) < epsilon
            return;
        end
    end
    error('Convergence not reached.');
end 
