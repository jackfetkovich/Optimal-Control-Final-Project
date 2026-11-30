clc;
clear;
close all;
%% MATLAB code to solve DRE (backward solution)

run("system_model.m");
run("linear_model.m");


%A = [0 1; 0 0];     %Plant State Matrix
%B = [0; 1];         %Plant Input
%Q = [8 0; 0 2];     %State Cost
%R = 3;              %Control cost
%r = [2; 0];         %Tracking reference vector 

Q = zeros(32);
Q(20,20) = 10;
Q(21,21) = 10;
Q(26,26) = 10;
Q(29,29) = 10;

R = 0.8*eye(16);

r = zeros(32,1);
r([20 21 26 29]) = 0.1*60*2*pi;

tf = 60;            % Final time 
H = zeros(32);     % Terminal cost on K
H(20,20) = 10;
H(21,21) = 10;
H(26,26) = 10;
H(29,29) = 10;

xe = [delta0; omega0];
x_0 = xe;
x_0(1) = x_0(1) + deg2rad(2);
x_0 = x_0 - xe;

n = size(A, 1);     %Number of plant states

% Terminal conditions for K and s at t=tf
K_terminal = H;
s_terminal = -H * r;

y0_backward = [K_terminal(:); s_terminal];  % Create a single state vector for the ODE solver

tspan_backward = [tf 0];    % Define the time span for backward integration

% Given A,B,Q,R, r solve the DRE for K(t) and s(t) and start from end
sol_backward = ode45(@(t, y) dre_tracking(t, y, A, B, Q, R, r), tspan_backward, y0_backward);

% Extract the time and state arrays from the solution structure.
t_backward = sol_backward.x;
y_backward = sol_backward.y.'; % Transpose states as row matrix

% The solution at t=0 is the last row of the output, which gives us the
% initial conditions for the controller gains in forward time.
K0 = reshape(y_backward(end, 1:n*n), n, n);
s0 = y_backward(end, n*n+1:end);

fprintf('Initial Controller Gain Matrix K(0):\n');
disp(K0); %Check for symmetric
fprintf('Initial Controller Vector s(0):\n');
disp(s0);

% Now that we have the time-varying gains K(t) and s(t) from the backward
% pass, we can simulate the closed-loop system forward in time.
% The 'sol_backward' structure from ode45 can be used directly with deval
% to interpolate the gains at any time 't' during the forward simulation.

% Define the time span for the forward simulation
tspan_forward = [0 tf];

% Call the ODE solver for the plant, pass the backward solution which has the controller gains.
[t_forward, x_plant_forward] = ode45(@(t, x_plant) plant_ode(t, x_plant, sol_backward, A, B, R, n), tspan_forward, x_0);

% Plot K(t) elements over time
figure(1);
K_solution = y_backward(:, 1:n*n);
k11 = K_solution(:, 1);
k12 = K_solution(:, 2);
k22 = K_solution(:, 4); 
plot(flip(t_backward), k11, 'b-', 'LineWidth', 1.5);  %Flip as t_backward is in descending order
hold on;
plot(flip(t_backward), k12, 'r-', 'LineWidth', 1.5);
plot(flip(t_backward), k22, 'g-', 'LineWidth', 1.5);
grid on;
title('Controller Gains K(t) (Solved Backward)');
xlabel('Time (s)');
ylabel('Gain Value');
legend('k_{11}', 'k_{12}', 'k_{22}');
set(gca, 'FontSize', 12);

% Plot s(t) elements over time
figure(2);
s_sol = y_backward(:, n*n+1:end);
plot(flip(t_backward), s_sol, 'LineWidth', 1.5);
grid on;
title('Controller Vector s(t) (Solved Backward)');
xlabel('Time (s)');
ylabel('s Value');
legend('s_1', 's_2');
set(gca, 'FontSize', 12);

% Plot the plant's state trajectories
figure(3);
subplot(2,1,1);
plot(t_forward, x_plant_forward(:, 1), 'k', 'LineWidth', 1.5);
hold on;
plot(t_forward, r(1)*ones(size(t_forward)), 'r--', 'LineWidth', 1.5); %Plot reference
grid on;
title('System State: Position');
ylabel('Position x_1');
legend('Actual Position', 'Reference Position');
set(gca, 'FontSize', 12);

subplot(2,1,2);
plot(t_forward, x_plant_forward(:, 2), 'k', 'LineWidth', 1.5);
hold on;
plot(t_forward, r(2)*ones(size(t_forward)), 'r--', 'LineWidth', 1.5);   %Plot reference
grid on;
title('System State: Velocity');
xlabel('Time (s)');
ylabel('Velocity x_2');
legend('Actual Velocity', 'Reference Velocity');
set(gca, 'FontSize', 12);

% Now we try to use ARE and solve for K and s and check if we get accurate tracking or not

[K_are, ~, ~] = care(A, B, Q, R);  %Calculate gain matrix
fprintf('Steady-State Gain Matrix K_are:\n');
disp(K_are);
A_cl_are = A - B*(R\B')*K_are;      
s_are = A_cl_are'\(Q * r);
fprintf('Steady-State Vector s_are:\n');
disp(s_are);

%Use these calculated K and s to find the state trajectories
[t_forward_are, x_plant_are] = ode45(@(t, x_plant) plant_ode_are(t, x_plant, K_are, s_are, A, B, R), tspan_forward, x_0);

% Plot the final comparison of state trajectories from DRE and ARE
figure(4);
% Position Plot
subplot(2,1,1);
plot(t_forward, x_plant_forward(:, 1), 'b-', 'LineWidth', 2);
hold on;
plot(t_forward, x_plant_are(:, 1), 'g--', 'LineWidth', 2);
plot(t_forward, r(1)*ones(size(t_forward)), 'r:', 'LineWidth', 1.5);
grid on;
ylabel('Position x_1');
legend('Optimal LQR (DRE)', 'Optimal LQR (ARE)', 'Reference');
set(gca, 'FontSize', 12);

% Velocity Plot
subplot(2,1,2);
plot(t_forward, x_plant_forward(:, 2), 'b-', 'LineWidth', 2);
hold on;
plot(t_forward, x_plant_are(:, 2), 'g--', 'LineWidth', 2);
plot(t_forward, r(2)*ones(size(t_forward)), 'r:', 'LineWidth', 1.5);
grid on;
xlabel('Time (s)');
ylabel('Velocity x_2');
legend('Optimal LQR (DRE)', 'Optimal LQR (ARE)', 'Reference');
set(gca, 'FontSize', 12);



%% 

 % This function computes the derivatives for the DRE and the 's' vector.
function dydt = dre_tracking(t, y, A, B, Q, R, r)
    n = size(A, 1);
    K = reshape(y(1:n*n), n, n);
    s = y(n*n+1:end);
    dKdt = -(A'*K + K*A - K*B*(inv(R)*B')*K + Q);  %DRE (4ODE)
    dsdt = -( (A - B*(inv(R)*B')*K)'*s - Q*r );  % ds/dt = -(A' - KBR^-1B')s + Qr (2ODE)
    dydt = [dKdt(:); dsdt];     % Combine into a single column vector
end

% This function models the plant dynamics under LQR control.
function dx_plant_dt = plant_ode(t, x_plant, sol, A, B, R, n)
    y_interp = deval(sol, t);        % Interpolate to find K and s at the current time 't'
    K = reshape(y_interp(1:n*n), n, n);
    s = y_interp(n*n+1:end);
    u = -(inv(R)*B') * (K * x_plant + s);    % LQR tracking control: u = -R^-1*B'*(K*x + s)
    dx_plant_dt = A * x_plant + B * u;   % Simulate: x_dot = Ax + Bu
end

function dx_plant_dt = plant_ode_are(~, x_plant, K_are, s_are, A, B, R)
    u = -(R\B') * (K_are * x_plant + s_are);
    dx_plant_dt = A * x_plant + B * u;
end
