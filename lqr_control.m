clc; clear; close all;

run("system_model.m");
run("linear_model.m");

n = length(M);       % Number of generators (16)
nx = 2*n;            % Number of states (32)

% --------------------------------------------------------------------
Q = zeros(32);

Q(20,20) = 10;
Q(21,21) = 10;
Q(26,26) = 10;
Q(29,29) = 10;

R = 0.8*eye(16);

r = zeros(32,1);
r([20 21 26 29]) = 0.1*20*2*pi;

tf = 120;
H = zeros(32);

K_terminal = H;
s_terminal = -H*r;

y0_backward = [K_terminal(:); s_terminal];

sol_backward = ode45(@(t,y) ...
    dre_tracking(t,y,A,B,Q,R,r, nx), ...
    [tf 0],y0_backward);

% 5. Initial condition
xe = [delta0; omega0];
x0 = xe;
x0(1) = x0(1) + deg2rad(2);

% 6. Nonlinear simulation
tspan = [0 tf];

f = @(t,x) f_lqr(t,x,M,d,W,ei,ej, ...
    u0,sol_backward,R,B,xe, n, nx);
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
[t,x] = ode45(f,tspan,x0, opts);

% 7. Plot angle deviations
delta = x(:,1:n);
omega = x(:,n+1:2*n);

figure;
subplot(1,2,1);
plot(t,rad2deg(delta-delta0'),'LineWidth',1.2);
grid on;
xlabel('Time (s)');
ylabel('Angle Deviation (deg)');
title('LQR Controlled Rotor Angles');

% 8. Plot frequency deviations
subplot(1,2,2);
plot(t,omega(:,[4 5 10 13])/(2*pi),'LineWidth',1.2);
hold off;
xlabel('Time (s)');
ylabel('Frequency Deviation (Hz)');
title('LQR Controlled Frequency');

function dx = f_lqr(t,x,M,d,W,ei,ej,u0,sol_backward,R,B,xe, n, nx)

delta = x(1:n);
omega = x(n+1:2*n);

Pe = zeros(n,1);

for k = 1:length(ei)
    i = ei(k);
    j = ej(k);

    Pij = sin(delta(i)-delta(j))/W(i,j);

    Pe(i) = Pe(i) + Pij;
    Pe(j) = Pe(j) - Pij;
end

% Deviation from nominal equilibrium
xdev = x-xe;

% Interpolate time-varying controller gains
y_interp = deval(sol_backward,t);

K = reshape(y_interp(1:nx*nx),nx,nx);
s = y_interp(nx*nx+1:end);

% LQR tracking control
du = -(R\(B'*(K*xdev+s)));

% Total mechanical input
u = u0 + du;

% Nonlinear dynamics
ddelta = omega;
domega = (u-d.*omega-Pe)./M;

dx = [ddelta; domega];
end

% This function computes the derivatives for the DRE and the 's' vector.
function dydt = dre_tracking(t, y, A, B, Q, R, r, nx)
    n = size(A, 1);
    K = reshape(y(1:nx*nx), nx, nx);
    s = y(nx*nx+1:end);
    dKdt = -(A'*K + K*A - K*B*(inv(R)*B')*K + Q);  %DRE (4ODE)
    dsdt = -( (A - B*(inv(R)*B')*K)'*s - Q*r );  % ds/dt = -(A' - KBR^-1B')s + Qr (2ODE)
    dydt = [dKdt(:); dsdt];     % Combine into a single column vector
end