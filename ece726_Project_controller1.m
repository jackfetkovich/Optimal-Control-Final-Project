clc; clear; close all;

run("system_model.m");
run("linear_model.m");

n = 16;
trackedGens = [4 5 10 13];

C = zeros(4,2*n);

for k = 1:4
    C(k,n+trackedGens(k)) = 1;
end

ry = 0.1*ones(4,1);

% Construct weighting matrices
q_omega = 1000;

Qy = q_omega*eye(4);

Q = C'*Qy*C;
Q2 = eye(16);
Q = blkdiag(zeros(16,16),eye(16))+Q;
r_mult = 0.1;
R = r_mult*eye(n);

% Remove common angle mode
T = null(ones(1,n));
H = blkdiag(T',eye(n));
A_red = H*A*H';
B_red = H*B;
C_red = C*H';
Q_red = H*Q*H';

% Solve algebraic Riccati equation
[F_red,P,eigCL] = lqr(A_red,B_red,Q_red,R);
Acl_red = A_red-B_red*F_red;

% Calculate tracking bias matrix

Pi = Acl_red'\(C_red'*Qy);
S = -(R\B_red')*Pi;

% Recover full-state feedback gain

F = F_red*H;
Acl = A-B*F;

%initial conditions

xe = [delta0; omega0];
x0 = xe;

%For repeatable randomness in initial conditions
rng(9);

for i=1:16
    x0(i) = x0(i) + deg2rad(30*rand-15);
end

for i=17:32
    x0(i) = x0(i) + 0.3*(2*rand-1);
end

x0_dev = x0 - xe;

%simulate non-linear system
t_sim = 0:0.05:60;

f = @(t,x) f_lqr(t,x,M,d,W,ei,ej, ...
    u0,F,S,ry,xe);

opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
[t,x] = ode45(f,t_sim,x0, opts);

% Extract generator speeds
omega = x(:,n+1:2*n);

% plot boundary generator speeds
fig = figure;
fig.Units = 'pixels';
fig.Position(3:4) = [1600 900];
plot(t,omega(:,trackedGens));
hold on;
yline(ry(1),'k--','Reference','LineWidth',1.5);

grid on;
xlabel('Time (s)');
ylabel('Frequency Deviation (pu)');
title_str = "Tracking LQR, q=" + q_omega + ", r= " + r_mult;
title(title_str);
legend('Gen 4','Gen 5','Gen 10','Gen 13','Reference', ...
       'Location','best');
filename = sprintf('tracking_lqr_q%.2f_r%.2f.png', ...
    q_omega, r_mult);

set(fig, 'PaperPositionMode', 'auto');
print(fig, filename, '-dpng', '-r0');

function dx = f_lqr(~,x,M,d,W,ei,ej,u0,F,S,ry,xe)
n = length(M);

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

% LQR tracking control
du = -F*xdev + S*ry;

% Total mechanical input
u = u0 + du;

% Nonlinear dynamics
ddelta = omega;
domega = (u-d.*omega-Pe)./M;

dx = [ddelta; domega];
end