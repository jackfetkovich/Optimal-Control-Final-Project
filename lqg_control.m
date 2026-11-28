clc; clear; close all;
%import variables from previous sections, including
% equilibrium states, controls, and linearized model
run("system_model.m");
run("linear_model.m");

% generate C matrix based on observed states
observed_gens = [1 4 5 7 9 10 13 14];
C = zeros(16,32);
for i=1:8
    C(i, observed_gens(i))=1;
    C(i+8, observed_gens(i)+16)=1;
end

%construct Q matrix
%constants for relative penalization of different objectives
alpha=1; %neighborhood angle deviations
beta=1; %boundary angle deviations
gamma=1; %frequency deviations
eta=0.2; %control penalty
Q = zeros(32);

%neighborhood angle deviation cost
% compute portion of Q that comes from the penalization of angle
% differences between generators in the same neighborhood
% ex: alpha*(delta_i - delta_j)^2, alpha*(delta_i - delta_(j+1))^2, ...
for k=1:numel(areas)
    a = areas{k};
    len = numel(a);
    for i = 1:len
        for j=i+1:len
            temp=zeros(1,32);
            temp(a(i))=1;
            temp(a(j))=-1;
            Q = Q + alpha*(temp'*temp);
        end
    end
end

%boundary angle deviations
bound_gens = [4 5 10 13];
len=numel(bound_gens);
for i=1:len
    for j=i+1:len
        temp=zeros(1,32);
        temp(bound_gens(i))=1;
        temp(bound_gens(j))=-1;
        Q=Q+beta*(temp'*temp);
    end
end

%frequency deviation cost
for i=1:16
    temp=zeros(1,32);
    temp(i+16)=1;
    Q = Q+gamma*(temp'*temp);
end

%R matrix
R=eta*eye(16);

%LQR solution
[F,K,~] = lqr(A,B,Q,R);


w1=eye(32);
w2=eye(16);
[S,~,~] = lqr(A', C', w1, w2); %calculate S
S=S';

%lqg-lqr eigenvalue table
sys = ss(A-B*F,zeros(32,16),eye(32), zeros(32, 16));
[wn, zeta, p] = damp(sys)


%model lqg system
A_lqg = [A -B*F; S*C A-B*F-S*C];
B_lqg = [eye(32), zeros(32, 16); zeros(32) S];
lqg_sys = ss(A_lqg, B_lqg, eye(64), zeros(64,48));

%% linear simulation
t_sim= 0:0.01:60;
%noise=zeros(numel(t_sim), 48);
sigma_delta = 0.01;
sigma_measure = 0.01;

%process and measurement noise
v1 = sigma_delta*randn(numel(t_sim),32);
v2 = sigma_measure*randn(numel(t_sim),16);

noise=[v1 v2];

%initial conditions
xe = [delta0; omega0];
x0 = xe;
x0(1) = x0(1) + deg2rad(2);
xdev0 = x0 - xe;
y_hat0=zeros(32,1);

%y_kf=lsim(lqg_sys, noise, t_sim, [xdev0;y_hat0]);
%figure;
%plot(t_sim, y_kf);

%% nonlinear simulation
%initial conditions
xe = [delta0; omega0];
x0 = xe;

%For repeatable randomness in initial conditions
rng(9);

for i=1:16
    x0(i) = x0(i) + deg2rad(30*rand-15);
end

for i=17:32
    x0(i) = x0(i) + 2*pi*0.3*(2*rand-1);
end


xdev0 = x0 - xe;
y_hat0=zeros(32,1);
t_sim= 0:0.05:60;
xdev0

%noise
sigma_delta = deg2rad(0.1); % 0.1 degrees
sigma_omega = 2*pi*0.01;% 0.01 hz
sigma_sensor = 0.005;


v1 = [sigma_delta * randn(numel(t_sim),16),...
    sigma_omega * randn(numel(t_sim),16)];
v2 = sigma_sensor * randn(numel(t_sim),16);

f = @(t,x) f_lqg(t,x,M,d,W,ei,ej, ...
    u0,F,S,A,B,C,xe, v1, v2, t_sim);
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
[t,x] = ode45(f,t_sim,[x0 y_hat0], opts);

%plot angle deviations
delta = x(:,1:n);
omega = x(:,n+1:2*n);

%figure;
%subplot(1,2,1);
%plot(t,rad2deg(delta-delta0'),'LineWidth',1.2);
%grid on;
%xlabel('Time (s)');
%ylabel('Angle Deviation (deg)');
%title('LQG Controlled Rotor Angles');

%plot frequency per neighborhood
fig = figure;
fig.Units = 'pixels';
fig.Position(3:4) = [1600 900];

sgtitle("\alpha ="+ alpha + ", \beta = " + beta + ", \gamma = " + gamma + ", \eta = " + eta, "FontSize", 22);
for i=1:numel(areas)
    a = areas{i};
    len = numel(a);
    
    nbrhd_omegas = zeros(size(omega, 1), len);
    for j=1:len
        nbrhd_omegas(:, j) = omega(:, a(j));
    end
    subplot(2,2,i);
    plot(t,nbrhd_omegas/(2*pi),'LineWidth',2);
    legend("Generator " + string(a), 'Location', 'best');
    grid on;
    hold off;
    xlabel('Time (s)');
    ylabel('Frequency Deviation (Hz)');
    title("Neighborhood " + i + " Frequency Deviation");
end

filename = sprintf('frequency_a%.2f_b%.2f_g%.2f_e%.2f.png', ...
    alpha, beta, gamma, eta);

set(fig, 'PaperPositionMode', 'auto');
print(fig, filename, '-dpng', '-r0');


function dz = f_lqg(t,z,M,d,W,ei,ej,u0,K,S,A,B,C,xe,v1,v2, t_sim)

n = length(M);

% Actual state and estimated deviation state
x = z(1:2*n);
xhat = z(2*n+1:4*n);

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

%state is deviation, not absolute state
xdev = x-xe;

%lqr
du = -K*xhat;

%control input
u = u0 + du;

%dynamics
ddelta = omega;
domega = (u-d.*omega-Pe)./M;

%state differential update with additive noise
%interpolation of noise is required because ode45 uses adaptive timesteps
% for computation, even if the output is in fixed timesteps
dx = [ddelta; domega]+interp1(t_sim,v1,t,'linear')';

%kf- uses interpolation for the same reasoning as dx
y = C*xdev +interp1(t_sim,v2,t,'linear')';
dxhat = A*xhat + B*du + S*(y-C*xhat);

%total dynamics
dz = [dx; dxhat];
end