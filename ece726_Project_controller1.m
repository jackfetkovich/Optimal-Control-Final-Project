%% ============================================================
% CONTROLLER 1: INFINITE-HORIZON TRACKING LQR
% =============================================================

n = 16;

%% 1. Define frequency tracking outputs

trackedGens = [4 5 10 13];

C = zeros(4,2*n);

for k = 1:4
    C(k,n+trackedGens(k)) = 1;
end

ry = 0.1*ones(4,1);

%% 2. Construct weighting matrices

q_omega = 1000;

Qy = q_omega*eye(4);

Q = C'*Qy*C;
Q2 = eye(16);
Q = blkdiag(zeros(16,16),eye(16))+Q;
R = eye(n);

%% 3. Remove common angle mode

T = null(ones(1,n));

H = blkdiag(T',eye(n));

A_red = H*A*H';
B_red = H*B;
C_red = C*H';

Q_red = H*Q*H';

%% 4. Solve algebraic Riccati equation

[F_red,P,eigCL] = lqr(A_red,B_red,Q_red,R);

Acl_red = A_red-B_red*F_red;

%% 5. Calculate tracking bias matrix

Pi = Acl_red'\(C_red'*Qy);

S = -(R\B_red')*Pi;

%% 6. Recover full-state feedback gain

F = F_red*H;

Acl = A-B*F;

%% 7. Display controller matrices

disp('State-feedback matrix F:');
disp(F);

disp('Tracking bias matrix S:');
disp(S);

%% 8. Verify closed-loop stability

fprintf('Reduced maximum real eigenvalue: %.6e\n', ...
        max(real(eig(Acl_red))));

fprintf('Number of full-system zero eigenvalues: %d\n', ...
        sum(abs(eig(Acl)) < 1e-7));

%% 9. Calculate theoretical steady-state output

z_ss = -(Acl_red\(B_red*S*ry));

y_ss = C_red*z_ss;

disp(table(trackedGens',ry,y_ss,ry-y_ss, ...
    'VariableNames', ...
    {'Generator','Reference','SteadyState','Error'}));

%% 10. Initial conditions

xe = [delta0; zeros(n,1)];

x0 = xe;

% Initial disturbance of generator 1
x0(1) = x0(1) + deg2rad(2);

% Linearized model uses deviation coordinates
x0_dev = x0-xe;

%% 11. Simulate original 32-state linear system

Ts = 0.01;

tspan = (0:Ts:60)';

sys = ss(Acl,B*S,eye(2*n),zeros(2*n,4));

U = repmat(ry',length(tspan),1);

[xlin,t] = lsim(sys,U,tspan,x0_dev);

%% 12. Extract angle and frequency deviations

delta_lin = xlin(:,1:n);

omega_lin = xlin(:,n+1:2*n);

%% 13. Plot rotor angles

figure('Color','w');

plot(t,delta_lin,'LineWidth',1.2);

grid on;
xlabel('Time (s)');
ylabel('Rotor angle deviation (rad)');
title('Tracking-LQR: Rotor Angles');

%% 14. Plot all generator speeds

figure('Color','w');

plot(t,omega_lin,'LineWidth',1.2);
hold on;

yline(0.1,'k--','Reference','LineWidth',1.5);

grid on;
xlabel('Time (s)');
ylabel('Rotor speed deviation');
title('Tracking-LQR: All Generator Speeds');

%% 15. Plot boundary generator speeds

figure('Color','w');

plot(t,omega_lin(:,trackedGens),'LineWidth',1.5);
hold on;

yline(0.1,'k--','Reference','LineWidth',1.5);

grid on;
xlabel('Time (s)');
ylabel('Rotor speed deviation');

legend('Generator 4','Generator 5', ...
       'Generator 10','Generator 13','Reference', ...
       'Location','best');

title('Tracking-LQR: Boundary Generator Speeds');

%% 16. Plot tracking error

tracking_error = omega_lin(:,trackedGens)-ry';

figure('Color','w');

plot(t,tracking_error,'LineWidth',1.5);

grid on;
xlabel('Time (s)');
ylabel('Tracking error');
title('Boundary Generator Tracking Error');







function dx = f_lqr(~,x,M,d,W,ei,ej,u0,K,S,R,B,xe)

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
xdev = x;

% LQR tracking control
du = -K*xdev - R\(B'*S);

% Total mechanical input
u = u0 + du;

% Nonlinear dynamics
ddelta = omega;
domega = (u-d.*omega-Pe)./M;

dx = [ddelta; domega];
end