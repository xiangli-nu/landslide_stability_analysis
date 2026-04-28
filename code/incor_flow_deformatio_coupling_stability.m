function [results] = incor_flow_deformation_coupling

% a = 0.012;        % rate strengthening scenario 
a = 0.012;
% a = 0.006;      % weakening scenario
b = 0.01;
alpha = 25;       % slope angle
rho   = 2.1;      % soil density, 1000 kg/m3 
g     = 9.81;       % gravitional accleration
pwt   = 20;       % pore pressure on top of shear zone
pw0   = 20;       % pore pressure at bottom shear zone, which governs slope responses
h     = 7;        % thickness, m
E     = 5000;     % Youns modulus, kPa
k     = 1e-7;     % permeability, m/s
gamma_w  = 9.81;    % water unit weight, kn/m2
hs       = 1;     % thickness of shear zone
d      = -0.2;    % dilation, degree
d      = tand(d); 

% v0 = 1e-7;        % velocity, m/s, for unstable case
v0 = 1e-8;      % velocity, m/s, for stable case
Dc = 1e-4;        % m
theta_0 = Dc/v0;
v     = v0;
theta = theta_0;
mu_0  = g*sind(alpha)/(g*cosd(alpha)-pw0/(rho*h*(cosd(alpha))));   % friction coefficient
% mu = mu_0;
mu_i = g*sind(alpha)/(g*cosd(alpha)-pw0/(rho*h*(cosd(alpha))));

s0 = 0;

% Create initial condition vector.
Vars_0 = [theta_0; v0; mu_0; s0; pw0];

% time
time = [0 1*3600];
opt = odeset('RelTol', 1e-9, 'AbsTol', [1e-12 1e-32 1e-12 1e-12 1e-12]);
[Time, Vars] = ode15s(@GovEq, time, Vars_0, opt);

results1 = [Time, Vars(:,2), Vars(:,1), Vars(:,3), Vars(:,4), Vars(:,5)];


function dVarsdt = GovEq(time, Vars, ~)
        theta = Vars(1,1);
        v = Vars(2,1);
        mu = Vars(3,1);
        % s0 = Vars(4,1);
        pw0 = Vars(5,1);


dvdt   = g*sind(alpha)-(g*cosd(alpha)-pw0/(rho*h*cosd(alpha)))*(mu_i+a*log(v/v0)+b*log(theta/theta_0));
dthedt = 1-(v*theta)/Dc;
dmudt  = a/v*dvdt+b/theta*dthedt;
dpw0dt  = E*k/gamma_w*(2*(pwt-pw0))/hs^2-E*d*(v-v0);
% dpw0dt  = 0;

dVarsdt = [dthedt; dvdt; dmudt; v; dpw0dt];
end


% v0  = v0 + 1e-9;
pwt  = 20 + 1;
s0  = results1(end,5);

Vars_0 = [theta_0; v0; mu_0; s0; pw0];
time2 = [1*3600 30*3600];
% time2 = [1*3600 70*3600];
% time2 = [1*3600 5.1457*3600];
% time2 = [1*3600 40*3600];

opt = odeset('RelTol', 1e-10, 'AbsTol', [1e-12 1e-32 1e-12 1e-12 1e-12]);
[Time, Vars] = ode15s(@GovEq, time2, Vars_0, opt);

results2 = [Time, Vars(:,2), Vars(:,1), Vars(:,3), Vars(:,4), Vars(:,5)];

results = [results1; results2];
% results = [results1];

figure
yyaxis left
plot(results(:,1)/3600,results(:,2),'linewidth',1.5)
xlabel('t (hr)')
ylabel('v (m/s)')
set( gca, 'Fontsize', 18, 'fontname', 'times');
% xlim([0 12])
% ylim([1e-7 1e-4])
ylim([0 3e-7])
yyaxis right
plot(results(:,1)/3600,results(:,6),'.','linewidth',1.5)
ylabel('pwp (kPa)')
ylim([20 22])

% 
% figure
% plot(results(:,5),results(:,2),'linewidth',1.5)
% xlabel('disp (m)')
% ylabel('v (m/s)')
% set( gca, 'Fontsize', 18, 'fontname', 'times');
% ylim([1e-8 2e-8])

% figure
% plot(results(:,1)/3600,results(:,5),'linewidth',1.5)
% xlabel('t (hr)')
% ylabel('disp (m)')
% set( gca, 'Fontsize', 18, 'fontname', 'times');
% % ylim([1e-8 2e-8])
% xlim([0 12])

figure
plot(results(:,1)/3600,results(:,6),'linewidth',1.5)
xlabel('t (hr)')
ylabel('pw (kPa)')
set( gca, 'Fontsize', 18, 'fontname', 'times');
% ylim([1e-8 2e-8])
% xlim([0 30])

figure
plot(results(:,1)/3600,results(:,4),'linewidth',1.5)
xlabel('t (hr)')
ylabel('mu (-)')
set( gca, 'Fontsize', 18, 'fontname', 'times');
% ylim([1e-8 2e-8])
xlim([0 12])

end
