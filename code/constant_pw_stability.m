function [results] = constant_pw

%% scripts for simulation under constant pore pressure
% geometry and parameters

% a = 0.012;           % rate strengthening scenario 
a = 0.008;         % weakening scenario
b = 0.01;
alpha = 25;          % slope angle
rho   = 2.1;         % soil density, 1000 kg/m3
g     = 9.81;          % gravitional accleration
pw0   = 0;           % pore pressure, kPa
h     = 7;           % thickness, m 

% initial conditions
v0 = 1e-8;           % velocity, m/s
Dc = 1e-4;           % m
theta_0 = Dc/v0;     % state variable
v     = v0;
theta = theta_0;
mu_0  = g*sind(alpha)/(g*cosd(alpha)-pw0/(rho*h*(cosd(alpha)))); % friction coefficient
mu = mu_0;
s0 = 0 ;

% Create initial condition vector.
Vars_0 = [theta_0; v0; mu_0; s0];

% time
time = [0 1*3600];
opt = odeset('RelTol', 1e-9, 'AbsTol', [1e-12 1e-32 1e-12 1e-12]);
[Time, Vars] = ode15s(@GovEq, time, Vars_0, opt);

results1 = [Time, Vars(:,2), Vars(:,1), Vars(:,3), Vars(:,4)];

function dVarsdt = GovEq(time, Vars, ~)
        theta = Vars(1,1);
        v = Vars(2,1);
        mu = Vars(3,1);

dvdt   = g*sind(alpha)-(g*cosd(alpha)-pw0/(rho*h*cosd(alpha)))*mu;
dthedt = 1-(v*theta)/Dc;
dmudt  =  a/v*dvdt+b/theta*dthedt;

dVarsdt = [dthedt; dvdt; dmudt; v];
end


v0  = v + 1e-9;
s0  = results1(end,5);



Vars_0 = [theta_0; v0; mu_0; s0];
% time2 = [1*3600 80*3600];
time2 = [1*3600 12*3600];

opt = odeset('RelTol', 1e-9, 'AbsTol', [1e-12 1e-32 1e-12 1e-12]);
[Time, Vars] = ode15s(@GovEq, time2, Vars_0, opt);

results2 = [Time, Vars(:,2), Vars(:,1), Vars(:,3), Vars(:,4)];

results = [results1; results2];


figure
plot(results(:,1)/3600,results(:,2),'linewidth',1.5)
xlabel('t (hr)')
ylabel('v (m/s)')
set( gca, 'Fontsize', 18, 'fontname', 'times');
xlim([0 12])
ylim([1e-8 20*v0])
% ylim([1e-8 2e-8])


figure
plot(results(:,5),results(:,2),'linewidth',1.5)
xlabel('disp (m)')
ylabel('v (m/s)')
set( gca, 'Fontsize', 18, 'fontname', 'times');
ylim([1e-8 2e-8])

figure
plot(results(:,1)/3600,results(:,5),'linewidth',1.5)
xlabel('t (hr)')
ylabel('disp (m)')
set( gca, 'Fontsize', 18, 'fontname', 'times');
% ylim([1e-8 2e-8])
xlim([0 12])


end


