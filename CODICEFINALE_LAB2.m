%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%                                                         %%%%%%%%%
%%%%%%%%%       ANALISI E SIMULAZIONE DI SISTEMI AEROSPAZIALI     %%%%%%%%%
%%%%%%%%%                       A.A. 2025-2026                    %%%%%%%%%
%%%%%%%%%                                                         %%%%%%%%%
%%%%%%%%%                          GRUPPO ID                      %%%%%%%%%
%%%%%%%%%                        LABORATORIO 2                    %%%%%%%%%
%%%%%%%%%                                                         %%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%


%% ------------------------------- TASK 1 -------------------------------
clear
clc
close all
% ORBITAL PARAMETERS
% mu  = 398600.44;       % Earth's gravitational parameter [km^3/s^2]
% R_E = 6378.14;         % Earth's radius [km]
% h0  = 500;             % Target orbit altitude [km]
% 
% R0 = R_E + h0;         % Target orbit radius [km]
% n  = sqrt(mu/R0^3);    % Target angular speed [rad/s]
% 
% T = 2*pi/n;            % Target orbital period [s]
O = Orbital_parameters();
tspan = [0 2*O.T];
opts = odeset('RelTol',1e-8,'AbsTol',1e-10);
scenarios = {'A','B','C','D','E'};

for i = 1:length(scenarios)
    scenario = scenarios{i};
    X0 = initial_conditions(scenario, O.n);
    [t, X] = ode45(@(t,X) nonlinear_ode45(t, X, O.mu, O.R0, O.n), tspan, X0, opts);

    x = X(:,1); y = X(:,3); z = X(:,5);
    xdot = X(:,2); ydot = X(:,4); zdot = X(:,6);

    figure;
    set(gcf,'Color','w')
    subplot(1,2,1);
    plot(t/O.T, x*1000, 'LineWidth', 1.5); hold on;
    plot(t/O.T, y*1000, 'LineWidth', 1.5);
    plot(t/O.T, z*1000, 'LineWidth', 1.5);
    grid on;
    xlabel('Time [orbital periods]');
    ylabel('Position [m]');
    title(['Scenario ', scenario, ' - Position']);
    legend('x','y','z','Location','best');

    subplot(1,2,2);
    plot(t/O.T, xdot*1000, 'LineWidth', 1.5); hold on;
    plot(t/O.T, ydot*1000, 'LineWidth', 1.5);
    plot(t/O.T, zdot*1000, 'LineWidth', 1.5);
    grid on;
    xlabel('Time [orbital periods]');
    ylabel('Velocity [m/s]');
    title(['Scenario ', scenario, ' - Velocity']);
    legend('$\dot{x}$','$\dot{y}$','$\dot{z}$','Interpreter','latex','Location','best');

    sgtitle(['Scenario ', scenario, ' - Nonlinear Simulation']);

    figure;
    set(gcf,'Color','w')
    plot3(x*1000, y*1000, z*1000, 'b', 'LineWidth', 1.5); hold on;
    plot3(0, 0, 0, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 7);
    grid on;
    xlabel('x [m]'); ylabel('y [m]'); zlabel('z [m]');
    title(['Scenario ', scenario, ' - Nonlinear 3D Trajectory']);
    legend('Chaser nonlinear','Target','Location','best');
    if strcmp(scenario,'A')
        xlim([-100 100]); ylim([-200 200]); zlim([-150 150]);
        view(35,25);
    else
        axis equal;
    end
end




%% ------------------------------- TASK 2 -------------------------------

O = Orbital_parameters();
%linearized system matrix
A=[ 0 1 0 0 0 0;
    3*O.n^2 0 0 2*O.n 0 0;
    0 0 0 1 0 0;
    0 -2*O.n 0 0 0 0;
    0 0 0 0 0 1;
    0 0 0 0 -O.n^2 0];

syms n ll
A=[0 1 0 0 0 0;
    3*n^2 0 0 2*n 0 0;
    0 0 0 1 0 0;
    0 -2*n 0 0 0 0;
    0 0 0 0 0 1;
    0 0 0 0 -n^2 0];

I_lambda=ll*eye(size(A));
det(A-I_lambda)
% computed eigenvalues
lambda_12 = 0;
lambda_34 = i*n;
lambda_56 = - i*n;
%eigenvectors

I_lambda12=lambda_12*eye(size(A));
rref(A-I_lambda12)
I_lambda34=lambda_34*eye(size(A));
rref(A-I_lambda34)
I_lambda56=lambda_56*eye(size(A));
rref(A-I_lambda56)
[V,D] = eig(A);
%defining modal vectors
v1=V(:,1);
v2=A\V(:,1);
v3=V(:,2);
v4=V(:,3);
v5=V(:,4);
v6=V(:,5);

%% ------------------------------- TASK 3 -------------------------------
close all;
% TASK 3.1



for i = 1:length(scenarios)
    scenario = scenarios{i};
    
    % Get initial conditions for the current scenario [cite: 383, 385]
    X0 = initial_conditions(scenario, O.n);
    
    % 1. Nonlinear Simulation
    % Propagates the full nonlinear dynamics using the gravitational parameter and radius[cite: 101, 374].
    [t_nl, X_nl] = ode45(@(t,X) nonlinear_ode45(t, X, O.mu, O.R0, O.n), ...
                        tspan, X0, opts);
    
    % 2. Linearized Simulation (Task 3.1)
    % Propagates the linearized Clohessy-Wiltshire equations of motion.
    [t_l, X_l] = ode45(@(t,X) linear_ode45(t, X, O.n), ...
                       tspan, X0, opts);
    
    %% Position Comparison Plot (Time Evolution)
    % Generates plots showing coordinate evolution over time (Task 3.1)[cite: 102, 158].
    figure('Name', ['Scenario ', scenario, ' - Time Evolution Comparison']);
    
    % Radial Coordinate (x)
    subplot(3,1,1);
    plot(t_nl/O.T, X_nl(:,1)*1000, 'b-', 'LineWidth', 1.5); hold on;
     plot(t_l/O.T, X_l(:,1)*1000, 'r--', 'LineWidth', 1.2);
    grid on; ylabel('x [m]');
    title(['Scenario ', scenario, ' - Position Comparison']);
    legend('Nonlinear', 'Linear', 'Location', 'best');
    
    % Along-track Coordinate (y)
    subplot(3,1,2);
    plot(t_nl/O.T, X_nl(:,3)*1000, 'g-', 'LineWidth', 1.5); hold on;
    plot(t_l/O.T, X_l(:,3)*1000, 'r--', 'LineWidth', 1.2);
    grid on; ylabel('y [m]');
    legend('Nonlinear', 'Linear', 'Location', 'best');

    % Cross-track Coordinate (z)
    subplot(3,1,3);
    plot(t_nl/O.T, X_nl(:,5)*1000, 'y-', 'LineWidth', 1.5); hold on;
     plot(t_l/O.T, X_l(:,5)*1000, 'r--', 'LineWidth', 1.2);
    grid on; ylabel('z [m]');
    xlabel('Time [orbital periods]');
    legend('Nonlinear', 'Linear', 'Location', 'best');


end

%% -------------------------- TASK 3.2 - ERROR ANALYSIS --------------------------
% This section computes and plots the absolute error between the nonlinear and 
% linearized models to assess the accuracy of the linearization over time.

max_err_x = zeros(length(scenarios),1);
max_err_y = zeros(length(scenarios),1);
max_err_z = zeros(length(scenarios),1);
max_err_pos = zeros(length(scenarios),1);

rel_err_x = zeros(length(scenarios),1);
rel_err_y = zeros(length(scenarios),1);
rel_err_z = zeros(length(scenarios),1);
rel_err_pos = zeros(length(scenarios),1);


final_err_pos = zeros(length(scenarios),1);

for i = 1:length(scenarios)
    scenario = scenarios{i};
    
    % Get initial conditions for the current scenario
    X0 = initial_conditions(scenario, O.n);
    
    % 1. Nonlinear Simulation
    [t_nl, X_nl] = ode45(@(t,X) nonlinear_ode45(t, X, O.mu, O.R0, O.n), ...
                        tspan, X0, opts);
    
    % 2. Linearized Simulation (Interpolated on nonlinear time vector)
    % We solve the linear system and evaluate it at the same time steps as the 
    % nonlinear simulation to allow direct subtraction for error analysis.
    [t_l, X_l] = ode45(@(t,X) linear_ode45(t, X, O.n), ...
                       t_nl, X0, opts);
    
    % 3. Error Calculation (in meters)
    % Error = |Nonlinear_State - Linear_State| * 1000 (conversion to meters)
    error_x = abs(X_nl(:,1) - X_l(:,1)) * 1000;
    error_y = abs(X_nl(:,3) - X_l(:,3)) * 1000;
    error_z = abs(X_nl(:,5) - X_l(:,5)) * 1000;

    error_pos = sqrt(error_x.^2 + error_y.^2 + error_z.^2);

    pos_nl = sqrt((X_nl(:,1)*1000).^2 + ...
        (X_nl(:,3)*1000).^2 + ...
        (X_nl(:,5)*1000).^2);

    max_err_x(i) = max(error_x);
    max_err_y(i) = max(error_y);
    max_err_z(i) = max(error_z);
    max_err_pos(i) = max(error_pos);

    final_err_pos(i) = error_pos(end);

    rel_err_x(i) = max(error_x) / max(abs(X_nl(:,1)*1000)) * 100;
    rel_err_y(i) = max(error_y) / max(abs(X_nl(:,3)*1000)) * 100;
    rel_err_z(i) = max(error_z) / max(abs(X_nl(:,5)*1000)) * 100;
    rel_err_pos(i) = max(error_pos) / max(pos_nl) * 100;
    
    % Error Plot
    figure('Name', ['Scenario ', scenario, ' - Linearization Error']);
    
    % Error in x
    subplot(3,1,1);
    plot(t_nl/O.T, error_x, 'r', 'LineWidth', 1.5);
    grid on; ylabel('Error x [m]');
    title(['Scenario ', scenario, ' - Linearization Position Error']);
    
    % Error in y
    subplot(3,1,2);
    plot(t_nl/O.T, error_y, 'g', 'LineWidth', 1.5);
    grid on; ylabel('Error y [m]');
    
    % Error in z
    subplot(3,1,3);
    plot(t_nl/O.T, error_z, 'b', 'LineWidth', 1.5);
    grid on; ylabel('Error z [m]');
    xlabel('Time [orbital periods]');
end

Task3_Error_Table = table( ...
    scenarios(:), ...
    max_err_x, max_err_y, max_err_z, max_err_pos, ...
    final_err_pos, ...
    'VariableNames', {'Scenario', ...
                      'MaxErrX', 'MaxErrY', 'MaxErrZ', 'MaxErrPos', ...
                      'FinalErrPos_m'});

disp(Task3_Error_Table);

Task3_Relative_Error_Table = table( ...
    scenarios(:), ...
    rel_err_x, rel_err_y, rel_err_z, rel_err_pos, ...
    'VariableNames', {'Scenario', ...
    'RelErrX_percent', ...
    'RelErrY_percent', ...
    'RelErrZ_percent', ...
    'RelErrPos_percent'});

disp(Task3_Relative_Error_Table);

%% ------------------------------- TASK 4 -------------------------------

% Task 4.1
close all; 
% Comparison between numerical and analytical solutions
scenario='D';
X0 = initial_conditions(scenario, O.n);
% Numerical Solution
opts = odeset('RelTol',1e-10,'AbsTol',1e-12);
[t_l, X_l] = ode45(@(t,X) linear_ode45(t, X, O.n), ...
                       tspan, X0, opts);
x_n = X_l(:,1);
y_n = X_l(:,3);
z_n = X_l(:,5);

% Analytical solutions
x_an = @(t) 0.1 * ones(size(t));
y_an = @(t) -0.15 *O.n * t;
z_an = @(t) 0.05 * cos(O.n * t);

figure('Name', 'Task 4: Comparison');
    plot(t_l/O.T, x_n*1000, 'r', 'LineWidth', 1.5); hold on;
    plot(t_l/O.T, y_n*1000, 'b ', 'LineWidth', 1.5);
    plot(t_l/O.T, z_n*1000, 'LineWidth', 1.5, 'Color', [1 0.5 0]);
    grid on;

plot(t_l/O.T, x_an(t_l)*1000, 'c--', 'LineWidth', 1.2);
spaziatura = 1:50:length(t_l); 
plot(t_l/O.T, y_an(t_l)*1000, 'p', 'Color', [0.5 0 0.5], ...
    'LineWidth', 1.2, 'MarkerFaceColor', [0.5 0 0.5], ...
    'MarkerIndices', spaziatura)
plot(t_l/O.T, z_an(t_l)*1000, 'k--', 'LineWidth', 1.2);

xlabel('Time [orbital periods]');
ylabel('Position [m]');
title( 'Comparison between numerical  and analytical solutions');
legend('x_n', 'y_n', 'z_n','x_a','y_a','z_a');

%  Absolute Error computation
err_x = abs(x_n - x_an(t_l));
err_y = abs(y_n - y_an(t_l));
err_z = abs(z_n - z_an(t_l));

figure('Name', 'Task 4: Absolute Errors');

subplot(3,1,1)
    plot(t_l/O.T, err_x*1000, 'r', 'LineWidth', 1.5);
    grid on;
    ylabel('Error [m]');
    title('Absolute Error - x component');
    legend('Error x');

subplot(3,1,2)
    plot(t_l/O.T, err_y*1000, 'b', 'LineWidth', 1.5);
    grid on;
    ylabel('Error [m]');
    title('Absolute Error - y component');
    legend('Error y');

subplot(3,1,3)
    plot(t_l/O.T, err_z*1000, 'g', 'LineWidth', 1.5);
    grid on;
    xlabel('Time [orbital periods]');
    ylabel('Error [m]');
    title('Absolute Error - z component');
    legend('Error z');

sgtitle('Absolute Error: Numerical vs Analytical Solution');

% Relative Errors
rel_err_x = abs(x_n - x_an(t_l)) ./ abs(x_an(t_l)) * 100;
rel_err_y = abs(y_n - y_an(t_l)) ./ abs(y_an(t_l)) * 100;
rel_err_z = abs(z_n - z_an(t_l)) ./ abs(z_an(t_l)) * 100;

% Plot relative errors
figure('Name', 'Task 4: Relative Errors');
subplot(3,1,1)
    plot(t_l/O.T, rel_err_x, 'r', 'LineWidth', 1.5);
    grid on; 
    ylabel('Rel. Error [%]');
    title('Relative Error - x component'); 
    legend('Rel. Error x');
subplot(3,1,2)
    plot(t_l/O.T, rel_err_y, 'b', 'LineWidth', 1.5);
    grid on;
    ylabel('Rel. Error [%]'); 
    title('Relative Error - y component'); 
    legend('Rel. Error y');
subplot(3,1,3)
    plot(t_l/O.T, rel_err_z, 'g', 'LineWidth', 1.5);
    grid on; xlabel('Time [orbital periods]'); 
    ylabel('Rel. Error [%]'); 
    title('Relative Error - z component');
    legend('Rel. Error z');
sgtitle('Relative Error [%]: Numerical vs Analytical Solution');

% Tables with the maximum error values
Task4_Error_Table = table( ...
    {'x'; 'y'; 'z'}, ...
    [max(err_x); max(err_y); max(err_z)] * 1e3, ...
    [max(rel_err_x); max(rel_err_y); max(rel_err_z)], ...
    'VariableNames', {'Component', 'MaxAbsErr', 'MaxRelErr_percent'});
disp(Task4_Error_Table);

% Task 4.2
% Analytical Solutions — 3D Trajectories in LVLH Frame
 close all;

% Analytical Solution
% Scenario A
xA =  0.1e3 * cos(O.n*t);
yA = -0.2e3 * sin(O.n*t);
zA = 0.1e3 * sin(O.n*t);
% Scenario B
xB =  0.1e3 * ones(size(t));
yB = -1.5*O.n*t*1e3;
zB = zeros(size(t));
% Scenario C
xC =  zeros(size(t));
yC =  0.05e3*ones(size(t));
zC = 0.1e3*cos(O.n*t);
% Scenario D
xD =  0.1e3 * ones(size(t));
yD = -1.5*O.n*t*1e3;
zD = 0.05e3*cos(O.n*t);
% Scenario E
xE =  15*cos(O.n*t);
yE = -30*sin(O.n*t);
zE = 5*cos(O.n*t);

datasets = {xA,yA,zA; xB,yB,zB; xC,yC,zC; xD,yD,zD; xE,yE,zE};
titles   = {'Scenario A','Scenario B','Scenario C','Scenario D','Scenario E'};
units    = {'[m]','[m]','[m]','[m]','[km]'};

% Plot
figure('Color', 'w', 'Position', [100 80 1400 820]);
% 'for' cicle to plot all the 5 scenarios
for k = 1:5
    subplot(2,3,k);
    xk = datasets{k,1}; yk = datasets{k,2}; zk = datasets{k,3};
    plot3(xk, yk, zk, 'b', 'LineWidth', 1.5); hold on;
    plot3(xk(1), yk(1), zk(1), 'go', 'MarkerSize', 8, 'MarkerFaceColor', 'g'); % Starting point
    plot3(0, 0, 0, 'rp', 'MarkerSize', 12, 'MarkerFaceColor', 'r'); % Target
    grid on; 
    set(gca, 'Color', 'w'); % Background color
    xlabel(['x ' units{k}]); ylabel(['y ' units{k}]); zlabel(['z ' units{k}]);
    title(titles{k});
    legend('Trajectory', 'Start', 'Target', 'Location', 'best');
    view(35, 25);
end
subplot(2,3,6); axis off;
sgtitle('CW Analytical Solutions — 3D Trajectories in LVLH Frame');

%% TASK 5
%CONSTRAINTS
% ts  ∈ [O.T/3, 2*O.T] % tempo nella prima orbita
% tf  ∈ [0.05*O.T, O.T] % tempo di trasferimento
% dVx ∈ [-0.01, 0.01] km/s
% dVy ∈ [-0.01, 0.01] km/s
% dVz ∈ [-0.01, 0.01] km/s
    

% variabili indipendenti

%u = [ts; tf; dVx; dVy; dVz]; deltaV1 = [ dVx; dVy; dVz]; 
%deltaV2 non è variabile indipendente

%troviamo prima manovra ottima su modello lineare e poi la testiamo su
%modello non lineare

 


%% ---------------------------- FUNCTIONS ----------------------------

%% Orbital parameters
function O = Orbital_parameters()

O.mu  = 398600.44;           % Earth's gravitational parameter [km^3/s^2]
O.R_E = 6378.14;             % Earth's radius [km]
O.h0  = 500;                 % Target orbit altitude [km]

O.R0 = O.R_E + O.h0;         % Target orbit radius [km]
O.n  = sqrt(O.mu/O.R0^3);    % Target angular speed [rad/s]

O.T = 2*pi/O.n;              % Target orbital period [s]
end

%% Initial Conditions
function X0 = initial_conditions(scenario, n)

    switch upper(scenario)

        case 'A'
            x0     = 0.1;          % [km]
            y0     = 0;            % [km]
            z0     = 0;            % [km]
            xdot0  = 0;            % [km/s]
            ydot0  = -2*n*x0;      % [km/s]
            zdot0  = n*x0;         % [km/s]

        case 'B'
            x0     = 0.1;
            y0     = 0;
            z0     = 0;
            xdot0  = 0;
            ydot0  = -1.5*n*x0;
            zdot0  = 0;

        case 'C'
            x0     = 0;
            y0     = 0.05;
            z0     = 0.1;
            xdot0  = 0;
            ydot0  = 0;
            zdot0  = 0;

        case 'D'
            x0     = 0.1;
            y0     = 0;
            z0     = 0.05;
            xdot0  = 0;
            ydot0  = -1.5*n*x0;
            zdot0  = 0;

        case 'E'
            x0     = 15;
            y0     = 0;
            z0     = 5;
            xdot0  = 0;
            ydot0  = -2*n*x0;
            zdot0  = 0;

        otherwise
            error('Unknown scenario. Use A, B, C, D, or E.');
    end

     X0 = [x0; xdot0; y0; ydot0; z0; zdot0];
end
%% Non-linear model
function dXdt = nonlinear_ode45(~, X, mu, R0, n)

    x     = X(1);
    xdot  = X(2);
    y     = X(3);
    ydot  = X(4);
    z     = X(5);
    zdot  = X(6);

    [xddot, yddot, zddot] = nonlinear_acceleration( ...
        x, y, z, xdot, ydot, zdot, mu, R0, n);

    dXdt = [xdot;
            xddot;
            ydot;
            yddot;
            zdot;
            zddot];
end


function [xddot, yddot, zddot] = nonlinear_acceleration(x, y, z, xdot, ydot, zdot, mu, R0, n)

    rc = sqrt((R0 + x)^2 + y^2 + z^2);

    xddot =  2*n*ydot + n^2*(R0 + x) - mu*(R0 + x)/rc^3;
    yddot = -2*n*xdot + n^2*y        - mu*y/rc^3;
    zddot =                         - mu*z/rc^3;

end
%% Linear model
function dXdt = linear_ode45(~, X, n)

    x     = X(1);
    xdot  = X(2);
    y     = X(3);
    ydot  = X(4);
    z     = X(5);
    zdot  = X(6);

    [xddot, yddot, zddot] = linear_acceleration(x, y, z, xdot, ydot, n);

    dXdt = [xdot;
            xddot;
            ydot;
            yddot;
            zdot;
            zddot];
end

function [xddot, yddot, zddot] = linear_acceleration(x, ~, z, xdot, ydot, n)

    xddot = 3*n^2*x + 2*n*ydot;
    yddot = -2*n*xdot;
    zddot = -n^2*z;
end