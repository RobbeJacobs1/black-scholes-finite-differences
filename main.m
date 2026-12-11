% Study the use of second-order central differences for solving the Black-
% Scholes equation for European down-and-out call options. First, we will
% look at both the numerical solution and exact solution. Then the
% convergence of the numerical method will be studied using in the maximum
% norm for different grid-sizes in the spatial domain (asset-price domain).

clear all;
clc;
close all;

% Set initial variables
r = .03; sigma = 0.25; T = 1; K = 100; L = 80; S = 300;
min_m = ceil(r * (S - L) / (sigma^2 * L));

% Check the minimum value for m based on the stability estimate
fprintf("Minimal m for stability result: %d\n", min_m);

% For storing figures to save later
save_figs = true;
fig_handles = gobjects(3,1);

%% Compare the numerical solution of the black-Scholes equation to the exact solution
m = 50;                                             % Grid size
h = (S - L)/m;                                      % Mesh width
s_grid = L + (0:m)' * h;                            % Grid points
tau = T / m;                                        % Time step
UN = DOcall_numer(r, sigma, T, K, L, S, m, tau);    % Numerical solution
UE = DOcall_exact(r, sigma, T,K, L, S, m);          % Exact solution

% Plot the solution
fig_handles(1) = figure("Name", "Comparison exact and numerical solution", "NumberTitle", "off");
hold on;
plot(s_grid, [0;UN], "-o", "DisplayName", "Numerieke benadering");  % Numerical solution
plot(s_grid, [0;UE], "--", "DisplayName", "Exacte oplossing");      % Exact solution
xlim([L-5, S+5]);                                               % x-limits
xlabel("$s$", "Interpreter", "latex");                          % x-label
ylabel("$u(s,T)$", "Interpreter", "latex");                     % y-label
title("Vergelijking exacte en numerieke oplossing")
legend("Location", "northwest", "Interpreter", "latex", ...
       "FontSize", 9);                                          % Legend

%% Plot the difference between exact and numerical solutions

fig_handles(2) = figure("Name", "Difference exact and numerical solution", "NumberTitle", "off");

error_values = [0; UE] - [0; UN];

plot(s_grid, error_values, "-o");
xlabel("$s$", "Interpreter", "latex");
ylabel("$U_T(s)-u(s,T)$", "Interpreter", "latex");
title("Verschil tussen exacte en numerieke oplossing")
xlim([L-5, S+5]);
grid on;

%% Study the error w.r.t. h
% Initialize variables
m_values = 10:100;
xlabels = (S - L)./m_values;
errors = zeros(size(m_values));
% Test different mesh widths
for i = 1:length(m_values)
    m = m_values(i);
    tau = T/m;                                          % Determine time step

    UN = DOcall_numer(r, sigma, T, K, L, S, m, tau);    % Find numerical solution
    UE = DOcall_exact(r, sigma, T,K, L, S, m);          % Fintrued exact solution

    errors(i) = max(abs(UE - UN));                      % Determine max norm
end

% Create reference lines
Oh = errors(1) * xlabels / xlabels(1);                  % O(h) reference line
Oh2 = errors(1) * (xlabels / xlabels(1)).^2;            % O(h²) reference line

% Plot the errors
fig_handles(3) = figure("Name", "Numerical error wrt h", "NumberTitle", "off");
loglog(xlabels, errors, "o-", "DisplayName", "Numerieke fout");     % Plot errors
hold on;
loglog(xlabels, Oh, "--", "DisplayName", "$\mathcal{O}(h)$");       % Reference O(h)
loglog(xlabels, Oh2, "--", "DisplayName", "$\mathcal{O}(h^2)$");    % Reference O(h^2)
xlabel("$h$", "Interpreter", "latex");                      % x-label
ylabel("$\|U-U_{\mathrm{exact}}\|_{\infty}$", ...
    "Interpreter", "latex");                                % y-label
legend("Location", "south east", "Interpreter", "latex", ...
       "FontSize", 9);                                      % Legend
title("Fout in maximum norm");                              % Title
grid on;

%% Save the figures
if save_figs
    save_dir = fullfile(pwd, "figures");
    
    if ~isfolder(save_dir)
        mkdir(save_dir);
    end
    
    fig_names = ["comparison_solutions", "difference", "convergence"];
    
    for i = 1:length(fig_handles)
        set(fig_handles(i), ...
            "Units", "centimeters", ...
            "Position", [2 2 12 8]);
    
        set(fig_handles(i), ...
            "Color", "white");
    
        ax = get(fig_handles(i), "CurrentAxes");
    
        set(ax, ...
            "FontSize", 12, ...
            "LineWidth", 0.8, ...
            "TickLabelInterpreter", "latex");
    
        set(findall(fig_handles(i), "Type", "Line"), ...
            "LineWidth", 1.2);
    end
    
    
    for i = 1:length(fig_handles)
        filename = fullfile(save_dir, fig_names(i)+".pdf");
        exportgraphics(fig_handles(i), filename, "ContentType", "vector");
    end
end