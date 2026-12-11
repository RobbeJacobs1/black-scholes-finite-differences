function UN = DOcall_numer(r, sigma, T, K, L, S, m, tau)
% Solve the Black-Scholes equation for a European down-and-out call option
%
%       uₜ(s,t) = ½ σ² s² uₛₛ(s,t) + r s uₛ(s,t) − r u(s,t)
%                                               (s > L, 0 < t ≤ T)
% with initial condition
%       u(s,0) = max(s − K, 0)                  (L < s < S)
% and boundary conditions
%       u(L,t) = 0   and   ∂u/∂s (S,t) = 1      (0 ≤ t ≤ T).
%
% Here t is the time to maturity. The equation is solved using second-order
% central differences for the semi-discretization in s and the implicit
% trapezoidal rule for the time discretization in t. We assume L < K < S.
%
% Arguments:
%   - r       Risk-free interest rate (annualized)
%   - sigma   Volatility σ (annualized)
%   - T       Time to maturity (in years)
%   - K       Strike price
%   - L       Lower (knock-out) barrier
%   - S       Upper boundary of the truncated asset-price domain
%   - m       Number of grid points in the asset-price domain
%   - tau     Time step size τ
%
% Output:
%   - UN      Option values on the asset-price grid at t = T
    
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Create the semi-discretization U'(t) = AU(t) + g %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Setup the grid
    h = (S - L)/m;                          % mesh width
    grid = L + (1:m)' * h;                  % Grid points
    
    % Create the general terms for the diagonal elements
    term_1 = sigma^2/(h^2) * grid.^2;     % (sigma² s²) / (h²)
    term_2 = (r * grid)./(2 * h);         % (rs)/(2h)

    % Generate A
    a = term_1/2 - term_2;              % Lower diagonal
    b = - term_1 - r;                   % Diagonal
    c = term_1/2 + term_2;              % Upper diagonal
    A = spdiags([[a(2:end); 0], b, [0; c(1:end-1)]], -1:1, m, m); % A
    A(m, m - 1) = A(m, m - 1) + c(m);   % Adjust for boundary conditions

    % Generate g
    g = zeros(m, 1);
    g(m) = 2 * h * c(m);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    % Solve the system U'(t) = A U(t) + g using      %
    % (I - tau/2 A) Un = (I +tau/2 A)U_(n-1) + tau g %
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    N = round(T/tau);       % Amount of necessary time steps

    % Generate the problem to be solved using the implicit trapezoid rule
    I = speye(m);               % Identity matrix
    M1 = I - (tau/2)*A;         % Left hand term
    M2 = I + (tau/2)*A;         % Right hand term
    
    [L_lu, U_lu, P_lu] = lu(M1);          % Compute lu-factorization for efficient solution
    % https://www.mathworks.com/help/matlab/ref/lu.html

    % https://repository.uantwerpen.be/docman/irua/7497d4/189960.pdf
    % Initialize U0 using cell averaging
    UN = zeros(m, 1);
    for i = 1:m
        if grid(i) + h/2 <= K           % Case s_i + h/2 <= K
            UN(i) = 0;
        elseif grid(i) - h/2 >= K       % Case s_i - h/2 >= K
            UN(i) = grid(i) - K;
        else                            % Case s_i - h/2 < K < s_i + h/2
            UN(i) = (grid(i) + h/2 - K)^2 / (2*h);
        end
    end
    
    % Solve the time integration
    for n = 1:N
        rhs = M2 * UN + tau * g;    % Construct right hand
        y = L_lu \ (P_lu * rhs);
        UN = U_lu \ y;              % Solve using back substitutions
    end
end