function UE = DOcall_exact(r, sigma, T, K, L, S, m)
% Solve the Black-Scholes equation for a European down-and-out call option
%
%       uₜ(s,t) = ½ σ² s² uₛₛ(s,t) + r s uₛ(s,t) − r u(s,t)
%                                               (s > L, 0 < t ≤ T)
% with initial condition
%       u(s,0) = max(s − K, 0)                  (L < s < S)
% and boundary conditions
%       u(L,t) = 0   and   ∂u/∂s (S,t) = 1      (0 ≤ t ≤ T).
%
% Here t is the time to maturity. The equation is solved using a known, 
% exact analytical expression. We assume L < K < S.
%
% Arguments:
%   - r       Risk-free interest rate (annualized)
%   - sigma   Volatility σ (annualized)
%   - T       Time to maturity (in years)
%   - K       Strike price
%   - L       Lower (knock-out) barrier
%   - S       Upper boundary of the truncated asset-price domain
%   - m       Number of grid points in the asset-price domain
%
% Output:
%   - UE      Option values on the asset-price grid s_i = L + i * h, i = 1, ..., m at t = T

    h = (S - L)/m;              % Mesh width
    grid = L + (1:m)' * h;      % Grid
    
    % Calculate d1, d2, lambda, y
    d1 = (log(grid./K) + (r + 0.5*sigma^2) * T) ./ (sigma * sqrt(T));
    d2 = d1 - sigma * sqrt(T);
    lambda = (r + sigma^2 / 2)/(sigma^2);
    y = log(L^2 ./(grid .* K)) ./ (sigma * sqrt(T)) + lambda * sigma * sqrt(T);
    
    % Calculate the exact solution at t = T
    UE = grid .* normcdf(d1) - K * exp(-r * T) .* normcdf(d2) ...
        - grid .* normcdf(y) .* (L ./ grid).^(2 * lambda) ...
        + K * exp(-r * T) .* normcdf(y - sigma * sqrt(T)) .* (L./grid).^(2 * lambda - 2);
end