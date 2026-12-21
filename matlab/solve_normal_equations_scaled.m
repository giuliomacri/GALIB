% function [dx, CovMat] = solve_normal_equations_scaled(Lambda, N)
function [dx, CovMat, diagn] = solve_normal_equations_scaled(Lambda, N)
% SOLVE_NORMAL_EQUATIONS_SCALED Solves (Lambda * dx = N) using Jacobi Preconditioning.
%
%   Why use this?
%   When Lambda contains values of vastly different magnitudes (e.g., 10^29 vs 10^0),
%   standard inversion is numerically unstable (singular). This function scales the
%   system so the diagonal elements are all 1.0, solves it safely, and then 
%   scales the result back to physical units.
%
%   Inputs:
%       Lambda : The Normal Matrix (LHS), usually (H' * W * H + P_inv)
%       N      : The Residual Vector (RHS), usually (H' * W * y)
%
%   Outputs:
%       dx     : The state correction vector (Physical units)
%       CovMat  : The covariance matrix (Inverse of Lambda, Physical units)

    % 0. Guard: non-finite entries in the normal matrix.
    %    A measurement sigma of 0 makes WMat = Inf; Inf then multiplies the
    %    structural zeros of H (0*Inf = NaN) and every entry of Lambda becomes
    %    NaN. Without this check the NaN slips past the "diag_val <= 0" guard
    %    below (NaN <= 0 is false), yields an all-NaN covariance and an
    %    eff_rank of 0, and only surfaces much later as a misleading
    %    "a priori term is wrong" assertion in the caller.
    assert(all(isfinite(Lambda(:))), ...
           ['solve_normal_equations_scaled: Lambda has %d non-finite entries. ' ...
            'Most likely cause: the observation weight WMat is Inf or NaN ' ...
            '(measurement sigma = 0).'], nnz(~isfinite(Lambda)));
    assert(all(isfinite(N(:))), ...
           'solve_normal_equations_scaled: N (RHS) has %d non-finite entries.', ...
           nnz(~isfinite(N)));

    % 1. Compute Scaling Factors
    % We want S_ii = 1 / sqrt(Lambda_ii)
    diag_val = diag(Lambda);
    
    % Safety check: If a parameter is completely unobserved (0 on diagonal),
    % we avoid division by zero.
    diag_val(diag_val <= 0) = 1.0; 
    
    % Calculate scaling vector s
    s = 1 ./ sqrt(diag_val);
    
    % Create diagonal scaling matrix S
    S = diag(s);

    % 2. Scale the System
    % Theory: We solve (S * Lambda * S) * (S^-1 * dx) = (S * N)
    Lambda_scaled = S * Lambda * S;
    N_scaled      = S * N;

    % 3. Check Stability (Optional Debugging)
    % rcond_val = rcond(Lambda_scaled);
    % if rcond_val < 1e-15
    %     warning('Matrix is still close to singular after scaling (RCOND=%e). Check for redundant parameters.', rcond_val);
    % end

    % 4. Solve in Scaled Space
    % This is numerically safe because diagonal elements are all 1.0
    z = Lambda_scaled \ N_scaled;

    % 5. Un-scale the solution
    % Convert from scaled steps 'z' back to physical steps 'dx'
    % dx = S * z
    dx = S * z;

    % 6. Compute Covariance (Optional)
    if nargout > 1
        % Invert scaled matrix (stable)
        Inv_scaled = inv(Lambda_scaled);
        
        % Transform back: P = S * Inv_scaled * S
        CovMat = S * Inv_scaled * S;
    end


    % 7. Conditioning diagnostics (nS ~ 10, so this is free)
    if nargout > 2
        [~, S, V] = svd(full(Lambda_scaled));
        sv = diag(S);
        diagn.sv        = sv;
        diagn.cond_L    = sv(1) / sv(end);           % kappa of the normal matrix
        diagn.cond_H    = sqrt(sv(1) / sv(end));     % kappa of the design matrix
        diagn.rcond_est = rcond(Lambda_scaled);      % what MATLAB's warning shows
        diagn.eff_rank  = sum(sv > sv(1)*numel(sv)*eps);
        diagn.null_dir  = V(:, end);
    end
end