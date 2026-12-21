function [rho_lib, Isigma_lib, tau_lib] = euler2libration(X_K2B, Omega_eph_K, u_eph_K, resonance)
    % COMPUTE_LIBRATION_VARIABLES
    % Compute libration-related variables according to Eckhardt (1981).
    %
    % Inputs:
    %   X_K2B                - Nx3 matrix with the Euler angles 
    %                               [\varphi,\theta,\psi] such that 
    %                               Rz(\psi)*Rx(\theta)*Rz(\varphi)
    %   Omega_eph_Laplace    - scalar, ephemeris value of Omega
    %   lambda_eph_Laplace   - scalar, ephemeris value of lambda
    %   resonance            - scalar = 1, 3/2
    %
    % Outputs:
    %   rho_lib    - iota deviation from its mean
    %   sigma_lib  - sigma deviation from Omega_eph_Laplace
    %   Isigma_lib - product of mean iota and sigma_lib
    %   tau_lib    - computed tau libration variable

    %[iota, ~] = polyfit_wrap(1:length(XX_K2B(:,2)), XX_K2B(:,2), 1);

    if nargin < 4
        resonance = 1;
    end

    Omega_eph_K = Omega_eph_K - detrend(Omega_eph_K);
    u_eph_K = u_eph_K - detrend(u_eph_K);
    warning('In computing the libration parameters we are taking only the linear part of the node longitude Omega and the argument of latitude u')
   
    % Mean value of iota
    iota = mean(X_K2B(:,2));

    % Compute libration variables
    rho_lib     = X_K2B(:,2) - iota;
    sigma_lib  = (X_K2B(:,1) - Omega_eph_K);
    tau_lib     = X_K2B(:,1) + X_K2B(:,3) - pi - resonance * u_eph_K - Omega_eph_K;

    
    rho_lib = wrapToPi(rho_lib);
    tau_lib = wrapToPi(tau_lib);

    if max(abs(sigma_lib)) > 3.14 % approx \pi, 
        % Cassini state II
        sigma_lib = wrapToPi(sigma_lib + pi);
    else
        % Cassini state I
        sigma_lib = wrapToPi(sigma_lib);
    end


    Isigma_lib = sigma_lib * iota; %Isigma_lib =  detrend(Isigma_lib); % Use of detrend here would imply that precession is drifting from the longitude of the ascending node, not good!


    warning('Libration parameters are computed by removing the linear trend!'); 
    tau_lib    = detrend(tau_lib); 
    Isigma_lib = detrend(Isigma_lib); 
    rho_lib    = detrend(rho_lib); 

end