function [I_field] = stokes2inertia(Cnd, M, R, C_nm, S_nm)
    % Parameters:
    % M            - Mass of body
    % R            - Radius of body
    % C_nm         - Matrix of unnormalized spherical harmonic coefficients
    % S_nm         - Matrix of unnormalized spherical harmonic coefficients
    
    % Polar inertia tensor guess (based on Showman & Malhotra, 1999)
    I33_trial = Cnd * M * R^2;  % Assuming this is a reference value for I33

    % Extract specific coefficients from C_nm and S_nm
    C20 = C_nm(3,1); C21 = C_nm(3,2); C22 = C_nm(3,3);
    S22 = S_nm(3,3); S21 = S_nm(3,2);

    % Relations between second degree Stokes coefficients and Inertia moments (Takahashi 2013)
    I33 = I33_trial;
    Isumxy = C20 * (2 * M * R^2) + 2 * I33_trial;
    Idiffxy = - C22 * (4 * M * R^2);
    
    % Calculating the shear moments of inertia
    I11 = (Isumxy + Idiffxy) / 2;
    I22 = (Isumxy - Idiffxy) / 2;
    I12 = -S22 * (2 * M * R^2);
    I13 = -C21 * (M * R^2);
    I23 = -S21 * (M * R^2);
    
    % Constructing the inertia field (tensor)
    I_field = [I11, I12, I13; 
               I12, I22, I23; 
               I13, I23, I33];

end


