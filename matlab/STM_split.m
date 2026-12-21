%% Find state transition matrix \phi at time tf

function [tt, x_tf, Phi_xx_out, Phi_xp_out] = STM_split(tsetting, x, p, options, F_fun, A_fun, B_fun,  Phi_xx_ti, Phi_xp_ti)

dim_x = length(x);
dim_p = length(p);


% Initial conditions of the STM, start from epoch or continue integration
if nargin == 7
    Idim = eye(dim_x);
    Idim_1D = reshape(Idim,dim_x^2,1,[]);
    x0_phi0_long = [x; Idim_1D; zeros(dim_x*dim_p,1)];
elseif nargin == 9
    Phi_xx_ti_1D = reshape(Phi_xx_ti,dim_x^2,1,[]);
    Phi_xp_ti_1D = reshape(Phi_xp_ti,dim_x*dim_p,1,[]);
    x0_phi0_long = [x; Phi_xx_ti_1D ; Phi_xp_ti_1D];
end

[tt,x_phi_long] = ode_split(@rhs_STM, tsetting, x0_phi0_long, options, 'ode89');


% Prepare output variables for the state transition matrix and state vector
x_tf = zeros(length(tt), dim_x);
Phi_xx_out = zeros(length(tt), dim_x, dim_x);
Phi_xp_out = zeros(length(tt), dim_x, dim_p);

for j = 1:length(tt)
    x_tf(j,:) = x_phi_long(j,1:length(x))';
    Phi_xx_out(j, :,:) = reshape(x_phi_long(j,length(x)+1: length(x)+ dim_x^2),[dim_x,dim_x]);
    Phi_xp_out(j, :,:) = reshape(x_phi_long(j,length(x)+1+ dim_x^2:end),[dim_x,dim_p]);
end



    % Build the RHS of the equations to integrate
    function rhs_long = rhs_STM(t, X_phi)

        x = X_phi(1:dim_x);
        Phi_xx = X_phi(length(x)+1: length(x)+ dim_x^2);
        Phi_xp = X_phi(length(x)+1 + dim_x^2 :end);

        rhs_x = F_fun(t,x);
        A = A_fun(t,x);
        B = B_fun(t,x);

        Phi_xx = reshape(Phi_xx,[dim_x dim_x]);
        rhs_phi_xx = A*Phi_xx;
        rhs_phi_xx = reshape(rhs_phi_xx,[dim_x^2,1]);


        Phi_xp = reshape(Phi_xp,[dim_x, dim_p]);
        rhs_phi_xp = A*Phi_xp + B;
        rhs_phi_xp = reshape(rhs_phi_xp,[dim_x*dim_p,1]);


        rhs_long = [rhs_x; rhs_phi_xx; rhs_phi_xp];

    end
end


