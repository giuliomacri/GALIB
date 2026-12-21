% Computes the rhs for integrating the Euler angles given the angular 
% velocities, which have been precomputed from Euler's equation

function deuler = euler_rate(euler, omega)
    
    theta = euler(2);
    psi = euler(3);

J = [ sin(psi)/sin(theta),   cos(psi)/sin(theta), 0;
                 cos(psi),             -sin(psi), 0;
     -sin(psi)/tan(theta),  -cos(psi)/tan(theta), 1];

    
    deuler = J * omega;
end
